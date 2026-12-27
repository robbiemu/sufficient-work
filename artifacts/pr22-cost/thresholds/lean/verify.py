"""Build in a fresh directory and compare Lean's threshold fixtures with an integer oracle."""

import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def latest(rows, column, budget):
    affordable = (row for row in rows if row[column] <= budget)
    winner = max(affordable, key=lambda row: row[column], default=None)
    return None if winner is None else winner["label"]


def in_band(row, budget):
    return (row["reference"] <= budget) != (row["control"] <= budget)


def reference(fixture):
    rows = fixture["rows"]
    labels = [row["label"] for row in rows]
    ordered = len(set(labels)) == len(labels) and all(
        first[column] < second[column]
        for first, second in zip(rows, rows[1:])
        for column in ("reference", "control")
    )
    if ordered != fixture["ordered"]:
        raise ValueError(f"{fixture['name']} has unexpected order or repeated labels")

    observations = []
    exceptions = []
    for budget in range(fixture["through"] + 1):
        base = latest(rows, "reference", budget)
        control = latest(rows, "control", budget)
        hits = [row["label"] for row in rows if in_band(row, budget)]
        if (base != control) != bool(hits):
            exceptions.append(budget)
        observations.append({"budget": budget, "reference": base, "control": control, "bands": hits})
    if exceptions != fixture.get("expectedExceptions", []) or (ordered and exceptions):
        raise ValueError(f"{fixture['name']} has unexpected band exceptions {exceptions}")

    flags = []
    probes = []
    for row in rows:
        tick = row["reference"]
        budgets = [max(0, tick - 1), tick, tick + 1]
        probes.append(budgets)
        flags.append([observations[b]["reference"] != observations[b]["control"] for b in budgets])
    if flags != fixture["expectedFlags"]:
        raise ValueError(f"{fixture['name']} has unexpected flags {flags}")

    marks = fixture["marks"]
    for i in marks:
        row = rows[i]
        base, control = row["reference"], row["control"]
        other_hits = any(in_band(t, b) for j, t in enumerate(rows) if j != i for b in probes[i])
        if not ordered or base == 0 or not (control < base or base + 2 <= control) or other_hits:
            raise ValueError(f"{fixture['name']} mark {i} lacks a counting hypothesis")
    count = sum(sum(flags[i]) for i in marks)
    if count != len(marks) + sum(rows[i]["reference"] < rows[i]["control"] for i in marks):
        raise ValueError(f"{fixture['name']} failed the marked count")
    return {"name": fixture["name"], "ordered": ordered, "budgets": observations,
            "flags": flags, "markedFailures": count}


def audit_axioms(output):
    expected = {"disagree_iff", "early_flags", "late_flags", "marked_count"}
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    seen = set()
    for line in output.splitlines():
        match = re.fullmatch(
            r"'ThresholdBands\.(\w+)' (?:does not depend on any axioms|depends on axioms: \[(.*?)\])",
            line,
        )
        if not match:
            raise ValueError(f"Unexpected axiom audit line {line!r}")
        dependencies = set(match[2].split(", ")) if match[2] else set()
        if dependencies - allowed:
            raise ValueError(f"Unexpected axioms for {match[1]}: {dependencies - allowed}")
        seen.add(match[1])
    if seen != expected:
        raise ValueError(f"Audited declarations differ from the challenge: {seen}")


def main():
    env = dict(os.environ, LEAN_NUM_THREADS="1")
    with tempfile.TemporaryDirectory(prefix="pr22-thresholds-") as temp:
        work = Path(temp)
        shutil.copytree(ROOT / "ThresholdBands", work / "ThresholdBands")
        for filename in ("lean-toolchain", "lakefile.toml", "ThresholdBands.lean", "Challenge.lean",
                         "Audit.lean", "Replay.lean", "fixtures.json"):
            shutil.copy2(ROOT / filename, work / filename)
        version = subprocess.check_output(["lean", "--version"], cwd=work, env=env, text=True).strip()
        if not version.startswith("Lean (version 4.36.0,"):
            raise RuntimeError(f"Expected Lean 4.36.0, found {version}")
        print(version, flush=True)
        subprocess.run(["lake", "--wfail", "build", "ThresholdBands"], cwd=work, env=env, check=True)
        lean = ["lake", "env", "lean", "-DwarningAsError=true"]
        subprocess.run([*lean, "Challenge.lean"], cwd=work, env=env, check=True)
        print("Challenge statements checked", flush=True)
        audit = subprocess.check_output([*lean, "Audit.lean"], cwd=work, env=env, text=True)
        print(audit, end="", flush=True)
        audit_axioms(audit)
        subprocess.run([*lean, "--run", "Replay.lean", "fixtures.json", "replayed.json"],
                       cwd=work, env=env, check=True)
        fixtures = json.loads((work / "fixtures.json").read_text())
        expected = [reference(fixture) for fixture in fixtures]
        if json.loads((work / "replayed.json").read_text()) != expected:
            raise ValueError("Lean and Python fixture results differ")

    for row in expected:
        different = sum(b["reference"] != b["control"] for b in row["budgets"])
        print(f"{row['name']}  budgets={len(row['budgets'])}  different={different}"
              f"  marked_failures={row['markedFailures']}")
    budgets = sum(len(row["budgets"]) for row in expected)
    flags = sum(len(triple) for row in expected for triple in row["flags"])
    print(f"Python matched {len(expected)} fixtures, {budgets} budget rows and {flags} probe flags")


if __name__ == "__main__":
    main()
