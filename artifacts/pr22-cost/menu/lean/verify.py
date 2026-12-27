"""Build the pinned formalization and compare every fixture reply to direct integer minimization."""

import hashlib
import itertools
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parent
FROZEN = ROOT.parents[1] / "rectangle" / "lean"
RECTANGLE_DIGEST = "0a110285e06db15743ed5d8367ee36417f60273d87d716daf47924e3479bce9b"
PLAN_DIGEST = "42cb58b68ff0cc12a8c85b256c8d95ebbcb99c2addcb313f404c7fe224cde0d4"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_manifest(directory):
    entries = (directory / "SHA256SUMS").read_text().splitlines()
    for entry in entries:
        expected, name = entry.split("  ", 1)
        if digest(directory / name) != expected:
            raise ValueError(f"Digest mismatch in {directory.name}/{name}")
    return len(entries)


def world_values(tiles, side):
    domains = [range(lo, hi + 1) for tile in tiles for lo, hi in tile[side]]
    return list(itertools.product(*domains))


def scores(values, n):
    return [sum(values[2*i + ((mask >> i) & 1)] for i in range(n)) for mask in range(1 << n)]


def winner(prices, costs, at):
    return min((m for m, c in enumerate(costs) if c <= at), key=lambda m: (prices[m], m))


def reference(case):
    """Use actual per-world endpoints and search all masks at each integer budget."""
    tiles = case["tiles"]
    d = case["denominator"]
    prices = [scores(v, len(tiles)) for v in world_values(tiles, "price")]
    costs = [scores(v, len(tiles)) for v in world_values(tiles, "cost")]
    worlds = list(itertools.product(prices, costs))
    lists = set()
    answers = [[] for _ in range(d + 1)]
    for p, c in worlds:
        order = tuple(dict.fromkeys(winner(p, c, t) for t in sorted(set(c))))
        lists.add(order)
        r = min(range(len(p)), key=lambda m: (c[m], p[m], m))
        q = min(range(len(p)), key=lambda m: (p[m], m))
        for j in range(d + 1):
            budget = ((d-j)*c[r] + j*c[q]) // d
            answers[j].append(winner(p, c, budget))
    if len(lists) != 1:
        return {"stable": False}, len(worlds), 0
    positions = []
    for realized in answers:
        uniform = len(set(realized)) == 1
        positions.append({"pass": uniform, "choice": realized[0] if uniform else None,
                          "outcomes": [[m, m] for m in realized]})
    return {"stable": True, "rows": list(lists.pop()), "positions": positions}, len(worlds), (d+1)*len(worlds)


def lean_box(tiles):
    """Only checked natural literals enter the generated Lean fixture expressions."""
    def ranges(side):
        result = "()"
        for tile in tiles:
            encoded = []
            for lo, hi in tile[side]:
                if type(lo) is not int or type(hi) is not int or not 0 <= lo <= hi:
                    raise ValueError("Malformed natural interval")
                encoded.append(f"⟨{lo}, {hi}, by decide⟩")
            zero, one = encoded
            result = f"({result}, fun bit => if bit then {one} else {zero})"
        return result
    return f"(⟨{ranges('price')}, {ranges('cost')}⟩ : LossRectangles.Box {len(tiles)})"


def run(cwd, env, *args):
    result = subprocess.run(args, cwd=cwd, env=env, check=False, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"{' '.join(args)} failed\n{result.stdout}")
    return result.stdout


def verify_axioms(output):
    wanted = [line.removeprefix("#print axioms ") for line in (ROOT / "Audit.lean").read_text().splitlines()
              if line.startswith("#print axioms ")]
    reports = []
    used = set()
    for line in output.splitlines():
        match = re.fullmatch(r"'([^']+)' (?:does not depend on any axioms|depends on axioms: \[(.*?)\])", line)
        if not match:
            raise ValueError(f"Unrecognized audit output {line!r}")
        reports.append(match[1])
        if match[2]:
            used.update(match[2].split(", "))
    if reports != wanted or not wanted or len(set(wanted)) != len(wanted):
        raise ValueError("Audited declarations differ from Audit.lean")
    if used - {"Classical.choice", "propext", "Quot.sound"}:
        raise ValueError(f"Unexpected axiom set {used}")
    return f"{len(reports)} axiom reports. Dependencies: {', '.join(sorted(used))}."


def main():
    if digest(FROZEN / "SHA256SUMS") != RECTANGLE_DIGEST or digest(ROOT.parent / "plan.md") != PLAN_DIGEST:
        raise ValueError("The rectangle edition or client contract changed")
    if check_manifest(FROZEN) != 16:
        raise ValueError("Unexpected rectangle manifest size")
    check_manifest(ROOT)
    cases = json.loads((ROOT / "fixtures.json").read_text())
    env = dict(os.environ, LEAN_NUM_THREADS="1")
    with tempfile.TemporaryDirectory(prefix="pr22-relative-menu-") as name:
        work = Path(name)
        shutil.copytree(FROZEN / "LossRectangles", work / "LossRectangles")
        shutil.copytree(ROOT / "RelativeMenu", work / "RelativeMenu")
        for source in [FROZEN / "LossRectangles.lean", FROZEN / "lean-toolchain", ROOT / "lakefile.toml",
                       ROOT / "RelativeMenu.lean", ROOT / "MenuReplay.lean", ROOT / "Challenge.lean", ROOT / "Audit.lean"]:
            shutil.copy2(source, work / source.name)
        version = run(work, env, "lean", "--version").strip()
        if not version.startswith("Lean (version 4.36.0,"):
            raise RuntimeError(f"Unexpected Lean version {version}")
        print(version)
        run(work, env, "lake", "--wfail", "build", "RelativeMenu", "MenuReplay")
        lean = ["lake", "env", "lean", "-DwarningAsError=true"]
        run(work, env, *lean, "Challenge.lean")
        print("Clean build and challenge passed with warnings as errors.")
        print(verify_axioms(run(work, env, *lean, "Audit.lean")))
        lines = ["import MenuReplay", "def main : IO Unit := do"]
        for case in cases:
            d = case["denominator"]
            if type(d) is not int or d <= 0:
                raise ValueError("Fixtures require a positive denominator")
            lines.append(f"  IO.println (MenuReplay.evaluate {lean_box(case['tiles'])} {d}).compress")
        (work / "Inputs.lean").write_text("\n".join(lines) + "\n")
        output = run(work, env, *lean, "--run", "Inputs.lean").splitlines()
        if len(output) != len(cases):
            raise ValueError("Unexpected replay length")
        total_worlds = total_queries = 0
        for case, line in zip(cases, output):
            expected, worlds, queries = reference(case)
            if json.loads(line) != expected:
                raise ValueError(f"Lean and Python differ on {case['name']}")
            total_worlds += worlds
            total_queries += queries
            print(f"{case['name']}  worlds={worlds}  checked decisions={queries}  common order={expected['stable']}")
        print(f"Matched {len(cases)} fixtures, {total_worlds} fixture-worlds, {total_queries} position decisions.")


if __name__ == "__main__":
    main()
