"""Clean Lean build, kernel replay, axiom inventory and exhaustive fixture comparison."""
from fractions import Fraction
from itertools import product
import os
from pathlib import Path
import subprocess
import tempfile


def replay():
    source = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory(prefix="sw-night-lean.") as build:
        env = dict(os.environ, LEAN_PATH=build, LEAN_NUM_THREADS="1")

        def run(*args):
            try:
                return subprocess.check_output(args, cwd=source, env=env, text=True)
            except subprocess.CalledProcessError as error:
                print(error.output, end="")
                raise

        if run("lean", "-V").strip() != "4.36.0":
            raise RuntimeError("Use Lean 4.36.0")
        print(run("lean", "--version"), end="")
        lean = ("lean", "-j1", "-M512", "-DwarningAsError=true", "-DautoImplicit=false")
        (Path(build) / "SharedPareto").mkdir()
        for part in ("Challenge", "Prune", "Frontier", "Proof", "Examples"):
            path = Path("SharedPareto") / part
            print(run(*lean, "-o", Path(build) / path.with_suffix(".olean"),
                      path.with_suffix(".lean")), end="")
            print(run("leanchecker", "--verbose", f"SharedPareto.{part}"), end="")
        return run(*lean, "--run", "ReplaySharedPareto.lean")


def totals(rows):
    # Enumerate every assignment. The last equal pair matches the fixture tie rule.
    costs = {}
    for indices in product(*(range(len(row)) for row in rows)):
        options = [row[i] for row, i in zip(rows, indices)]
        costs[sum(a for a, b in options), sum(b for a, b in options)] = list(indices)
    return costs


def nondominated(costs):
    return sorted(((x, y) for x, y in costs if not any(
        u <= x and v <= y and (u, v) != (x, y) for u, v in costs)), key=lambda p: p[1])


def expected():
    conflict = totals([[(2, 1), (0, 2)], [(5, 0), (0, 2)]])
    ties = totals([[(4, 2), (3, 3), (3, 2), (3, 2), (1, 6)]])
    for a, b in nondominated(conflict):
        yield f"conflict\t{a}\t{b}\t{conflict[a, b]}"
    for limit in (0, 1, 2, Fraction(5, 2), 3, 4, 10):
        feasible = [(a, b) for a, b in conflict if b <= limit]
        outcome = "infeasible"
        if feasible:
            a, b = min(feasible)
            outcome = f"{a}\t{b}\t{conflict[a, b]}"
        yield f"budget\t{limit}\t{outcome}"
    for a, b in nondominated(ties):
        yield f"ties\t{a}\t{b}\t{ties[a, b]}"


def main():
    result = replay()
    print(result, end="")
    lines = result.splitlines()
    reports, actual = lines[:16], lines[16:]
    source = Path(__file__).with_name("ReplaySharedPareto.lean")
    names = [line.split()[-1] for line in source.read_text().splitlines()
             if line.startswith("#print axioms ")]
    if len(names) != 16 or len(reports) != 16:
        raise RuntimeError("Missing axiom reports")
    allowed = {"propext", "Quot.sound", "Classical.choice"}
    for name, report in zip(names, reports):
        if not report.startswith(f"'{name}' "):
            raise RuntimeError(report)
        if report.endswith("does not depend on any axioms"):
            continue
        marker = " depends on axioms: ["
        if marker not in report or not report.endswith("]"):
            raise RuntimeError(report)
        if set(report.split(marker, 1)[1][:-1].split(", ")) - allowed:
            raise RuntimeError(report)
    if actual != list(expected()):
        raise RuntimeError("Lean replay disagrees with exhaustive enumeration")
    print(f"Checked {len(reports)} axiom reports and {len(actual)} exact fixture lines.")


if __name__ == "__main__":
    main()
