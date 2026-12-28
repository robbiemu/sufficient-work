"""Serial Lean build, kernel replay, and exact checks of the executable outputs."""

from ast import literal_eval
from fractions import Fraction
from itertools import combinations, product
from math import ceil, floor
import os
from pathlib import Path
import subprocess
import tempfile


SOURCE = Path(__file__).resolve().parent
REPLAY = SOURCE / "ReplayCyclicCover.lean"
MODULES = ("Challenge", "Sum", "Necessity", "Projection", "Grid", "Step",
           "Construction", "Proof", "Examples")
NAMED = {
    (8, 8, 3, 3): True,    # compressed five-bit phases
    (16, 32, 3, 3): True,  # unrestricted pair count
    (24, 8, 8, 9): False,  # area one
    (24, 8, 9, 8): False,
    (32, 8, 16, 11): True,  # just below the second threshold
    (32, 8, 15, 11): False,
    (5, 4, 3, 3): True,    # grid needs rounding
    (7, 5, 5, 3): True,    # stepped layout needs rounding
    (8, 0, 8, 8): False,
    (8, 8, 8, 0): False,
}


def replay():
    with tempfile.TemporaryDirectory(prefix="cyclic-cover-") as build:
        env = dict(os.environ, LEAN_PATH=build, LEAN_NUM_THREADS="1")

        def run(*cmd):
            try:
                return subprocess.check_output(cmd, cwd=SOURCE, env=env, text=True,
                                               stderr=subprocess.STDOUT)
            except subprocess.CalledProcessError as error:
                print(error.output, end="")
                raise

        if (run("lean", "-V").strip() != "4.36.0" or
                run("lean", "-g").strip() != "611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9"):
            raise RuntimeError("Use Lean 4.36.0")
        print(run("lean", "--version"), end="")
        lean = ("lean", "-j1", "-M512", "-DwarningAsError=true", "-DautoImplicit=false")
        (Path(build) / "CyclicCover").mkdir()
        for name in MODULES:
            path = Path("CyclicCover") / name
            print(run(*lean, "-o", Path(build) / path.with_suffix(".olean"),
                      path.with_suffix(".lean")), end="")
            report = run("leanchecker", "--verbose", f"CyclicCover.{name}")
            if f"replaying CyclicCover.{name}" not in report.splitlines():
                raise RuntimeError(f"Missing kernel replay of {name}")
            print(report, end="")
        return run(*lean, "--run", REPLAY.name).splitlines()


def axioms(lines):
    names = [line.split()[-1] for line in REPLAY.read_text().splitlines()
             if line.startswith("#print axioms ")]
    if len(names) != 24 or len(lines) < len(names):
        raise RuntimeError("Incomplete axiom inventory")
    for name, report in zip(names, lines):
        print(report)
        if report == f"'{name}' does not depend on any axioms":
            continue
        marker = f"'{name}' depends on axioms: ["
        if not report.startswith(marker) or not report.endswith("]"):
            raise RuntimeError(report)
        dependencies = set(report[len(marker):-1].split(", "))
        if dependencies - {"propext", "Quot.sound", "Classical.choice"}:
            raise RuntimeError(report)
    return lines[len(names):]


def rectangle(d, a, b, u, v):
    return frozenset(((u + i) % d, (v + j) % d)
                     for i, j in product(range(a), range(b)))


def exhaustive(d, m, a, b):
    """Adding distinct rectangles preserves coverage. Duplicates can fill extra modes."""
    shapes = {rectangle(d, a, b, u, v) for u, v in product(range(d), repeat=2)}
    return any(len(set().union(*subset)) == d * d
               for subset in combinations(shapes, min(m, len(shapes))))


def rational_starts(d, m, b):
    k, q = floor(m * Fraction(b, d)), ceil(Fraction(d, b))
    if k * q <= m:
        phases = ((Fraction(i // q, k), Fraction(i % q, q)) for i in range(m))
    else:
        phases = ((Fraction(i * q, m), Fraction(i, m)) for i in range(m))
    return [(floor((u % 1) * d), floor((v % 1) * d)) for u, v in phases]


def check_case(key, expected, fields):
    d, m, a, b = key
    if not expected:
        if fields != ["none"]:
            raise RuntimeError(f"Expected infeasible for {key}")
        return 0
    if len(fields) != 2:
        raise RuntimeError(f"Missing placement for {key}")
    starts, picks = map(literal_eval, fields)
    if starts != rational_starts(d, m, b) or len(picks) != d * d:
        raise RuntimeError(f"Wrong starts or number of picks for {key}")
    covers = [rectangle(d, a, b, u, v) for u, v in starts]
    for xy, i in zip(product(range(d), repeat=2), picks):
        if not (0 <= i < m and xy in covers[i]):
            raise RuntimeError(f"Invalid mode {i} at {xy} for {key}")
    return len(picks)


def main():
    lines = axioms(replay())
    small = {(d, m, a, b): exhaustive(d, m, a, b)
             for d in range(1, 5) for m in range(6)
             for a, b in product(range(d + 2), repeat=2)}
    cases = {**small, **NAMED}
    if len(lines) != len(cases):
        raise RuntimeError("Unexpected case count")
    hits = 0
    for (key, expected), line in zip(cases.items(), lines):
        fields = line.split("\t")
        if tuple(map(int, fields[:4])) != key:
            raise RuntimeError(f"Unexpected replay order at {key}")
        hits += check_case(key, expected, fields[4:])
        if key in NAMED:
            print(f"{key} {'covered' if expected else 'infeasible'}")
    print(f"Checked {len(MODULES)} modules and 24 axiom reports.")
    print(f"Agreed with exhaustive placement on {len(small)} cases, "
          f"plus {len(NAMED)} named fixtures.")
    print(f"Checked every selected mode on {hits} cell pairs across feasible cases.")


if __name__ == "__main__":
    main()
