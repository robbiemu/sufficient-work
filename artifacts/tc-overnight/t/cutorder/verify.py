"""Clean serial Lake build, kernel replay and exact independent checks."""

from ast import literal_eval
from collections import Counter
from fractions import Fraction as F
from itertools import product
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parent
PARTS = ("Challenge", "Key", "Prepare", "Decode", "Window", "Search", "Cost",
         "Proof", "Examples")
REPLAY = "ReplayCutOrder.lean"


def check(condition, reason):
    if not condition:
        raise RuntimeError(reason)


def build():
    with tempfile.TemporaryDirectory(prefix="cut-order-") as tmp:
        project = Path(tmp)
        env = dict(os.environ, LEAN_NUM_THREADS="1")
        env.pop("LEAN_PATH", None)
        (project / "CutOrder").mkdir()
        sources = [Path("CutOrder") / (part + ".lean") for part in PARTS]
        for name in ["lakefile.toml", "lean-toolchain", REPLAY, *sources]:
            shutil.copyfile(ROOT / name, project / name)

        def run(*cmd):
            try:
                return subprocess.check_output(cmd, cwd=project, env=env, text=True,
                                               stderr=subprocess.STDOUT)
            except subprocess.CalledProcessError as error:
                print(error.output, end="")
                raise

        check(run("lean", "-V").strip() == "4.36.0" and
              run("lean", "-g").strip() == "611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9",
              "Use Lean 4.36.0 and its matching Lake and leanchecker")
        print(run("lean", "--version"), end="")
        lake = ("lake", "--no-cache", "--wfail", "build")
        for part in PARTS:
            run(*lake, "+CutOrder." + part)
        run(*lake)
        print(f"Clean serial Lake build checked {len(PARTS)} modules.")
        env["LEAN_PATH"] = str(project / ".lake/build/lib/lean")
        for part in PARTS:
            report = run("leanchecker", "--verbose", "CutOrder." + part)
            check("replaying CutOrder." + part in report.splitlines(), report)
            print(report, end="")
        lines = run("lean", "-j1", "-M512", "-DwarningAsError=true", "-DautoImplicit=false",
                    "--run", REPLAY).splitlines()
        return audit(project, sources, lines)


def audit(project, sources, lines):
    names = [line.split()[-1] for line in (project / REPLAY).read_text().splitlines()
             if line.startswith("#print axioms ")]
    declarations = []
    for path in sources:
        text = (project / path).read_text()
        declarations.extend("CutOrder." + name for name in
                            re.findall(r"^theorem (\S+)", text, re.M))
    check(names == declarations and len(lines) >= len(names), "Incomplete axiom inventory")
    for name, report in zip(names, lines):
        print(report)
        if report == f"'{name}' does not depend on any axioms":
            continue
        start = f"'{name}' depends on axioms: ["
        check(report.startswith(start) and report.endswith("]"), report)
        allowed = {"propext", "Classical.choice", "Quot.sound"}
        check(set(report[len(start):-1].split(", ")) <= allowed, report)
    print(f"Checked {len(names)} public theorem reports.")
    return lines[len(names):]


def fixtures():
    grid = list(product(range(-1, 2), repeat=2)) + [(1, -2), (-1, 2)]
    yield "empty", (), F(1, 2)
    for row in grid:
        for t in (0, F(1, 2), 1):
            yield "single", (row,), t
    for rows in product(grid, repeat=3):
        for t in range(5):
            yield "triple", rows, F(t, 4)
    mixed = ((0, 1), (1, -1), (0, 0), (F(1, 3), F(-2, 3)), (0, -1), (-1, 1),
             (3, 1), (-2, 1), (1, 0), (-1, 0), (F(-2, 5), F(4, 5)), (F(-1, 3), F(2, 3)))
    for t in (-3, -1, 0, F(1, 3), F(1, 2), F(2, 3), 1, 2, 3):
        yield "mixed", mixed, t
    rows = []
    for i in range(64):
        rank = (17*i + 9) % 64
        slope = -128 if i % 3 == 1 else 128
        rows.append((-F(2*rank+1, 128)*slope, slope))
    for j in range(129):
        yield "large", tuple(rows), F(j, 128)


def key(row):
    a, b = row
    if b == 0:
        return (0,) if a > 0 else (2,)
    return 1, -F(a)/b, b > 0


def check_reference(reference, rows, t, ids, neg, out, trace):
    """Optional comparison with the sibling sequential implementation."""
    packet = reference.build(rows)
    check(reference.verify(rows, packet), "Reference packet failed verification")
    check(packet == (tuple(ids), tuple(bool(neg[i]) for i in ids)), "Packet disagreement")

    def read(batch):
        return [reference.decision(rows[i], t) for i in batch]

    mask, path = reference.search(packet, read)
    check(mask == sum(x << i for i, x in enumerate(out)), "Output mask disagreement")
    check(path == [(i,) for i, bit in trace] and all(bit == read([i])[0] for i, bit in trace),
          "Sequential probe disagreement")


def compare(lines, reference=None):
    expected = list(fixtures())
    check(len(lines) == len(expected), "Unexpected fixture count")
    counts = Counter()
    cuts = set()
    depths = Counter()
    for line, case in zip(lines, expected):
        tag, *fields = line.split("\t")
        raw, arg, ids, neg, cut, out, trace = map(literal_eval, fields)
        rows = tuple((F(*a), F(*b)) for a, b in raw)
        t = F(*arg)
        check((tag, rows, t) == case, f"Input mismatch at {case}")
        n = len(rows)
        order = sorted(range(n), key=lambda i: key(rows[i]))
        flips = [b < 0 for a, b in rows]
        direct = [a + t*b > 0 for a, b in rows]
        check(ids == order and neg == flips, f"Wrong cache at {case}")
        check(out == direct, f"Wrong output at {case}")
        tests = [direct[i] ^ flips[i] for i in order]
        check(0 <= cut <= n and tests == [True]*cut + [False]*(n-cut),
              f"Wrong oriented prefix at {case}")

        # Eliminate impossible prefix lengths one reply at a time.
        possible = list(range(n+1))
        check(len({i for i, bit in trace}) == len(trace) <= n.bit_length(),
              f"Invalid probe bill at {case}")
        for i, bit in trace:
            check(len(possible) > 1, f"Spurious probe at {case}")
            rank = possible[len(possible)//2] - 1
            check(i == order[rank] and bit == direct[i], f"Wrong probe at {case}")
            possible = [p for p in possible if (rank < p) == (bit ^ flips[i])]
        check(possible == [cut], f"Unresolved prefix at {case}")
        if reference is not None:
            check_reference(reference, rows, t, ids, neg, out, trace)
        counts[tag] += 1
        if tag == "large":
            cuts.add(cut)
            depths[len(trace)] += 1
        if rows == ((1, -2), (-1, 2), (0, 0)) and t == F(1, 2):
            print(f"At t=1/2 the probes {trace} give cut {cut} and bits {out}.")

    check(cuts == set(range(65)) and max(depths) == 7, "Incomplete 64-row coverage")
    print(f"Checked {len(lines)} rational requests, including {counts['triple']} triples.")
    print("Complementing all unvisited replies preserved each trace, cut and output.")
    print(f"All {len(cuts)} prefix lengths occurred on the 64-row bank.")
    if reference is not None:
        print(f"All {len(lines)} packets, masks and probe traces matched the Python search.")
    for depth in sorted(depths):
        print(f"{depths[depth]} requests used {depth} probes.")


if __name__ == "__main__":
    compare(build())
