"""Compare the Lean executable's selection, direction and ranking fixtures to exact independent calculations."""

from collections import Counter
from contextlib import redirect_stdout
from difflib import unified_diff
from fractions import Fraction
from io import StringIO
from math import comb
from pathlib import Path
from runpy import run_path
import sys


def miss(population, probes, marks):
    return Fraction(comb(population - probes, marks), comb(population, marks))


def split_rows(cap, marks):
    for insiders in range(max(0, cap - 48), min(16, cap) + 1):
        outsiders = cap - insiders
        yield insiders, outsiders, miss(16, insiders, marks), miss(48, outsiders, marks)


def binomial_lines():
    recall = list(split_rows(30, 5))
    exact = list(split_rows(61, 1))
    for cap, marks, splits in ((30, 5, recall), (61, 1, exact)):
        for s, t, x, y in splits:
            yield f"split {cap} {marks} {s} {t} {x} {y}"
    for s, t, r in ((9, 22, 5), (16, 46, 1)):
        x, y = miss(16, s, r), miss(48, t, r)
        yield f"upper {s} {t} {x + y - x * y}"
    a = min(x + y for _, _, x, y in recall)
    yield f"lower 30 {a} {Fraction(99, 100) * a - a * a / 4}"
    a = min(max(x, y) for _, _, x, y in exact)
    yield f"lower 61 {a} {Fraction(5, 6) * a}"


def exchange_lines():
    ordinates = [*range(1, 15), -105, 256, 512]
    for j in range(1, 24):
        ordinates.extend((-(768 + j + 23), 768 + j))
    ordinates.append(1553)
    for sign, label in ((1, "plus"), (-1, "minus")):
        rows = []
        for i, y in enumerate(ordinates):
            z = 128 if i == 15 else 0
            v = 0 if i == 15 else 64
            rows.append((1024, y, v + sign * z, z, z))
        for name, query in (("head", (1024, 0)), ("full", (1024, 0, 512, 0, 0))):
            def key(i):
                coords = rows[i][: len(query)]
                dot = sum(a * b for a, b in zip(query, coords))
                return Fraction(dot**2, sum(a * a for a in coords))

            selected = sorted(range(len(rows)), key=key, reverse=True)[:16]
            nums = [4 * sum(col[i] for i in selected) - sum(col) for col in zip(*rows)]
            yield f"{label} {name} " + " ".join(map(str, nums))


def ranking_lines():
    # Independent coefficient calculation, with a row added at each step.
    classes = ((10, 53, 300), (11, 46, 50), (12, 40, 14),
               (13, 33, 5), (14, 27, 1))
    probes = (5, 0, 0, 0, 0, 0, 0, 8)

    def counts(removed):
        ways = Counter({(0, 0): 1})
        for j, n in enumerate(removed):
            for _ in range(8 - n):
                more = {(a + 1, b + j): v for (a, b), v in ways.items()
                        if a < 14 and b + j <= 53}
                ways.update(more)
        return [ways[t, s] for t, s, _ in classes]

    def mass(values):
        return sum(v * w for v, (_, _, w) in zip(values, classes))

    all_sets, avoided = counts((0,) * 8), counts(probes)
    for i, (total, left) in enumerate(zip(all_sets, avoided)):
        yield f"class {i} {total} {left}"
    yield "histogram " + " ".join(map(str, probes))
    yield f"avoidance {mass(avoided)} {mass(all_sets)}"

    # Replay the independent degree-first calculation, including mark scans.
    review = (Path(__file__).resolve().parents[2] / "artifacts/tc-followup"
              / "reviews/known-order/check.py")
    ref = run_path(str(review))
    report = StringIO()
    with redirect_stdout(report):
        graph, numerators = ref["solve"]()
    unit = ref["U"]
    denominator = ref["coefficient"](ref["W"], 7) ** 2
    marks = (ref["up"](unit * numerators[i, j][m], denominator)
             for i, j, m in ((0, 0, 504), (0, 0, 505), (1, 9, 0)))
    yield "graph " + " ".join(str(graph[d][505]) for d in (16, 22, 32, 63))
    yield "marked " + " ".join(map(str, marks))
    root, = (line.split()[1] for line in report.getvalue().splitlines()
             if line.startswith("upper "))
    yield f"risk {root} {unit}"


def pilot_lines():
    # For two vertices, three of the ten possible samples induce one edge.
    for r in range(7):
        yield f"hinge 5 3 2 {r} {7 * r + 3 * max(0, r - 1)}"

    theory = Path(__file__).resolve().parents[2] / "artifacts/tc-overnight/t/theory"
    hinge_table = run_path(str(theory / "pilot_kendall.py"))["hinge_table"]
    upper = hinge_table(64, 505, 32, 61)[61]
    count = comb(64, 32)
    bound = Fraction(upper, 13 * count)
    receipt = (theory / "uniform32.txt").read_text().split()
    if receipt[:4] != ["uniform32", str(upper), str(count), str(bound)]:
        raise SystemExit("The 32-row pilot differs from the archived exact receipt.")
    yield f"uniform32 {upper}"


def main():
    expected = [*binomial_lines(), *exchange_lines(), *ranking_lines(), *pilot_lines()]
    actual = sys.stdin.read().splitlines()
    if actual != expected:
        diff = unified_diff(expected, actual, fromfile="Python", tofile="Lean", lineterm="")
        raise SystemExit("\n".join(diff))
    print("Matched 21 splits, four thresholds, four centered vectors, five rank classes, "
          "the avoiding histogram, seven-by-seven graph, mark and risk values, "
          "seven small hinges and the uniform 32-row bound.")


if __name__ == "__main__":
    main()
