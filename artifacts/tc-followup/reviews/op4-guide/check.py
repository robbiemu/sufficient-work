"""Small controls for the quantization guide. Run from the repository root."""

import json
import re
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
from pathlib import Path


FOLLOWUP = Path("artifacts/tc-followup")
OVERNIGHT = Path("artifacts/tc-overnight")


def read_json(path):
    return json.loads(path.read_text())


def local_links():
    guide = FOLLOWUP / "reports/op4.md"
    targets = re.findall(r"\[[^\]]+\]\(([^)]+)\)", guide.read_text())
    paths = [target for target in targets if "://" not in target]
    headings = 0
    for target in paths:
        name, _, fragment = target.partition("#")
        page = guide.parent / name
        assert page.is_file(), target
        if fragment:
            sections = re.findall(r"^#{1,6} (.+)$", page.read_text(), re.MULTILINE)
            anchors = [re.sub(r"[^\w\s-]", "", s.casefold()).replace(" ", "-") for s in sections]
            assert fragment in anchors, target
            headings += 1
    print(len(paths), "local guide links resolve, including", headings, "heading targets")


def rank(rows):
    """Exact row rank with one pivot per independent row."""
    pivots = {}
    for row in rows:
        current = list(map(F, row))
        for j, pivot in sorted(pivots.items()):
            coefficient = current[j]
            current = [a - coefficient * b for a, b in zip(current, pivot)]
        for j, coefficient in enumerate(current):
            if coefficient:
                pivots[j] = [a / coefficient for a in current]
                break
    return len(pivots)


def weighted_contacts():
    # For two lines at angle pi/4, halving the endpoint costs puts the
    # larger loss below 0.21. Fixed axes force one fold to be at least pi/8.
    assert 99**2 > 2 * 70**2
    assert (F(99, 70) - 1) / 2 < F(21, 100)
    assert 1 + F(70, 99) > F(13, 10)**2
    print("Two unit lines, fixed axes force a loss above 0.30, fair modes keep both below 0.21")
    scales = ((F(3, 4), F(1, 2)), (F(3, 4), F(1, 2)),
              (F(1), F(1, 4)), (F(1, 4), F(1)))
    folds = (F(2, 5), F(2, 5), F(4, 13), F(6, 25))
    points = set()
    for switches in product((0, 1), repeat=4):
        costs = [(b * w * x, a * w * (1 - x)) for (a, b), w, x in
                 zip(scales, folds, switches)]
        points.add(tuple(map(sum, zip(*costs))))
    price = F(3, 2)
    support = min(first + price * second for second, first in points)
    contacts = sorted(p for p in points if p[1] + price * p[0] == support)
    assert contacts == [(F(1, 13), F(33, 50)), (F(18, 65), F(9, 25)),
                        (F(31, 65), F(3, 50))]
    midpoint = tuple((a + b) / 2 for a, b in zip(*contacts[:2]))
    assert midpoint == (F(23, 130), F(51, 100))
    assert midpoint not in points and midpoint[1] + price * midpoint[0] == support
    print("Four planes, three whole-plane switch contacts, midpoint strictly between contacts")


def incidence_floor():
    a, b = F(1, 2), F(1, 128)
    c = [F(j, 16) for j in range(1, 11)]
    first = 10 * a * (1 - a) + 20 * b * (1 - b)
    second = sum(x * (1 - x) for x in c)
    assert (first, second) == (F(10875, 4096), F(495, 256))
    assert [2 * k * 35 for k in [14, 19, 20]] == [980, 1330, 1400]
    assert b / 64 == F(1, 8192)
    scale = 10**12
    length_upper = 0
    for j in range(1, 5):
        row = [1] * j + [-j] + [0] * (4 - j)
        jumps = sum(abs(x - y) for x, y in combinations(row, 2))
        norm_lower = F(isqrt((sum(x * x for x in row)) * scale**2), scale)
        length_upper += jumps / norm_lower
    extra = b * (length_upper - 20)
    assert F(8129, 1_000_000) < extra < F(8130, 1_000_000)
    print("Original endpoint", first, second, "independent construction below 0.008130 extra")


def source_rank_boundary():
    edges = list(combinations(range(1, 6), 2))
    b = F(1, 128)
    cycle = {(1, 2): 2, (2, 3): 1, (2, 4): 1, (1, 3): -1, (1, 4): -1}
    lam = [cycle.get(edge, 0) for edge in edges]
    ratios = [F(j + 2) for j in range(10)]
    ratios[edges.index((2, 3))] = 1 - b
    ratios[edges.index((2, 4))] = 1 - 3 * b
    normal = lam + [-x * y for x, y in zip(lam, ratios)]
    targets = []
    for j in range(10):
        row = [F(0)] * 20
        row[j], row[j + 10] = F(1, 2), F(1, 2) / ratios[j]
        targets.append(row)
    for i in range(1, 6):
        targets.append([b * (int(u == i) - int(v == i)) for u, v in edges] + [0] * 10)
    assert rank(targets) == 14
    assert all(sum(a * y for a, y in zip(normal, row)) == 0 for row in targets)

    # Use the identity as the first 15 weight columns. Five zero columns
    # permit the bounded private rows to span exactly the chosen hyperplane.
    private = list(targets)
    for j in range(1, 20):
        row = [F(0)] * 20
        row[j], row[0] = F(1), -F(normal[j], normal[0])
        size = max(map(abs, row))
        row = [x / size for x in row]
        if rank(private + [row]) > rank(private):
            private.append(row)
    assert len(private) == 20 and rank(private) == 19
    assert max(abs(x) for row in private for x in row) <= 1
    assert all(sum(x * y for x, y in zip(row, normal)) == 0 for row in private)
    assert private[:15] == targets
    # The same private space fails the necessary integer test at weight rank 14.
    digits = {(x + 3 * y): (x, y) for x, y in product((-1, 0, 1), repeat=2)}
    assert len(digits) == 9 and digits[0] == (0, 0)
    column = [digits[-x][1] for x in lam]
    correction = [sum(t * (int(u == i) - int(v == i)) for (u, v), t in zip(edges, column))
                  for i in range(1, 6)]
    assert correction == [-1, 1, 0, 0, 0]
    print("Same private hyperplane, full weight rank 15 gives identity copying at width 20")


def cycle_contracts():
    # Xi touches Yi and Y(i+1). Only the final wrap edge has negative sign.
    costs = {}
    for x in product((-1, 1), repeat=3):
        for y in product((-1, 1), repeat=3):
            losses = [int(x[i] != y[i]) + int(x[i - 1] != (-1 if i == 0 else 1) * y[i])
                      for i in range(3)]
            costs.setdefault(y[:2], []).append((losses[2], sum(losses[:2])))
    all_costs = set().union(*(set(points) for points in costs.values()))
    assert {(1, 0), (0, 1)} <= all_costs and min(sum(p) for p in all_costs) == 1
    floor = sum(F(min(second for _, second in points), 4) for points in costs.values())
    assert floor == F(1, 2)
    print("Negative six-cycle, second floor 0 with scalar marginals, 1/2 with independent inputs")


def receipt_counts():
    census = read_json(OVERNIGHT / "reviews/census/check.json")
    assert (census["precheck"], census["tile"]["n"],
            census["tile"]["projections_with_unsupported"]) == (120, 168, 37)
    stages = census["row"]["work_stops"]
    assert census["row"]["n"] - len(stages) == 161
    receipts = FOLLOWUP / "frontier/receipts"
    total_points = total_pairs = 0
    for number, prior, _ in stages:
        row = read_json(receipts / f"row-{number}.json")["result"]
        assert prior == row["history"]["census"]
        assert prior + row["pairs_with_tile"] - row["tile_pairs"] > 50_000_000
        total_points += row["points"]
        total_pairs += row["pairs_with_tile"]
    assert (total_points, total_pairs) == (784_791, 208_710_996)
    fusion = read_json(OVERNIGHT / "reports/fusion.json")["meta"]
    for name, points, size in (("separate", 29_974, 195_271_680), ("fused", 29_650, 191_133_696)):
        assert read_json(receipts / f"{name}.json")["result"]["points"] == points
        assert fusion["weight_bytes"] + fusion[f"{name}_xbytes"] == size
    penalty = read_json(receipts / "penalty.json")["result"]
    assert [round(F(penalty[key]["delta"]), 5) for key in ("minimum", "maximum")] == [
        F("20.96446"), F("178.76635")]
    native = read_json(FOLLOWUP / "calibration/native_summary.json")
    for key, passes in (("flat", 119), ("cubic", 168)):
        rows = list(native["rows"][key].values())
        assert len(rows) == 168 and sum(r["screen"] for r in rows) == passes
        assert all(r["verdict"] == "yes" and 0 <= r["low"] <= r["high"] < 0.25 for r in rows)
        assert all(r["size"] == 16 + r["m"] + 64 * (4 * r["m"] + 512) for r in rows)
        assert sum(r["size"] for r in rows) == 83_668_608
    print("Archived row, bank, numeric bracket and field counts matched")


if __name__ == "__main__":
    assert __debug__
    local_links()
    weighted_contacts()
    incidence_floor()
    source_rank_boundary()
    cycle_contracts()
    receipt_counts()
