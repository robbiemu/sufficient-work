"""Internal AI audit of the saved one-bit fixed-library results."""
from bisect import bisect_left, bisect_right
from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import combinations, pairwise
import json
from pathlib import Path
import runpy
import subprocess
import sys


FOLLOWUP = Path(__file__).resolve().parents[2]
SOURCE = FOLLOWUP / "address-bit"
UNIT = 1 << 160
CASES = {
    "separate": (4174, 11815, 2505, 195271680),
    "fused": (4279, 11739, 2501, 191133696),
}


def mix(x, left, right):
    a, b = left
    c, d = right
    return F((c - x) * b + (x - a) * d, c - a)


def small_oracle(points, ids, budget, hard):
    feasible = [points[k][1] for k in ids if points[k][0] <= budget]
    if not hard:
        for i, j in combinations(ids, 2):
            if points[i][0] < budget < points[j][0]:
                feasible.append(mix(budget, points[i], points[j]))
    return min(feasible)


def check_small():
    original = runpy.run_path(str(SOURCE / "check.py"))["prices"]
    cases = 0
    for xs in combinations(range(6), 4):
        budgets = [*xs, *(F(x + y, 2) for x, y in pairwise(xs)), xs[-1] + 1]
        for ys in combinations(range(7), 4):
            points = list(zip(xs, reversed(ys)))
            tagged = [(x, y, i) for i, (x, y) in enumerate(points)]
            for hard in (True, False):
                full = [small_oracle(points, range(4), b, hard) for b in budgets]
                for claimed, j, _, _ in original(tagged, hard):
                    ids = [0, j] if j else [0]
                    worst = max(small_oracle(points, ids, b, hard) - a
                                for b, a in zip(budgets, full, strict=True))
                    assert worst == claimed
                    cases += 1
    assert cases == 4200
    example = [(0, 8), (1, 3), (2, 2), (3, 0)]
    for hard, expected in [(False, [8, 3, 2, F(7, 3)]), (True, [8, 3, 5, 6])]:
        costs = [max(small_oracle(example, sorted({0, j}), x, hard)
                     - small_oracle(example, range(4), x, hard) for x, _ in example)
                 for j in range(4)]
        assert costs == expected
    extended = [(0, 4), (1, 3), (2, 1), (3, 0)]
    deficits = [mix(x, extended[0], extended[1]) - y for x, y in extended]
    assert deficits == [0, 0, 1, 1] and extended[1][1] - extended[-1][1] == 3
    print("Small libraries checked against all feasible singleton and pair laws", cases)
    print("Four-point controls passed for both service rules and the extended chord")


def read_stack(name):
    table = FOLLOWUP / "frontier" / "tables" / (name + ".txt.gz")
    raw = gzip.decompress(table.read_bytes())
    receipt = FOLLOWUP / "frontier" / "receipts" / (name + ".json")
    meta = json.loads(receipt.read_bytes())["result"]
    assert sha256(raw).hexdigest() == meta["curve_sha256"]
    assert F(meta["unit"]) == F(1, UNIT)
    triples = [line.split() for line in raw.splitlines()]
    points = [(int(x), int(y)) for x, y, _ in triples]
    assert len(points) == meta["points"]
    assert all(x < z and y > w for (x, y), (z, w) in pairwise(points))
    return points, [int(tag, 16) for _, _, tag in triples], meta["hull_points"]


def hull(points):
    chain = []
    for i, (x, y) in enumerate(points):
        while len(chain) >= 2:
            a, b = points[chain[-2]]
            c, d = points[chain[-1]]
            if (d - b) * (x - c) < (y - d) * (c - a):
                break
            chain.pop()
        chain.append(i)
    return chain


def excess(points, ids, budgets, hard):
    """Compare a stored staircase or convex chain with feasible full rows."""
    worst = 0
    for i in budgets:
        k = bisect_right(ids, i) - 1
        x, y = points[i]
        served = points[ids[k]][1]
        if not hard and k + 1 < len(ids):
            served = mix(x, points[ids[k]], points[ids[k + 1]])
        worst = max(worst, served - y)
    return worst


def decode(banks, name, tag):
    actions = []
    second = first = 0
    for bank in banks:
        choices = bank["curves"][name]
        tag, k = divmod(tag, 1 << (len(choices) - 1).bit_length())
        x, y, codes = choices[k]
        second += x
        first += y
        actions.extend([i, a, hex(w)] for i, (a, w) in zip(bank["ids"], codes, strict=True))
    assert tag == 0 and [i for i, _, _ in actions] == list(range(168))
    return (second, first), actions


def query(name, rule, allowance, budget):
    args = [sys.executable, "-B", str(FOLLOWUP / "fixed-menu" / "query.py"),
            name, str(allowance), rule, str(budget)]
    return json.loads(subprocess.check_output(args))


def check_query(name, rule, points, tags, banks, j, allowance):
    hard = rule == "hard"
    floor = F(points[0][0], UNIT)
    below = query(name, rule, allowance, floor - F(1, UNIT))
    assert below["status"] == "infeasible" and below["entries"] == 2
    xj = F(points[j][0], UNIT)
    budget = xj if hard else (floor + xj) / 2
    result = query(name, rule, allowance, budget)
    assert result["status"] == "feasible" and result["entries"] == 2
    assert result["address_bits"] == 1 and F(result["minimum_second"]) == floor
    expected = [(1, j, F(1))] if hard else [(0, 0, F(1, 2)), (1, j, F(1, 2))]
    observed = [(o["index"], o["row"], F(o["mass"])) for o in result["options"]]
    assert expected == observed
    for o in result["options"]:
        i = o["row"]
        costs, actions = decode(banks, name, tags[i])
        assert costs == points[i] and actions == o["actions"]
    assert F(result["second"]) == budget
    assert F(result["first"]) == sum(p * points[i][1] / UNIT for _, i, p in observed)


def check_stack(name, targets, banks):
    hard_row, mean_row, witness, entry_bytes = CASES[name]
    points, tags, hull_size = read_stack(name)
    chain = hull(points)
    assert len(chain) == hull_size
    for left, right in pairwise(chain):
        assert all(y > mix(x, points[left], points[right]) for x, y in points[left + 1:right])
    last = len(points) - 1
    library = [(0,)] + [(0, j) for j in range(1, last + 1)]
    one_entry = F(points[0][1] - points[-1][1], UNIT)
    print(name, "efficient rows", len(points), "vertices", len(chain),
          "nonvertex price ties", 0, "one-entry excess", one_entry,
          "two-entry bytes", 2 * entry_bytes)
    for rule, j in [("hard", hard_row), ("mean", mean_row)]:
        hard = rule == "hard"
        bounds = [excess(points, ids, [max(0, k - 1) if hard else witness, last], hard)
                  for k, ids in enumerate(library)]
        optimum = min(bounds)
        assert [k for k, v in enumerate(bounds) if v == optimum] == [j]
        assert excess(points, (0, j), range(len(points)), hard) == optimum
        assert optimum / F(UNIT) == targets[(name, rule)]["minimax"]

        # Three entries suffice one tick below the two-entry threshold.
        third = last if hard and points[j][1] - points[last][1] == optimum else (
            j - 1 if hard else witness)
        three = sorted([0, j, third])
        assert hard or hull([points[k] for k in three]) == list(range(3))
        assert excess(points, three, range(len(points)), hard) <= optimum - 1

        p = bisect_left(chain, j)
        left, right = chain[p - 1:p + 1]
        assert left < j < right
        x, y = points[j]
        gap = y - mix(x, points[left], points[right])
        assert gap > 0
        restricted = min(bounds[k] for k in chain) if hard else min(
            excess(points, library[k], chain, False) for k in chain)
        extremes = excess(points, (0, last), range(len(points)), hard)
        assert format(float(restricted / UNIT), ".9f") == targets[(name, rule)]["vertices"]
        assert extremes / F(UNIT) == targets[(name, rule)]["extremes"]
        rounded = [f"{float(v):.6f}" for v in
                   (one_entry, optimum / F(UNIT), restricted / F(UNIT), extremes / F(UNIT))]
        assert (f"{j:,}", rounded) == targets[(name, rule)]["table"]
        print(rule, "unique second row", j, "exact excess", optimum / F(UNIT))
        print("chord rows", left, right, "strict first-loss gap", gap / UNIT)
        print("vertex-only excess", format(float(restricted / UNIT), ".9f"),
              "extremes excess", format(float(extremes / UNIT), ".9f"),
              "three-entry rows below threshold", *three)
        check_query(name, rule, points, tags, banks, j, optimum / F(UNIT))
        print("original query at exact optimum passed below the floor and on a feasible budget")


def main():
    assert __debug__
    transcript = (SOURCE / "check.txt").read_text().splitlines()
    targets = {}
    for i, line in enumerate(transcript):
        if line.startswith("minimax "):
            key = tuple(transcript[i - 1].split()[:2])
            targets[key] = dict(minimax=F(line.split()[1]), extremes=F(line.split()[-1]),
                                vertices=transcript[i - 2].split()[-1])
    assert len(targets) == 4
    for line in (SOURCE / "README.md").read_text().splitlines():
        if line.startswith(("| Separate ", "| Fused ")):
            label, one, row, best, vertices, extremes = [s.strip() for s in line.strip("|").split("|")]
            name, service = label.lower().split()
            rule = "mean" if service == "expected" else service
            targets[(name, rule)]["table"] = (row, [one, best, vertices, extremes])
    check_small()
    banks = json.loads((FOLLOWUP.parent / "tc-overnight/shared/fused/stack.json").read_bytes())["banks"]
    assert len(banks) == 96
    for name in CASES:
        check_stack(name, targets, banks)


if __name__ == "__main__":
    main()
