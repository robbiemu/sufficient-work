"""Small, independent enumerations of interacting switches. No model or data files."""
from itertools import product
from pathlib import Path
import random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"tc-overnight"/"shared"))
import block_search as bs


def brute(rows):
    losses = set()
    for weights in product(range(2), repeat=len(rows)):
        tab = [[sum(g[j][w][u] for g, w in zip(rows, weights)) for u in (0, 1)] for j in range(8)]
        for x in product(range(2), repeat=8):
            costs = [sum(tab[j][x[j]] for j in range(h, h+4)) for h in (0, 4)]
            losses.add(tuple(costs[::-1]))
    out = []
    for b, a in sorted(losses):
        if not out or a < out[-1][1]:
            out.append((b, a))
    return out


def run():
    seed = random.Random(20261225)
    unit = 1 << 219
    charged = fails = 0
    for n in range(1, 6):
        for level in (1, 2, 3, 11, 1000):
            rows = [[[[unit*seed.randrange(level) for _ in range(2)]
                       for _ in range(2)] for _ in range(8)] for _ in range(n)]
            check = bs.five(rows, 64*n, 896)
            assert sum(check["bytes"]) <= check["worst_bytes"]
            fails += check["errors_reuse"]
            meter = bs.Meter()
            answer = bs.both(rows, meter)
            reference = brute(rows)
            enumerated = bs.blind(rows, bs.Meter())
            assert reference == [p[:2] for p in enumerated] == [p[:2] for p in answer["new"]]
            assert answer["trace"]["used"] == meter.used
            assert answer["trace"]["peak"] <= meter.slots
            charged += 256*(1 << n)
    print("tables", 25, "joint masks", charged, "incorrect constant shifts", fails)
    try:
        bs.both(rows, bs.Meter(0, 0))
        raise AssertionError
    except bs.Stop as stop:
        assert stop.args[0]["used"] == 0
    # A single task can reverse its preferred clipping bit when a weight changes.
    rows = [[[[0, 3], [9, 1]], *[[[0,0], [0,0]] for _ in range(3)],
             [[6,6], [0,0]], *[[[0,0], [0,0]] for _ in range(3)]]]
    ans = bs.both(rows, bs.Meter())
    assert [v[:2] for v in ans["new"]] == [(0,1), (6,0)]
    assert [v[:2] for v in ans["old"]] == [(0,9), (6,0)]
    assert ans["joint"]["remaining_w"] == 1 and ans["joint"]["choices_x"][0] == [0, 1]
    print("minimal conflict", ans["old"], ans["new"], "zero-work stop verified")


if __name__ == "__main__":
    assert __debug__
    run()
