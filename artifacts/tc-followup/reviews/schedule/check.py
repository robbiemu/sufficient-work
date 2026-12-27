"""Independent accounting from the fixed masks, scalar cutoffs and saved first signs."""
from bisect import bisect_left
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb
from pathlib import Path
import gzip
import json
import sys


HERE = Path(__file__).resolve().parents[2] / "information"


def schedules(p):
    # First check after k rows. On a miss, optimum continuation costs 2p extra.
    best = {}

    def loss(n, k):
        return k - 1 if k == n else max(k - 1, 2*p + best[n-k])

    paths = {}
    for m in range(1, 65):
        best[m] = min(loss(m, k) for k in range(1, m+1))
        n, allowance = m, best[m]
        path = []
        while n:
            n -= max(k for k in range(1, n+1) if loss(n, k) <= allowance)
            path.append(m-n)
            allowance -= 2*p
        # Try every first decision directly, including the last possible row.
        excess = []
        for h in range(1, m+1):
            j = bisect_left(path, h)
            excess.append(path[j] + 2*p*(j+1) - (h + 2*p))
        assert max(excess) == best[m]
        paths[m] = path
    print("m 52", p, best[52], paths[52])
    return paths


def main():
    switch, common = [json.loads((HERE / name).read_bytes())["panels"]
                      for name in ("switch.json", "common.json")]
    counts = Counter()
    refusals = []
    for s, c in zip(switch, common, strict=True):
        assert s["idx"] == c["idx"]
        lookup = {(r["a"], r["b"]): r for r in c["rows"]}
        assert len(lookup) == len(c["rows"])
        for row in s["rows"]:
            counts[row["status"]] += 1
            if row["status"] != "variable":
                assert row["truth"] == (row["status"] == "constant_yes")
                continue
            a, b = row["a"], row["b"]
            changed = {i for i in range(64) if (a ^ b) >> i & 1}
            k = len(changed)
            assert k == row["count"]
            counts["switched"] += k
            early = F(row["switch"]) < max(F(t) for _, t in row["points"])
            assert early == row["admissions"][0][1]["answer"]
            if early:
                assert row["truth"] and (a, b) not in lookup
                counts["early"] += k
                counts["pairs"] += comb(k, 2)
                continue
            r = lookup.pop((a, b))
            m, h = len(r["order"]), r["chain"].count("both")
            assert k == r["switch"] and k+h == r["charged"] and h <= m
            assert r["chain"] == ["both"]*h + ["yes" if row["truth"] else "no"]
            assert k+m == len(changed.union(r["order"]))
            if k+m < 64:
                missing = sorted(set(range(64)).difference(changed, r["order"]))
                print("omitted", s["idx"], missing, k, m, h)
            counts["pairs"] += comb(k+h, 2)
            counts["both"] += h
            counts[r["chain"][-1]] += m+1-h
            refusals.append((k, m, h))
        assert not lookup
    print("totals", sorted(counts.items()))
    n = counts["variable"]
    requests = n + counts["constant_yes"] + counts["constant_no"]
    rows, dots = counts["switched"], n + 2*len(refusals)
    active = [(k, m, h) for k, m, h in refusals if h]
    print("direct", 64*requests, 3*requests)
    print("after constants", 64*n, 3*n)
    full = counts["early"] + 64*len(refusals)
    print("after threshold", full, dots)
    print("after zero", rows + sum(64-k for k, m, h in active), dots + 2*len(active))
    for b in (1, 2, 4, 8, 16, 32, 64):
        checks = [((h+b-1)//b, m) for _, m, h in active]
        print("batch", b, rows + sum(min(b*j, m) for j, m in checks),
              dots + 2*sum(j for j, m in checks))
    policies = {}
    for p in (F(1, 64), F(1, 4), F(1), F(4)):
        policies[p] = paths = schedules(p)
        nr, nd = rows, dots
        for _, m, h in active:
            j = bisect_left(paths[m], h)
            nr += paths[m][j]
            nd += 2*(j+1)
        print("price", p, nr, nd, nr+p*nd, "threshold", full+p*dots)

    # After the independent totals, check the omitted ID and compare exact schedules.
    raw = (HERE.parent / "selection/qwen/final-11.json.gz").read_bytes()
    columns = zip(*json.loads(gzip.decompress(raw))["grams"], strict=True)
    g = {}
    for pair, parts in zip(combinations_with_replacement(range(68), 2), columns, strict=True):
        if pair in ((8, 8), (8, 67), (67, 67)):
            value = 0.
            for x in parts:
                value += x
            g[pair] = F(value)
    assert g[8, 8] + g[67, 67] == 2*g[8, 67]
    sys.path.insert(0, str(HERE))
    from contractions import optimum
    for p, paths in policies.items():
        for m, path in paths.items():
            assert tuple(path) == optimum(m, p)[1]
    print("panel 11 candidate 8 equals query 67, all 256 schedules agree")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    main()
