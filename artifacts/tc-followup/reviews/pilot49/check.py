"""Exact prefix tests, a degree-first dynamic program and two panel counts."""
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, comb, floor, prod


def risk(h, s):
    b = 64 - h
    ends = (max(0, s-505, ceil(F(s-h*b, 2))), min(comb(h, 2), s//2))
    assert ends[0] <= ends[1]
    total = F(0)
    for k in range(h+1):
        j = 32-k
        inside = F(comb(k, 2), comb(h, 2))
        cross = F(k*j, h*b)
        outside = F(comb(j, 2), comb(b, 2))
        mean = max(e*inside + (s-2*e)*cross + (505-s+e)*outside for e in ends)
        total += comb(h, k)*comb(b, j)*max(0, 49-mean)
    delta = total/comb(64, 32)
    return ceil(F(646650366 - floor(10**9*delta), 12)), delta


caps = [min(63*h, 505+comb(h, 2), 1010) for h in range(65)]
excluded = []
for h in range(2, 33):
    for s in range(caps[h], 0, -1):
        bound, _ = risk(h, s)
        if bound > 50_000_000:
            break
        excluded.append((bound, h, s))
        caps[h] = s-1
print("Caps at h from 2 through 32", *caps[2:33])
print("Excluded pairs", len(excluded), "worst (bound in billionths, h, sum)", max(excluded))
assert max(excluded) == (49_988_089, 8, 442)
print("Correction at (8,442)", risk(8, 442)[1])

# Process degrees in descending order. Ascending row counts permit repeats.
best = [[None]*(cap+1) for cap in caps]
best[0][0] = 0
for d in reversed(range(64)):
    for i in range(64):
        gain = d*d - 21*(d if i < 6 else max(0, 6-d))
        for s, old in enumerate(best[i]):
            if old is None or s+d > caps[i+1]:
                continue
            nxt = best[i+1][s+d]
            if nxt is None or nxt < old+gain:
                best[i+1][s+d] = old+gain
w_cap = 21*378 + best[64][1010]
assert w_cap == 33780
print("Penalized maximum", w_cap)


def panel(sizes, order, cutoff):
    # H lists blocks in order. A negative label reverses its block in F.
    blocks = range(1, len(sizes)+1)
    assert sorted(map(abs, order)) == list(blocks) and sum(sizes) == 64
    pos = {abs(v): j for j, v in enumerate(order)}
    pairs = [(i-1, j-1) for i, j in combinations(blocks, 2) if pos[i] > pos[j]]

    def count(t):
        return sum(comb(t[-v-1], 2) for v in order if v < 0) + sum(t[i]*t[j] for i, j in pairs)

    assert count(sizes) == 505
    total = passed = 0
    for t in product(*(range(s+1) for s in sizes)):
        if sum(t) == 32:
            ways = prod(comb(s, k) for s, k in zip(sizes, t))
            total += ways
            if count(t) <= cutoff:
                passed += ways
    assert total == comb(64, 32)
    print("Cutoff", cutoff, "passes", passed, "risk", F(passed, total))
    return passed


assert panel([7, 14, 2, 1, 33, 7], [-3, 4, -2, 5, -1, 6], 49) == 19826746449921285
assert panel([4, 2, 1, 49, 3, 4, 1], [2, 7, 3, -6, 4, -1, 5], 58) == 96614758329996907
