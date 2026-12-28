"""A strict pair of rankings beyond the deletion and seven-row hypotheses."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb

# The first order is increasing. Six universal, four high ordinary, 32
# common neighbors, eight isolated swaps, six isolated ordinary vertices.
full = list(range(63, 57, -1))+[35, 34, 33, 32]+list(range(32))
for i in range(36, 52, 2):
    full.extend((i+1, i))
full.extend(range(52, 58))
assert sorted(full) == list(range(64))
edges = [(x, y) for x, y in combinations(full, 2) if x > y]
assert len(edges) == 505
degree = [sum(i in e for e in edges) for i in range(64)]
assert degree == [10]*32+[41]*4+[7]*16+[6]*6+[63]*6
signed = sum((38-degree[x])*(38-degree[y]) for x, y in edges)
spread = sum(i*i for i in degree)-Q(1010**2, 64)
assert signed < 0 and spread > 9000
print("spread", spread, "signed edge sum", signed)

count = total = ordinary = 0
for r in range(7):
    for h in range(5):
        for s in range(9):
            for t in range(9-s):
                pairs = comb(8, s)*comb(8-s, t)*2**t
                for z in range(7):
                    a = 32-r-h-2*s-t-z
                    if not 0 <= a <= 32:
                        continue
                    ways = comb(6, r)*comb(4, h)*pairs*comb(6, z)*comb(32, a)
                    total += ways
                    y = comb(h, 2)+h*a+s
                    if y+32*r-comb(r+1, 2) <= 57:
                        count += ways
                    if r == 1 and y <= 26:
                        ordinary += ways//6
assert total == comb(64, 32)
assert 20*count < total and 10000*ordinary <= 4411*comb(58, 31)
print("ordinary passes", ordinary, "of", comb(58, 31), f"{ordinary/comb(58, 31):.10f}")
print("pilot passes", count, "of", total, f"{count/total:.10f}")
