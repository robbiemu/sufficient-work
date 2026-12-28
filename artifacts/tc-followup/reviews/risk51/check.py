"""Check the prefix cases, interpolation and two witness counts."""
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import ceil, comb, floor, lcm
from pathlib import Path

scale = 10**9
samples = comb(64, 32)


@cache
def wmax(n, m):
    if not m:
        return 0
    cases = []
    if m <= comb(n-1, 2):
        cases.append(wmax(n-1, m))
    if m >= n-1:
        z = m-n+1
        cases.append(wmax(n-1, z) + n*(n-1) + 4*z)
    return max(cases)


p, q, r = (F(comb(31, i), comb(57, i)) for i in (2, 3, 4))
means, variances = [], []
for z in range(10):
    m = 85+z
    adjacent = wmax(57, m) - 2*m
    means.append(m*p - F(z, 7))
    variances.append(m*p*(1-p) + adjacent*(q-p*p) + (m*(m-1)-adjacent)*(r-p*p))
assert min(means) >= F(99, 4) and max(variances) <= 317
assert 317 + F(81, 7) < 329
assert 329/(329+F(19, 4)**2) < F(17, 18)
seven = (comb(57, 32) + 7*comb(57, 31)*F(17, 18))/samples
assert ceil(scale*seven) == 49504492
print("Minimum mean and maximum ordinary variance", min(means), max(variances))
print("Seven rows", seven, ceil(scale*seven))

# At S7 = 431 two marked rows can still pass. Move one ordinary
# selection to a neighbor of row 0 to pick up one more edge.
edges = {(i, j) for i, j in combinations(range(64), 2)
         if i < 7 and not (i == 0 and 7 <= j < 17)}
edges.update(list(combinations(range(37, 64), 2))[:95])
degrees = [sum(i in e for e in edges) for i in range(64)]
assert len(edges) == 505 and sum(sorted(degrees, reverse=True)[:7]) == 431
draw = {0, 1, *range(7, 37)}
counts = [sum(set(e) <= subset for e in edges) for subset in (draw, draw-{7}|{37})]
assert counts == [51, 52]
print("Two marks at S7 = 431", *counts)


def risks(h):
    b = 64-h
    aa, ab, bb = comb(h, 2), h*b, comb(b, 2)
    den = lcm(aa, ab, bb)
    weights = [(comb(h, k)*comb(b, 32-k),
                den//aa*comb(k, 2), den//ab*k*(32-k), den//bb*comb(32-k, 2))
               for k in range(h+1)]
    for s in range(caps[h], 0, -1):
        low = max(0, s-505, ceil(F(s-ab, 2)))
        high = min(aa, s//2)
        assert low <= high
        loss = 0
        for wt, x, y, z in weights:
            mean = max(x*e+y*(s-2*e)+z*(505-s+e) for e in (low, high))
            loss += wt*max(0, 51*den-mean)
        yield s, ceil(F(646650366 - floor(F(scale*loss, den*samples)), 10))


caps = [min(63*h, 505+comb(h, 2), 1010) for h in range(65)]
excluded = []
for h in range(2, 33):
    for s, risk in risks(h):
        if risk*20 > scale:
            break
        excluded.append((risk, h, s))
        caps[h] -= 1
assert max(excluded)[0] == 49907093
print("Excluded pairs", len(excluded), "maximum risk and indices", *max(excluded))
caps[7] = min(431, caps[7])
print("Caps after seven rows", *caps[1:33])

# Work from the last degree back to the first. For a prefix sum s and
# next degree ceiling d, store the best remaining score.
best = {1010: [0]*64}
for i in range(64, 0, -1):
    weight = [d*d - sum(w*(d if i <= k else max(0, k-d))
                        for k, w in [(7, 13), (11, 10)]) for d in range(64)]
    row = {}
    for s in range(max(0, min(best)-63), min(caps[i-1], max(best))+1):
        value = -10**7
        seq = []
        for d in range(64):
            if s+d in best and best[s+d][d] != -10**7:
                value = max(value, weight[d]+best[s+d][d])
            seq.append(value)
        row[s] = seq
    best = row
wcap = best[0][63] + 63*(7*13+11*10)
assert wcap == 34757
grid = next(line for line in Path("verify.txt").read_text().splitlines()
            if line.startswith("Final grid"))
points = list(map(int, grid.split()[2:]))
lo = 50*16**2 + 14*15**2
hi = wmax(64, 505)
coordinate = F(16*(wcap-lo), hi-lo)
i = floor(coordinate)
last = points[i]+(coordinate-i)*(points[i+1]-points[i])
assert len(points) == 17 and max(points) == 51886836
assert ceil(max(*points[:i+1], last)) == 49840056
print("W interval and cap", lo, hi, wcap, "grid position", coordinate)
print("Interpolated value in billionths", last, ceil(last))


def witness(order, cutoff):
    assert sorted(order) == list(range(64))
    neighbours = [set() for _ in order]
    for a, b in combinations(order, 2):
        if a > b:
            neighbours[a].add(b)
            neighbours[b].add(a)
    assert sum(map(len, neighbours)) == 1010
    # Rediscover interchangeable vertices from the inversion graph.
    groups = []
    for v in range(64):
        for group in groups:
            u = group[0]
            if neighbours[v]-{u} == neighbours[u]-{v}:
                group.append(v)
                break
        else:
            groups.append([v])
    groups.sort(key=len)
    sizes = list(map(len, groups))
    passes = total = 0
    for take in product(*(range(n+1) for n in sizes[:-1])):
        k = 32-sum(take)
        if not 0 <= k <= sizes[-1]:
            continue
        subset = {v for group, n in zip(groups, take+(k,)) for v in group[:n]}
        edges = sum(len(neighbours[v] & subset) for v in subset)//2
        count = 1
        for n, x in zip(sizes, take+(k,)):
            count *= comb(n, x)
        total += count
        passes += count*(edges <= cutoff)
    assert total == samples
    print("Witness at", cutoff, "passes", passes, "risk", F(passes, samples))
    return passes


first = [22, 21, 23, *range(20, 6, -1), *range(24, 57), *range(6, -1, -1), *range(57, 64)]
second = [4, 5, 63, 6, 62, 61, 60, 59, *range(7, 56), 3, 2, 1, 0, 56, 57, 58]
assert witness(first, 51) == 20516311351281501
assert witness(second, 58) == 96614758329996907 > F(samples, 20)
