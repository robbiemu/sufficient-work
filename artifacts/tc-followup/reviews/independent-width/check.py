"""Exact independent rounding at the width and private-rank boundaries."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import ceil, floor, lcm


def rank(rows):
    pivots = {}
    for row in rows:
        v = list(map(F, row))
        for j in range(len(v)):
            if not v[j]:
                continue
            if j not in pivots:
                pivots[j] = [t / v[j] for t in v]
                break
            v = [t - v[j]*p for t, p in zip(v, pivots[j])]
    return len(pivots)


n, s = 5, 10
m = n+s
labels = range(1, s+1)
a = F(1, 2)
edges = dict(enumerate(combinations(range(1, n+1), 2), 1))
paths = {8: {2: -1, 3: 1}, 10: {3: -1, 4: 1}}


def check(name, merged, width, private, h, q, b=F(1, 128), cycle=False):
    star = a/(1-b)
    c = {j: F(j, 16) for j in labels}
    for j, sign in merged.items():
        c[j] = star if sign == 1 else 1-star
    if cycle:
        c[2] = F(192, 1027)
        assert a/c[2]-a/c[3] == b
        assert {star, 1-star}.isdisjoint(c.values())
    assert len(set(c.values())) == s-int(name == 'tie')
    assert 0 < b < F(1, 2*n) and all(0 < z < 1 for z in c.values())
    inc = {j: [int(u == i)-int(v == i) for i in range(1, n+1)]
           for j, (u, v) in edges.items()}
    channels, target = [], []
    for j in labels:
        e = [int(i == j) for i in labels]
        top = e+[0]*n
        target.append([a*x for x in e]+[b*x for x in inc[j]])
        if j in merged:
            sign = merged[j]
            channels.append(([star*x for x in e]+[-x for x in inc[j]],
                             [(1-b)*x for x in e]+[sign*x for x in e]))
            if sign < 0:
                channels.append((top, [0]*s+e))
        else:
            channels.append((top, [a*x for x in e]+[c[j]*x for x in e]))
            u, v = [b*x for x in e], [0]*s
            for i, sign in merged.items():
                u[i-1] = paths[i].get(j, 0)
                v[i-1] = sign*u[i-1]
            if cycle:
                v[1] = v[2] = {2: 1, 3: -1, 8: 1}.get(j, 0)
            channels.append(([0]*s+inc[j], u+v))
    target.extend([[c[j]*int(i == j) for i in range(1, m+1)] for j in labels])
    X, Y = zip(*channels)
    assert len(channels) == width and rank(X) == rank(target) == m-1
    assert all(abs(t) <= 1 for row in X+Y for t in row)
    projected = [[y[j-1]-y[s+j-1]*a/c[j] for j in labels] for y in Y]
    assert rank(Y) == private and rank(projected) == private-s
    if name == 'direct':
        assert lcm(*((a/c[j]).denominator for j in labels if j != 8)) == 315
        assert rank([r[:7]+r[8:] for r in projected]) == 9

    assigned = [set() for _ in channels]
    losses = [F(0), F(0)]
    for j, column in enumerate(target):
        for i, t in enumerate(column):
            # At one coordinate the channel products are independent signed
            # Bernoulli variables, with constants included at the endpoints.
            terms = [x[i]*y[j] for x, y in channels]
            assert sum(terms) == t
            assert sum(map(floor, terms)) == floor(t)
            assert sum(map(ceil, terms)) == ceil(t)
            losses[j//s] += sum(abs(p)-p*p for p in terms)
            for l, p in enumerate(terms):
                if p % 1:
                    assigned[l].add(j % s+1)
    assert max(map(len, assigned)) == 1 and assigned.count(set()) == q
    counts = Counter(j for group in assigned for j in group)
    assert set(counts) == set(labels) and list(counts.values()).count(1) == h
    assert width == 2*s-h+q
    assert losses == [s*a*(1-a)+2*s*b*(1-b), sum(z*(1-z) for z in c.values())]
    if name == 'direct':
        assert losses == [F(10875, 4096), F(7983791, 4129024)]
    print(name, width, private, h, q, 2*width*(m+2*s), *losses)


if __name__ == '__main__':
    assert __debug__
    print('case width rankY singletons unassigned bits D1 D2')
    check('original', {}, 20, 20, 0, 0)
    check('direct', {8: 1}, 19, 19, 1, 0)
    check('shift', {8: -1}, 20, 20, 1, 1)
    check('both', {8: 1, 10: -1}, 19, 19, 2, 1)
    check('near-limit', {8: -1, 10: 1}, 19, 19, 2, 1, F(1, 11))
    check('tie', {8: 1, 10: 1}, 18, 18, 2, 0)
    check('cycle', {}, 20, 19, 0, 0, cycle=True)
