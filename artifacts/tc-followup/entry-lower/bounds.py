"""Hindsight necessities for a no-error approval with positive outsider.

The true panel is known here. These tests can disprove sufficiency of a
depth profile. Passing them cannot replace the actual approval test.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

from reader import IDS, K, exact, high
from extremes import certificate, accepts


def price(depths, common, qualified, r, l, few, cap=2):
    """Cheapest extensions meeting two count constraints, ignoring geometry."""
    both = [i for i in common if depths[i] == r]
    required = K-sum(depths[i] == l for i in qualified)
    slots = sum(i in qualified for i in both)
    outside = sorted(l-depths[i] for i in qualified if i not in both and depths[i] < l)
    k = max(0, required)
    extra = 64*l
    for n in range(min(slots, k)+1):
        if k-n > len(outside):
            continue
        # n of the added full rows deplete the common pool at r.
        if not few and len(both)-n <= cap:
            continue
        lifts = max(0, len(both)-n-cap) if few else 0
        extra = min(extra, n*(l-r)+sum(outside[:k-n])+lifts)
    return min(64*l, sum(depths)+extra)


def floorroot(x):
    return isqrt(x.numerator//x.denominator)


def check(parts, subset, start, en, moments, expected, paid, grid=4, add=None):
    l = len(parts)-1
    dots = [[sum(g[i][j] for j in subset) for i in IDS] for g in parts]
    def key(i, h):
        return exact(dots[h][i], parts[h][i][i], i, 1)
    rank = sorted(IDS, key=lambda i: key(i, l), reverse=True)
    s = tuple(sorted(sorted(IDS, key=lambda i: key(i, start), reverse=True)[:K]))
    f = tuple(sorted(rank[:K]))
    assert min(moments(s, f, start)[:2]) > 0
    good = accepts(*moments(s, f, l))
    reference = [key(i, l) for i in IDS]
    w, o = reference[rank[K-1]], reference[rank[K]]
    assert w[0] >= o[0] > 0
    common = set(IDS)-set(s)-set(f)
    tail = [en[-1]-v for v in en]
    assert tail[-2] > tail[-1] == 0 and all(u >= v for u, v in zip(tail, tail[1:]))
    base = []
    for i in IDS:
        t = (o if i in f else w)[0]
        base.append(l if i in s or not good else next(
            j for j in range(start, l+1) if tail[j] < t or
            (tail[j] == t and dots[j][i] <= 0)))
    assert expected == sum(base) <= paid
    counters = dict(true=0, exclude=0, enter=0, tests=0)
    if not good:
        return expected, expected, int(good), counters, '-'

    @lru_cache(maxsize=None)
    def gap(h, alt):
        coef = {i: 4 for i in set(s)-set(alt)}
        coef.update({i: -4 for i in set(alt)-set(s)})
        return sum(x*y*(parts[-1][i][j]-parts[h][i][j])
                   for i, x in coef.items() for j, y in coef.items())

    @lru_cache(maxsize=None)
    def robust(h, alt):
        a, b, c = moments(s, alt, h)
        assert min(a, b) > 0
        return certificate(a, b, c, gap(h, alt), True)

    def entry_break(i, r, j, alt, theta):
        # Keep the other actual entrants and allow i to enter. The two
        # compensating common losers will never replace any winner.
        t = theta[0]
        a = dots[j][i]
        p = parts[j][i][i]
        if high(a, p, tail[j], i, 1) < theta:
            return False
        assert t > tail[j] > 0 and a > 0 and i in alt and i not in s
        direction = {k: 4 for k in set(s)-set(alt)}
        direction.update({k: -4 for k in set(alt)-set(s) if k != i})
        # Keep the fixed part after r through j at its true value.
        fixed = gap(r, alt)-gap(j, alt)
        norm2 = sum(x*y*(parts[-1][k][m]-parts[j][k][m])
                    for k, x in direction.items() for m, y in direction.items())
        prod = sum(x*(dots[-1][k]-dots[j][k]) for k, x in direction.items())
        perpendicular = F(norm2)-F(prod*prod, tail[j])
        axial = (prod-F(4*a*tail[j], t-tail[j]))**2/tail[j]
        rho = F(a*a, t-tail[j])-p
        assert fixed >= 0 and min(perpendicular, axial, rho) >= 0
        major = F(t, t-tail[j])
        d = 0
        for q in (range(grid+1) if perpendicular else (grid,)):
            x = 16*rho*major*q/grid
            y = 16*rho*(grid-q)/grid
            value = (fixed+axial+perpendicular+x+y
                     +2*(floorroot(x*axial)+floorroot(y*perpendicular)))
            d = max(d, value.numerator//value.denominator)
        a0, b0, c0 = moments(s, alt, r)
        assert min(a0, b0) > 0
        counters['tests'] += 1
        return not certificate(a0, b0, c0, d, True)

    lifted = hasattr(add, 'qualifying')
    least = add.last(base, common, l) if lifted else 64*l
    cheap = least
    book = []
    for r in range(min(base), l):
        required = [max(x, r) for x in base]
        active = {i for i in IDS if reference[i][0] >= tail[r]}
        if len(active) < K:
            continue
        few = 64*l if lifted else price(required, common, active, r, l, True)
        many = (add.qualifying(required, common, active, r, l, base) if lifted else
                price(required, common, active, r, l, False))
        cheap = min(cheap, few, many)
        least = min(least, few)
        if many >= least:
            book.append(f'{r}.{few}.{many}.s')
            continue
        if not robust(r, f):
            counters['true'] += 1
            book.append(f'{r}.{few}.{many}.t')
            continue
        for i in IDS:
            j = required[i]
            if j == l:
                continue
            assert i not in s
            if i in f:
                exclude = tuple(sorted((set(f)-{i}) | {rank[K]}))
                if not robust(r, exclude):
                    required[i] = l
                    counters['exclude'] += 1
                    continue
            alt = f if i in f else tuple(sorted(rank[:K-1]+[i]))
            theta = o if i in f else w
            while j < l and entry_break(i, r, j, alt, theta):
                j += 1
                counters['enter'] += 1
            required[i] = j
        cost = (add.qualifying(required, common, active, r, l, base) if lifted else
                price(required, common, active, r, l, False))
        if add is not None and cost < least:
            enhanced = add(parts, dots, tail, s, f, rank, r, required, common, active,
                           reference, moments, robust, gap, cost, least, entry_break, base)
            assert enhanced >= cost
            cost = enhanced
        assert cost >= many
        least = min(least, cost)
        book.append(f'{r}.{few}.{many}.{cost}')
    assert expected <= cheap <= least <= paid, (expected, cheap, least, paid)
    return cheap, least, int(good), counters, '/'.join(book)
