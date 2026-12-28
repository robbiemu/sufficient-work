"""Extra necessary observations from changing two possible entrants."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations

from bounds import price, floorroot
from reader import IDS, high, K
from extremes import certificate


def branch(depth, edges, price_now, cap, steps=500):
    """Lower bound on cost of simultaneous disjunctive constraints.

    An edge (i,a,j,b) requires depth i >= a OR depth j >= b.
    Every unfinished branch is charged only its already forced work.
    """
    count = [0, 0]

    def descend(p, e, limit):
        count[0] += 1
        floor = price_now(p)
        if floor >= limit or not e:
            return min(floor, limit)
        if count[0] > steps:
            count[1] += 1
            return floor
        loads = {}
        for i, a, j, b in e:
            loads[i] = loads.get(i, 0)+1
            loads[j] = loads.get(j, 0)+1
        pivot = max(loads, key=loads.get)
        urgent, rest = [], []
        for i, a, j, b in e:
            if i == pivot:
                urgent.append((a, j, b))
            elif j == pivot:
                urgent.append((b, i, a))
            else:
                rest.append((i, a, j, b))
        for y in sorted({p[pivot]} | {a for a, j, b in urgent}, reverse=True):
            q = p[:]
            q[pivot] = y
            for a, j, b in urgent:
                if a > y:
                    q[j] = max(q[j], b)
            rem = [(i, a, j, b) for i, a, j, b in rest if q[i] < a and q[j] < b]
            limit = min(limit, descend(q, rem, limit))
            if limit <= floor:
                break
        return limit

    return descend(depth, edges, cap), count


def twice(parts, dots, tail, s, r, alt, i, x, j, y, theta, moments):
    """Try the two longest axes with signs chosen together."""
    t = theta[0]
    if tail[x] >= t or tail[y] >= t:
        return True
    # Constant contribution, holding tails of all other rows fixed.
    d = {k: 4 for k in set(s)-set(alt)}
    d.update({k: -4 for k in set(alt)-set(s)})
    l = len(parts)-1
    paid = {k: (x if k == i else y if k == j else l) for k in d}
    assert d[i] == d[j] == -4
    z = sum(u*v*(parts[min(paid[k], paid[m])][k][m]-parts[r][k][m])
            for k, u in d.items() for m, v in d.items())
    def prod(b):
        return sum(d[k]*(dots[c][k]-dots[b][k]) for k, c in paid.items() if c > b)
    def shift(k, b):
        a = dots[b][k]
        radius = F(a*a, t-tail[b])-parts[b][k][k]
        assert a > 0 and radius >= 0
        return F(-4*a, t-tail[b]), 16*radius*t/(t-tail[b])
    u, a = shift(i, x)
    v, b = shift(j, y)
    cross = tail[max(x, y)]
    z += 2*u*prod(x)+2*v*prod(y)+u*u*tail[x]+v*v*tail[y]+2*u*v*cross
    xi = prod(x)+u*tail[x]+v*cross
    xj = prod(y)+v*tail[y]+u*cross
    assert z >= 0
    # The two signed axes have cosine cross/sqrt(tail[x]*tail[y]).
    # Take a lower enclosure of the larger value over their common sign.
    alpha = floorroot(a*xi*xi/tail[x])
    beta = floorroot(b*xj*xj/tail[y])
    if xi*xj >= 0:
        linear = alpha+beta
    else:
        linear = max(0, abs(alpha-beta)-1)
    trial = (z+a+b+2*linear
             +2*floorroot(a*b*cross*cross/(tail[x]*tail[y])))
    bad = not certificate(*moments(s, alt, r), trial.numerator//trial.denominator, True)
    return bad


class Pair:
    def __init__(self):
        self.constraints = self.search = self.capped = self.dual = 0

    def __call__(self, parts, dots, tail, s, f, rank, r, initial, common, active,
                 reference, moments, robust, gap, cost, least, entry_break, base):
        l = len(parts)-1
        lifted = hasattr(self, 'qualifying')
        few = 64*l if lifted else price(initial, common, active, r, l, True, cap=3)
        cutoff = min(least, few)
        def charge(profile):
            if lifted:
                return self.qualifying(profile, common, active, r, l, base)
            return price(profile, common, active, r, l, False, cap=3)
        if charge(initial) >= cutoff:
            return max(cost, cutoff)

        @lru_cache(maxsize=None)
        def upper(i, h):
            return high(dots[h][i], parts[h][i][i], tail[h], i, 1)

        edges = []
        for i, j in combinations([k for k in IDS if initial[k] < l], 2):
            low, second = initial[i], initial[j]
            if i not in f and j not in f:
                cut2 = reference[rank[K-2]]
                if upper(i, low) < cut2 or upper(j, second) < cut2:
                    continue
            order = [k for k in rank[:K+2] if k != i and k != j]
            keep = tuple(sorted(order[:K]))
            if keep != f and reference[order[K-1]][0] > 0 and not robust(r, keep):
                edges.append((i, l, j, l))
                continue
            # Just one new selected candidate and one arbitrary exclusion.
            for k, m in ((i, j), (j, i)):
                if m not in f and not (k in f and m == rank[K]):
                    continue
                theta = reference[order[K-1]]
                alt = tuple(sorted(order[:K-1]+[k]))
                if reference[order[K-2]][0] <= 0:
                    continue
                h = initial[k]
                while h < l and upper(k, h) > theta:
                    if tail[h] < theta[0] and not entry_break(k, r, h, alt, theta):
                        break
                    h += 1
                if h > initial[k]:
                    edges.append((k, h, m, l))

            # Both become winners. Each must outrank the same first excluded ID.
            theta = reference[order[K-2]]
            if theta[0] <= 0 or upper(i, low) < theta or upper(j, second) < theta:
                continue
            alt = tuple(sorted(order[:K-2]+[i, j]))
            x, y = low, l-1
            while x < l and y >= second and upper(i, x) > theta:
                if upper(j, y) > theta:
                    self.dual += 1
                    if twice(parts, dots, tail, s, r, alt, i, x, j, y, theta, moments):
                        edges.append((i, x+1, j, y+1))
                        x += 1
                        continue
                y -= 1
        self.constraints += len(edges)
        value, (n, m) = branch(initial, edges, charge, cutoff)
        self.search += n
        self.capped += m
        return max(cost, value)
