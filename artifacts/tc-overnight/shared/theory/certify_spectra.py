"""Exact rational bounds for the non-flat frame reduction and a budget replay."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

# Every square root has a rational enclosure of width 10^-12.
N = 10**12
H = F(".14")
P = F(".31")


def root(x):
    assert x >= 0
    return F(isqrt(x.numerator * N**2 // x.denominator), N)


def up(x):
    return root(x) + F(1, N)


DLO = root(2) - 1
DHI = up(2) - 1


def scalar_endpoints():
    assert 9 / (8 * root(3)) < F(".8") - F(".8")**3 / 6
    assert P**2 * (1 - F(".295")**2) > F(".295")**2
    assert F(".121") < H * (1 - F(".5")**2 / 2)
    sin_lo = F(".5") - F(".5")**3 / 6
    cos_lo = 1 - F(".5")**2 / 2 + F(".5")**4 / 24 - F(".5")**6 / 720
    assert (up(2) - sin_lo - cos_lo) * up(2) < F(".84") * H
    assert (1 - P) > (1 + P) / 2
    assert (1 - root(2) / 2)**2 < F(".086")
    assert (1 - root(F(".57")))**2 < F(".061")
    t = 1 / (2 * root(2))
    assert t + F(".8") * F(".086") < F(".4227")
    assert t + F(".061") < F(".4227")
    x = F(".4")
    assert x - x**3/6 + x**5/120 - x**7/5040 > F(".4227") * (1 - x*x/2 + x**4/24)
    assert t - t**3/3 + t**5/5 < F(".34") < g(F(".5"))
    assert 1 / up(F("1.25")) - H/root(2) > 1/root(2)
    assert 1 / up(1 + F(".57")**2) - F(".086")/root(2) > F(".8")
    assert g(F(".57")) > F(".363")
    assert (1 - F(".061")) / up(2) > F(".663")
    assert F(".363") - F(".34") > (1 - F(".663")) * F(".061")
    # Incremental charge for a third or later column.
    assert P * (F(".2") + P/root(2)) * F(".4") < F(".6")/6
    assert (F(".5") + P/root(2)) * F(".6") < (1 + root(F(".4")))**2 / 6
    # Large-a comparison.
    assert F(".30") * (1 + root(F(".70")))**2 >= 1
    assert 1 + (F(".3")/F("1.49"))**2 < F("1.021")**2
    assert F("1.021") * F("2.021") < 2 * F("1.7")
    assert 1/F("1.021") - F("1.09")**2/2 > F(".30")
    print("pivot, extra column and large slope bounds passed")


@lru_cache(maxsize=None)
def g(x):
    return (1+x)/up(1+x*x) - 1 if x else F(0)


@lru_cache(maxsize=None)
def cap(lo, hi):
    return min(H, P*hi, (1-root(lo))**2)


@lru_cache(maxsize=None)
def controls(lo, hi, a0, a1):
    """Upper bounds U,V and a lower bound L for a graph column."""
    u = H
    for _ in range(3):
        u = min(u, cap(max(0, lo-a1*u), min(1, hi+a1*u)))
    m = max(0, lo-a1*u)
    v = up(1 + min(1, hi+a1*u)**2 + u*u)
    z0, z1 = min(1-H, a0), min(1-H, a1)
    l = ((1-H-z1)/v + z0*m*(1+m)/up(1+(m+z1*u)**2+u*u)**3
         - (1-z0*z0)*u/root(2))
    return u, v, max(0, l)


@lru_cache(maxsize=None)
def k_lower(lo, hi):
    """Lower bound on (D(b,S)-S)/b including the limit at zero."""
    blo, bhi = root(1+lo*lo), up(1+hi*hi)
    s = cap(lo, hi)
    ratio = min(P, s/lo) if lo else P
    return (2/(bhi*(1+hi+bhi)) - hi*s/(blo*(1+blo))
            - s*ratio/(root(2)*blo**2))


def certify(a0, a1, b0, b1, k):
    ua, va, la = controls(a0, a1, a0, a1)
    ub, vb, lb = controls(b0, b1, a0, a1)
    shared = min(la/(1+a1*b1), lb/(1+a1*a1))
    cutoff = min(shared, DLO/(va*vb))
    if g(a0) + g(b0) + cutoff*max(0, a0*b0-ua*ub) >= 2*DHI:
        return "excluded"
    rate = min(shared, root(g(a0)*g(b0))/(va*vb))
    extra = rate*max(0, a0-ua*ub/b0) if b0 else 0
    second = k_lower(b0, b1) + extra
    alo, ahi = root(1+a0*a0), up(1+a1*a1)
    if a0 >= F(".7"):
        return "large" if second >= 1/alo else None

    r = cap(a0, a1)
    first = 1/ahi - r/(root(2)*alo**2)
    zlo = k*(1-a1)/(1+a1*a1)
    zhi = k*(1-a0)/(1+a0*a0)
    if zhi*(b1+r) > a0 and zhi*(1+P) > 1:
        return None
    cross = b1*r/(b1+r)
    for q in (zlo*b0, min(a1, zhi*(b1+r))):
        h = up(1+q*q)
        value = (up((1+q*q)/(1+a0*a0)+(zhi+cross*(a1-q)/(1+a0*a0))**2)
                 - zlo*((1-a1)+(1+a1)*q/(1+h))/(ahi*h))
        if value > min(first, second):
            return None
    return "pair"


def boxes():
    count = Counter()

    def check(a0, a1, b0, b1, k, depth=0):
        if b0 > a1:
            return
        b1 = min(a1, b1)
        ok = certify(a0, a1, b0, b1, k)
        if ok:
            count[ok] += 1
            return
        assert depth < 30, (a0, a1, b0, b1, k)
        if a1-a0 >= b1-b0:
            mid = (a0+a1)/2
            check(a0, mid, b0, b1, k, depth+1)
            check(mid, a1, b0, b1, k, depth+1)
        else:
            mid = (b0+b1)/2
            check(a0, a1, b0, mid, k, depth+1)
            check(a0, a1, mid, b1, k, depth+1)

    for start, end, lower, upper, k in [
            ("0", ".25", "0", ".25", ".75"),
            (".25", ".42", "0", ".42", "1"),
            (".42", ".5", "0", ".5", "1.5"),
            (".5", ".63", "0", ".3", "1"),
            (".5", ".63", ".3", ".63", "1.8"),
            (".63", ".7", "0", ".7", "1"),
            (".7", "1", "0", "1", "1")]:
        check(*map(F, (start, end, lower, upper, k)))
    print("rational boxes", dict(sorted(count.items())))


def line(c, s, n):
    assert 0 <= s <= c and n > 0 and c*c+s*s == n*n
    return F(c, n), F(s, n)


def integrate(first, second, kernel_scale):
    """Shared partial identity and a shared uniform draw for all adjacent inputs."""
    packed = []
    for columns in (first, second):
        for col in columns:
            assert len(col) == 11
            packed.append(col[:-1]+(col[-1]/kernel_scale,))
    targets = [col[:-1] for col in packed]
    cuts = sorted({F(0), F(1)} | {abs(x) for col in packed for x in col})
    assert cuts[-1] == 1
    losses = [F(0), F(0)]
    means = [[F(0)]*11 for _ in packed]
    for lo, hi in zip(cuts, cuts[1:]):
        for j, col in enumerate(packed):
            for i, x in enumerate(col):
                z = ((x > 0)-(x < 0)) if abs(x) >= hi else 0
                means[j][i] += (hi-lo)*z
                if i < 10:
                    losses[int(j >= len(first))] += (hi-lo)*(z-x)**2
    assert [tuple(row) for row in means] == packed
    assert [tuple(row[:-1]) for row in means] == targets
    return losses


def four_planes():
    p, q = line(4, 3, 5), line(40, 9, 41)
    r, u = line(12, 5, 13), line(24, 7, 25)
    x, y = line(60, 11, 61), line(2499, 100, 2501)
    axis = line(1, 0, 1)
    folds = p, q, r, u
    first = (p, y, axis, u)
    second = (axis, (x[0], -x[1]), r[::-1], axis)
    for (c, s), (v, w), fold in zip(first, second, folds):
        assert tuple(sorted([abs(c*v+s*w), abs(c*w-s*v)], reverse=True)) == fold

    def coeffs(directions, scale, extras, kernel):
        columns = []
        for j, (c, s) in enumerate(directions):
            col = [F(0)]*10
            col[2*j:2*j+2] = scale*c, scale*s
            columns.append(tuple(col)+(F(kernel),))
        for j, t in enumerate(extras, 8):
            col = [F(0)]*10
            col[j] = t
            columns.append(tuple(col)+(F(kernel),))
        return columns

    s1, s2 = F(2, 5), F(1, 3)
    b1 = coeffs(first, s1, (F(4, 5),), 3)
    b2 = coeffs(second, s2, (F(1, 2), F(1)), -7)
    loss1, loss2 = integrate(b1, b2, 7)
    n1, n2 = 4*s1*(1-s1)+F(4, 25), 4*s2*(1-s2)+F(1, 4)
    answer, budget = (loss1-n1)/s1, (loss2-n2)/s2
    weights = [c+s-1 for c, s in folds]
    assert answer == weights[0]+sum(y)-1+weights[3]
    assert budget == weights[2]+sum(x)-1 == F(374, 793)
    assert max(weights) < budget < sum(weights)-max(weights)
    candidates = []
    for mask in range(16):
        rem = budget - sum(w for j, w in enumerate(weights) if mask >> j & 1)
        for i, (c, s) in enumerate(folds):
            if mask >> i & 1 or not 0 <= rem <= weights[i]:
                continue
            other = sum(w for j, w in enumerate(weights) if j != i and not mask >> j & 1)
            rhs = answer - other + 1 - s*(1+rem)
            gap = c*c*(2-(1+rem)**2) - rhs**2
            assert rhs > 0 and gap >= 0
            candidates.append((gap, mask, i))
    assert len(candidates) == 12
    assert [v for v in candidates if v[0] == 0] == [(0, 4, 1)]
    print("four unequal folds", len(candidates), "candidates, unique optimum")
    print("normalized budget", budget, "answer", answer)
    print("actual budget", loss2, "answer", loss1)


def boundaries():
    # The two products have opposite orders of the same two singular values.
    p, q = line(4, 3, 5), line(40, 9, 41)
    u, v = (sum(w)-1 for w in (p, q))
    assert (u, v) == (F(2, 5), F(8, 41))
    assert u+v < u+2*v and u+v < 2*u+v
    print("mixed scales", u, v, "endpoint excesses", u+2*v, 2*u+v)
    # Two unit pivots with one common tail, squared singular values 1 and 361/289.
    a = F(6, 17)
    assert 1+2*a*a == F(19, 17)**2
    assert a*a/(1+a*a) == F(36, 325)
    cost = 2*(1+a)-1-F(19, 17)
    assert cost == F(10, 17)
    assert cost/2 < a-a**3/3 and cost/2 < DLO
    q0 = a*(1-a)/(1+a*a)
    slope = (a-q0)/(1+a*q0)
    charge = ((1+slope)/root(1+slope*slope)-1
              + up(q0*q0+a*a*(1+q0*q0)/(1+a*a)))
    assert q0 == F(66, 325) and slope == F(828, 5921)
    assert charge < F(".525") < cost
    print("common tail correlation", a*a/(1+a*a), "entrywise excess", cost)


if __name__ == "__main__":
    scalar_endpoints()
    boxes()
    four_planes()
    boundaries()
