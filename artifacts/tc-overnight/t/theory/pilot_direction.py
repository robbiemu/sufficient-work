"""Exact checks of the centered update gate and its one-row obstruction."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isqrt


def dot(x, y):
    return sum((a*b for a, b in zip(x, y, strict=True)), F(0))


def norm2(x):
    return dot(x, x)


def minus(x, y):
    return tuple(a-b for a, b in zip(x, y, strict=True))


def times(t, x):
    return tuple(t*a for a in x)


def sum_rows(rows, ids):
    return tuple(sum((rows[i][j] for i in ids), F(0)) for j in range(len(rows[0])))


def score_key(g, m, i):
    """Signed squared cosine multiplied by the common squared validation norm."""
    a = dot(g, m)
    return (a*abs(a)/norm2(g), -i)


def top(rows, m, k):
    return tuple(sorted(range(len(rows)), key=lambda i: score_key(rows[i], m, i),
                        reverse=True)[:k])


def contrast(rows, ids, centered):
    out = sum_rows(rows, ids)
    if centered:
        mean = times(F(len(ids), len(rows)), sum_rows(rows, range(len(rows))))
        out = minus(out, mean)
    return out


def above(x, y, c):
    assert 0 < c <= 1 and norm2(x) > 0 and norm2(y) > 0
    d = dot(x, y)
    return d > 0 and d*d >= c*c*norm2(x)*norm2(y)


def verify_outcome(rows, m, s, c, centered=True):
    f = top(rows, m, len(s))
    x = contrast(rows, s, centered)
    y = contrast(rows, f, centered)
    assert above(x, y, c)
    return len(set(f) - set(s))


def sqrt_up(u, scale=10**9):
    """A rational upper bound requiring no floating-point square root."""
    assert u >= 0
    n = isqrt((u.numerator * scale**2) // u.denominator)
    n += int(F(n*n, scale**2) < u)
    r = F(n, scale)
    assert (r == 0 or (r-F(1, scale))**2 < u) and u <= r*r
    return r


UNBOUNDED = object()


def winner_ball(h, m, t2):
    """One-dimensional unread support. t2 is the squared positive pilot threshold."""
    a, v = dot(h, m[:-1]), m[-1]
    assert norm2(h) > 0 and t2 > 0
    delta = t2 - v*v
    if delta < 0 or (delta == 0 and a > 0):
        return UNBOUNDED
    if a <= 0 or a*a < delta*norm2(h):
        return None
    center = a*v/delta
    radius2 = t2*(a*a-delta*norm2(h))/(delta*delta)
    return center, radius2


def margin(p, q, d, c, z=F(1)):
    """Every common body center is safe if the margin is nonnegative."""
    den = 2-c*(z+1/z)
    assert z > 0 and den > 0
    return 2*dot(p, q) - c*(z*norm2(p)+norm2(q)/z) - (1-c*c)*d*d/den


def gate(heads, m, s, probes, c, centered=True, scales=(F(1),)):
    """Conservative threshold ties. Returns a minimum certified margin or None."""
    assert set(s) <= probes.keys() and 0 < c < 1
    n, k = len(heads), len(s)
    assert 0 < k < n
    scales = tuple(F(z) for z in scales)
    assert scales and all(z > 0 and c*(z+1/z) < 2 for z in scales)
    pilot = sorted(probes, key=lambda i: score_key((*heads[i], probes[i]), m, i),
                   reverse=True)
    last = pilot[k-1]
    if score_key((*heads[last], probes[last]), m, last)[0] <= 0:
        return None
    p = contrast(heads, s, centered)
    if not norm2(p):
        return None
    margins = []
    for r in range(min(k, n-len(pilot))+1):
        prefix = pilot[:k-r]
        dh = minus(sum_rows(heads, s), sum_rows(heads, prefix))
        db = sum((probes[i] for i in s), F(0))-sum((probes[i] for i in prefix), F(0))
        if r == 0:
            margins.append(max(margin(p, minus(p, dh), abs(db), c, z)
                               for z in scales))
            continue
        j = pilot[k-r]
        t2 = score_key((*heads[j], probes[j]), m, j)[0]
        assert t2 > 0
        values = []
        for i, h in enumerate(heads):
            if i in probes:
                continue
            ball = winner_ball(h, m, t2)
            if ball is UNBOUNDED:
                return None
            if ball is None:
                continue
            center, rad2 = ball
            q = minus(p, minus(dh, times(r, h)))
            d = abs(db-r*center) + r*sqrt_up(rad2)
            values.append(max(margin(p, q, d, c, z) for z in scales))
        if len(values) >= r:
            margins.append(sum(sorted(values)[:r], F(0))/r)
    return min(margins)


def positive_examples():
    m, c = (F(1), F(0), F(1, 20)), F(4, 5)
    t2 = score_key((1, 0, -F(1, 4)), m, 0)[0]
    assert t2 == F(6241, 6800)
    a, b, neg = (1, 0), (1, F(3, 20)), (-1, 0)
    center, rad2 = winner_ball(b, m, t2)
    assert center == F(85, 1556) and rad2 == F(68020659, 968454400)
    assert center+sqrt_up(rad2) < F(1, 3)
    assert winner_ball(neg, m, t2) is None
    assert F(653, 200) == 9*(F(3, 20)**2+(F(1, 4)+F(1, 3))**2) < F(6409, 1600)
    fixtures = [(a, b, neg, neg),
                (a, a, b, (1, -F(3, 20)), (-3, 0), (-3, 0))]
    for heads in fixtures:
        n = len(heads)
        k = 1 if n == 4 else 2
        s = top(heads, m[:-1], k)
        assert s == tuple(range(k))
        probes = {i: -F(1, 4) for i in s}
        for centered in (True, False):
            lower = gate(heads, m, s, probes, c, centered)
            assert lower is not None and lower > 0
            levels = tuple(F(i, 8) for i in range(-8, 9)) + (-1000, 1000)
            seen, count = set(), 0
            for unknown in product(levels, repeat=k):
                for tail in product((-1000, 0, 1000), repeat=2):
                    bodies = tuple(probes.values()) + unknown + tail
                    rows = [(*h, z) for h, z in zip(heads, bodies, strict=True)]
                    seen.add(verify_outcome(rows, m, s, c, centered))
                    count += 1
            assert seen == set(range(k+1))
            print("gate", "centered" if centered else "raw", f"n={n} k={k}",
                  f"completions={count} swap counts={sorted(seen)}")
    p, q, d = (F(2),), (F(1),), F(1, 10)
    assert margin(p, q, d, F(9, 10), F(3, 4)) == F(53, 625)
    assert margin(p, q, d, F(9, 10)) < 0
    print("scale z=3/4 passes with margin 53/625 while z=1 fails")


def mixed_scale_examples():
    # The two possible entrants have distinct best scales. Even the average
    # of the two common-scale margins is negative for every common scale.
    heads = ((1,), (1,), (F(1, 2),), (2,), (-F(9, 2),))
    m, c, scales = (1, 0), F(9, 10), (F(3, 4), F(1), F(4, 3))
    s = top(heads, m[:-1], 2)
    assert s == (0, 1)
    probes = {i: -F(1, 100) for i in s}
    assert F(10)**2 < 4*c*c*4*F(17, 2)
    for z in scales:
        assert gate(heads, m, s, probes, c, scales=(z,)) < 0
    assert gate(heads, m, s, probes, c, scales=scales) > 0
    first = margin((2,), (1,), F(3, 100), c, scales[0])
    second = margin((2,), (4,), F(6, 100), c, scales[2])
    mixed = margin((2,), (F(5, 2),), F(9, 200), c, F(25, 24))
    assert mixed >= (first+second)/2 > 0
    for body in (-1000, 0, 1000):
        bodies = (*probes.values(), 0, 0, body)
        rows = [(*h, z) for h, z in zip(heads, bodies, strict=True)]
        assert verify_outcome(rows, m, s, c) == 2
    print("different scales pass for two entrants where every common scale fails")


def boundary_examples():
    for heads in (((0, 1), (0, 2)), ((-1, 0), (-2, 0))):
        m = (1, 0, 0)
        s = top(heads, m[:-1], 1)
        assert norm2(contrast(heads, s, True)) > 0
        assert gate(heads, m, s, {0: F(0), 1: F(0)}, F(4, 5)) is None
    print("full-pool pilot abstains at zero and negative cutoffs")
    n = 0
    for v, a, h2, raw_t, b in product(
            (F(-2), F(-1), F(-1, 2), F(0), F(1, 2), F(1), F(2)),
            range(-2, 3), range(1, 3), (F(1, 2), F(1), F(3, 2)),
            range(-12, 13)):
        m, h = (1, 0, v), (a, h2)
        ball = winner_ball(h, m, raw_t**2)
        truth = score_key((*h, b), m, 0)[0] >= raw_t**2
        if ball is None:
            assert not truth
        elif ball is not UNBOUNDED:
            center, r2 = ball
            assert truth == ((b-center)**2 <= r2)
        n += 1
    for v in (1, 2):
        m = (1, 0, v)
        assert winner_ball((1, 1), m, F(1)) is UNBOUNDED
        assert (v != 1 or winner_ball((0, 1), m, F(1)) is None)
        rows = [(1, 0, 0), (1, 1, 10**4), (-1, 0, 0), (-1, 0, 0)]
        assert top([g[:2] for g in rows], m[:2], 1) == (0,)
        assert top(rows, m, 1) == (1,)
        x, y = contrast(rows, (0,), True), contrast(rows, (1,), True)
        assert above(x, times(-1, y), F(99, 100))
    print("winner support cases", n, "and two unbounded examples")


def one_row_family():
    count = 0
    for n in range(2, 11):
        big = 2*n*n
        m = (1, 0, 1)
        heads = [(F(n-1-2*i, 2*n), 1) for i in range(n)]
        base = [(*h, 0) for h in heads]
        for k in range(1, n):
            s = top(heads, m[:2], k)
            assert s == top(base, m, k) == tuple(range(k))
            for centered in (False, True):
                assert verify_outcome(base, m, s, F(1), centered) == 0
            for j in range(n):
                rows = base.copy()
                rows[j] = (*heads[j], -big if j in s else big)
                f = top(rows, m, k)
                assert (j in f) != (j in s) and len(set(f)-set(s)) == 1
                x, y = contrast(rows, s, True), contrast(rows, f, True)
                assert dot(x, y) < 0
                x, y = contrast(rows, s, False), contrast(rows, f, False)
                assert not above(x, y, F(4, 5))
                count += 1
    n, budget = 8, 4
    subsets = list(combinations(range(n), budget))
    assert len(subsets) == comb(n, budget)
    for j in range(n):
        assert F(sum(j not in b for b in subsets), 10*len(subsets)) == F(1, 20)
    assert F(n-budget, 10) == F(n, 20)
    print("one-row alternatives", count, "and exact thinning on", len(subsets), "pilots")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("replay requires assertions enabled")
    positive_examples()
    mixed_scale_examples()
    boundary_examples()
    one_row_family()
