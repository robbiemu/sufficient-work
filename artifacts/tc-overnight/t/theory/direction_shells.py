"""Rational controls for direction-shells.md, no model or data files."""
from fractions import Fraction as Q
from itertools import combinations, product


def reaches(a, E, n, z, w, t):
    top = a+E*z
    if (top >= 0) != (t >= 0):
        return top >= 0
    diff = top*top-t*t*(n+z*z+w*w)
    return diff >= 0 if t >= 0 else diff <= 0


def interval(a, E, n, L, U, z, t):
    if abs(z) > U:
        return False
    r2 = U**2 if t < 0 else max(z*z, L*L)
    top = a+E*z
    if t < 0:
        return top >= 0 or top**2 <= t*t*(n+r2)
    return top >= 0 and top**2 >= t*t*(n+r2)


def slices():
    count = pairs = 0
    # Integer axial coordinates. Scan squared total radii including both endpoints.
    for a, E, n, L, t in product(range(-3, 4), range(3), (1, 6), range(4),
                                  map(Q, (-2, -1, 0, 1, 2))):
        U = 3
        found = []
        for z in range(-3, 4):
            radii = range(max(z*z, L*L), U*U+1)
            legal = [r for r in radii if reaches(a, E, n+r-z*z, z, 0, t)]
            assert bool(legal) == interval(a, E, n, L, U, z, t)
            count += 1
            if not legal:
                continue
            # Compute the exact largest perpendicular squared length, also between ticks.
            g2 = Q(U*U-z*z)
            if t > 0:
                g2 = min(g2, ((a+E*z)/t)**2-n-z*z)
            assert g2 >= 0 and max(legal)-z*z == g2.numerator//g2.denominator
            found.append((z, g2))
        for (i, x), (k, y) in combinations(found, 2):
            for j in range(i+1, k):
                m = dict(found)[j]
                t1 = Q(k-j, k-i)
                left = m-t1**2*x-(1-t1)**2*y
                assert left >= 0 and left**2 >= 4*t1*t1*(1-t1)**2*x*y
                pairs += 1
    assert not reaches(-2, 0, 1, 0, 0, -1)
    assert reaches(-2, 0, 1, 0, 2, -1)
    # A singleton of fixed perpendicular length one cannot attain zero.
    for r in range(1, 8):
        assert max(0, 2-r) == int(r == 1)
    print("signed score slices", count, "concavity triples", pairs)


def priority():
    cases = 0
    for scores in product((-1, 0, 1), repeat=5):
        order = sorted(range(5), key=lambda i: (-scores[i], i))
        for k in range(1, 5):
            exact = frozenset(order[:k])
            # The score and ID thresholds also handle entire tie runs.
            seen = set()
            for t, j in product(set(scores), range(6)):
                inside = frozenset(i for i in range(5)
                                   if scores[i] >= t+int(i >= j))
                if len(inside) == k:
                    assert all(scores[i] <= t-int(i < j) for i in range(5) if i not in inside)
                    seen.add(inside)
            assert seen == {exact}
            cases += 1
    print("priority checks", cases)


def gram():
    # Start with perpendicular Gram I4. Class order 00, 10, 01, 11.
    # Move K[0,3] and K[1,2] by the same s. From s=0 either endpoint
    # has rank two. A and B move equally. Pick the sign that lowers C-rho A.
    s = [Q(-1, 2), Q(1, 2), Q(-1, 2), Q(1, 2)]
    f = [s[i] for i in (0, 2, 1, 3)]
    def triple(w):
        def dot(a, b):
            return sum(a[i]*(b[i]+w*b[3-i]) for i in range(4))
        return dot(s, s), dot(f, f), dot(s, f)
    for rho in [Q(i, 10) for i in range(1, 10)]:
        a, b, c = triple(0)
        assert a == b and c < rho*a
        margin = c-rho*a
        choices = []
        for w in (-1, 1):
            aa, bb, cc = triple(w)
            assert aa == bb
            def planar(v):
                return (v[0]+w*v[3], v[1]+w*v[2])
            x, y = planar(s), planar(f)
            assert aa == sum(u*u for u in x)
            assert cc == sum(i*j for i, j in zip(x, y, strict=True))
            choices.append(cc-rho*aa)
        assert min(choices) <= margin
    print("rank four to two", 9, "loss targets")


def gamma2(R):
    h = min(R, Q(6, 5))/2
    u, w = Q(8, 5)+h, Q(14, 5)-h
    return (135-u*w)**2/((153+u*u)*(153+w*w))


def family():
    q = Q
    assert q(289, 396) > q(1, 9)
    assert (q(17, 6)+q(17, 15))**2 == q(289, 396)*(10+q(17, 5)**2)
    assert 153+q("3.85")**2 < 13**2
    assert 153+q("2.2")**2 < q("12.57")**2
    assert 153+q("3.4")**2 < q("12.83")**2
    assert 288-q("3.85")*q("3.4") > q(".826")*13*q("25.4")
    assert 18*153 > q(22, 5)**2*q(3, 5)**2
    lo, hi = q(1627, 1973), q(".826")
    assert gamma2(q(2)) == gamma2(q(6, 5)) == lo*lo
    assert lo*lo < q(".825")**2 < gamma2(q(0)) < hi*hi
    assert (1-lo)*(153+q(22, 5)**2/4) == (36+q(22, 5)**2)/2
    assert (1-lo)*(18+q(22, 5)**2/4) < (36+q(22, 5)**2)/2
    vals = [gamma2(q(i, 100)) for i in range(201)]
    assert all((x > y if i < 120 else x == y)
               for i, (x, y) in enumerate(zip(vals, vals[1:])))
    for i in range(201):
        s = min(Q(i, 100), q(6, 5))
        last = None
        for j in (1, 10, 100, 1000, 10000):
            lam = q(17, 5)-q(1, j)
            assert (q(17, 6)+lam/3)**2 > q(289, 396)*(10+lam*lam)
            x, y = (-3-lam-2*s)/4, (3*lam+1-2*s)/4
            cos2 = (135+x*y)**2/((153+x*x)*(153+y*y))
            assert cos2 > vals[i] and (last is None or cos2 < last)
            last = cos2
    print("squared endpoints", vals[0], vals[-1], "limits", len(vals)*5)
    print("first hundredth failing at 0.825", next(i for i, g in enumerate(vals) if g < q(".825")**2))


if __name__ == "__main__":
    assert __debug__
    slices()
    priority()
    gram()
    family()
