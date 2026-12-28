"""Exact checks of the price proof and the additional local test."""

from fractions import Fraction as F
from itertools import product
from math import isqrt


def roots(x):
    """Enclose a nonnegative rational's root, preserving exact squares."""
    a, b = x.numerator, x.denominator
    if isqrt(a)**2 == a and isqrt(b)**2 == b:
        return (F(isqrt(a), isqrt(b)),) * 2
    m = 10**9
    k = isqrt(a*b*m*m)
    lo, hi = F(k, b*m), F(k+1, b*m)
    assert 0 <= lo and lo*lo < x < hi*hi
    return lo, hi


def endpoint(c, R):
    r = F(1, R)
    sl, sh = roots(1-c*c)
    hl, hh = roots((1+c)/2)
    el, eh = roots(1-2*r-r*r)
    rholo = c/(1+sh)+(1-hh)/(1+hh)
    rhohi = c/(1+sl)+(1-hl)/(1+hl)
    return (min((1-9*r*r)/2, F(1, 2)-(1-el)/c)-rhohi,
            min((1-9*r*r)/2, F(1, 2)-(1-eh)/c)-rholo)


def local(c, R):
    r = F(1, R)
    if c <= r:
        return False
    threshold = 2*c*c*(c+r*r)/(c-r)**2-1
    return threshold <= 0 or 1-c*c >= threshold*threshold


def ranges():
    for a, b, R, R0 in [(F(1, 5), F(3, 5), 20, 10),
                        (F(1, 10), F(71, 100), 36, 17)]:
        gap = min(endpoint(c, R)[0] for c in (a, b))
        assert gap > 0 and all(local(c, R0) for c in (a, b))
        assert not local(b, R0-1)
        print("cosines", a, b, "original", R, "margin in millionths >=",
              gap*10**6//1, "local", R0, "upper end fails", R0-1)
    assert endpoint(F(1, 5), 19)[1] < 0
    assert min(endpoint(c, 35)[0] for c in (F(1, 10), F(71, 100))) > 0
    assert endpoint(F(1, 10), 34)[1] < 0
    assert F(4, 5)/(1+F(3, 5)) == F(1, 2)


def bounded_angles():
    for hi, R, R0, cut, c, s, n in [
        (F(3, 5), 7, 10, F(2, 5), F(3, 5), F(4, 5), 16),
        (F(71, 100), 13, 17, F(1, 4), F(40664, 57305), F(40377, 57305), 36),
    ]:
        r = F(1, R)
        D = 1-r*(1+1/cut)
        d = 1-(1-2*r)*(1-cut)
        bound = r*hi+r*r*(1-hi*hi)/(2*D)
        assert D > r*hi and bound < F(1, R0)
        assert 1-d*d > max(F(2, 3), 2*hi/(1+roots(1-hi*hi)[0]))
        assert hi >= c >= F(1, 5) and c*c+s*s == 1
        xi, f = turn(F(1, 10000))
        eta = c*xi+s*f
        X, Z = turn(F(1, n))
        Y = c*X+s*Z
        a, b = F(21, 20), F(21, 20*(R-1))
        W = a*X*X+b*X*Y+b*s*(1-X*X)
        assert 0 < c/(xi*eta) < 1
        assert mixed(c, s, xi, eta, c/(xi*eta), a*X, b*Y, W) < 0
        print("bounded angles", R, "effective slope <=", bound,
              "fails at", R-1, "with both cosines", c)


def turn(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def sign_of_gap(x2, y2, target):
    """Compare sqrt(x2)+sqrt(y2) with target using sign-safe squaring."""
    assert min(x2, y2) >= 0
    d = target*target-x2-y2
    if target < 0 or d < 0:
        return 1
    return (4*x2*y2 > d*d) - (4*x2*y2 < d*d)


def mixed(c, s, xi, eta, p, x, y, W):
    q, t = 1-p, xi*eta
    Q = (p*(xi*xi+eta*eta+s*(1+c))+2*min(c, p*t))/(1+c+s)
    return sign_of_gap(p*xi*xi+q*x*x, p*eta*eta+q*y*y, Q+q*W)


def stress():
    tests = 0
    for n, R in [(3, 10), (5, 8), (10, 10), (20, 15), (50, 32), (150, 85)]:
        s, c = turn(F(1, n))
        r = F(1, R)
        assert local(c, R)
        for angle in (F(1, 10000), F(1, 8), F(1, 3)):
            f, g = turn(angle)
            h = c*f+s*g
            if f+h <= 1+c:
                continue
            p0 = c/(f*h)
            for xi, eta in ((f, h), (h, f)):
                k, K = (c-r)/(c+r*r), (eta-r)/(eta+r*r)
                v = 1-c/eta
                assert 0 < k <= K < 1
                B = lambda y: (1-r/y)**2/(2*(1+r*r/y))
                assert B(eta)-B(c) == (k*(1-k)*(1+r*k/2)/(1+r*k)*v
                                          +(1-k)**2*v*v/(2*(1+r*r/eta)))
                for p in (p0/2, p0, (1+p0)/2):
                    assert mixed(c, s, xi, eta, p, 0, 0, 0) > 0
                    for m in (F(0), r/2, r, F(1, 2), F(1)):
                        tail, X = turn(m)
                        for u in (F(1, 100), F(3, 4)):
                            C, S = turn(u)
                            d = r*C
                            a = c*(1+d)/(c+d*d)
                            b = r*a
                            for Y in (X*C+tail*S, X*C-tail*S):
                                x, y = a*X, b*abs(Y)
                                W = a*X*X+b*X*Y+b*S*(1-X*X)
                                assert mixed(c, s, xi, eta, p, x, y, W) > 0
                                tests += 1
    print(tests, "strict mixed rows across both branches and both signs")
    for c, s, R, C, sign in [(F(3, 5), F(4, 5), 9, F(9999, 10000), -1),
                             (F(4, 5), F(3, 5), 1000, F(3, 5), -1),
                             (F(200, 10001), F(9999, 10001), 20, F(3, 5), 1),
                             (F(200, 10001), F(9999, 10001), 20, F(4000, 10001), -1)]:
        assert not local(c, R) and c*c+s*s == 1
        xi, g = turn(F(1, 10**6))
        eta = c*xi+s*g
        d = C/R
        a = c*(1+d)/(c+d*d)
        assert xi+eta > 1+c and 0 < c/(xi*eta) < 1
        assert mixed(c, s, xi, eta, c/(xi*eta), a, a*d, a*(1+d)) == sign
        print("local sign", sign, "c", c, "R", R, "other cosine", C)


def rotate(rows, i, j, c, s):
    assert c*c+s*s == 1
    a, b = rows[i], rows[j]
    rows[i] = [c*x+s*y for x, y in zip(a, b)]
    rows[j] = [c*y-s*x for x, y in zip(a, b)]


def grouped():
    c, s, w = F(3, 5), F(4, 5), F(2, 5)
    a, b = (1, 1, 20, 1), (1, 1, 1, 20)
    # Normalize by the scale 1/20 shared by the two tied planes.
    def frame():
        return [[F(i == j) for j in range(9)] for i in range(9)]

    def audit(rows):
        cap = charge = first = second = F(0)
        high = partial = 0
        for row in rows:
            assert sum(z*z for z in row) == 1
            U = row[:8:2]
            V = [c*x+s*y for x, y in zip(U, row[1::2])]
            p = sum(z*z for z in row[:4])
            f = sum(z*z for z in U[:2])
            g = sum(z*z for z in V[:2])
            lo, hi = roots(f*g)
            cap += min(c, lo)
            high += lo > c
            partial += 0 < p < 1
            Q = lambda t: (f+g+p*s*(1+c)+2*min(c, t))/(1+c+s)
            charge += Q(lo)
            W = F(0)
            for j, X, Y in ((2, U[2], V[2]), (3, V[3], U[3])):
                t = row[2*j]**2+row[2*j+1]**2
                W += 20*X*X+X*Y+s*(t-X*X)
            f2 = sum((z*d)**2 for z, d in zip(U, a))
            g2 = sum((z*d)**2 for z, d in zip(V, b))
            assert sign_of_gap(f2, g2, Q(hi)+W) >= 0
            first += roots(f2)[0]
            second += roots(g2)[0]
        assert cap >= 2*c and charge >= 2*(1+c+s)
        return first-sum(a), second-sum(b), high, partial

    contacts = set()
    for mask in product((0, 1), repeat=2):
        rows = frame()
        for j in range(4):
            if j == 3 or (j < 2 and not mask[j]):
                rotate(rows, 2*j, 2*j+1, c, s)
        h = sum(mask)
        expected = (w*(3-h), w*(1+h))
        assert audit(rows) == (*expected, 0, 0)
        contacts.add(tuple(z/20 for z in expected))
        if mask == (1, 0):
            rotate(rows, 1, 5, c, s)
            rotate(rows, 3, 7, c, s)
            assert audit(rows) == (*expected, 0, 4)
    assert len(contacts) == 3
    print("tie contacts in fiftieths", sorted((int(50*x), int(50*y)) for x, y in contacts))
    for sign in (1, -1):
        rows = frame()
        for i in (0, 2):
            rotate(rows, i, i+1, F(12, 13), F(5, 13))
        rotate(rows, 0, 2, c, sign*s)
        rotate(rows, 0, 4, s, c)
        rotate(rows, 0, 7, c, sign*s)
        rotate(rows, 0, 8, s, c)
        first, second, high, partial = audit(rows)
        assert first+second > 4*w and high > 0 and partial >= 3
        rotate(rows, 1, 2, F(24, 25), F(7, 25))
        first, second, _, _ = audit(rows)
        assert first+second > 4*w
    print("grouped cap, unused mass and mixed equality passed")


def loss(means):
    expected = [F(0)]*len(means)
    total = distortion = F(0)
    for bits in product((0, 1), repeat=len(means)):
        probability = F(1)
        draw = []
        for v, bit in zip(means, bits):
            probability *= abs(v) if bit else 1-abs(v)
            draw.append(bit if v >= 0 else -bit)
        total += probability
        for i, (v, z) in enumerate(zip(means, draw)):
            expected[i] += probability*z
            distortion += probability*(z-v)**2
    assert total == 1 and expected == means
    return distortion


def example():
    lines = [(F(7, 25), F(24, 25)), (F(5, 13), F(12, 13)), (F(3, 5), F(4, 5))]
    a, b = (F(1, 2), F(1), F(1, 10)), (F(1, 80), F(1, 2), F(1))
    floor = lambda scales: sum(d-d*d for d in scales)
    costs = {}
    for mask in product((0, 1), repeat=3):
        m1, m2 = [], []
        for (c, s), x, y, align1 in zip(lines, a, b, mask):
            m1.extend([x, 0] if align1 else [c*x, -s*x])
            m2.extend([c*y, s*y] if align1 else [y, 0])
        costs[mask] = loss(m2)-floor(b), loss(m1)-floor(a)
    expected = [(F(0), F(152, 325)), (F(3, 1000), F(113, 325)),
                (F(2039, 13000), F(1, 25)), (F(7239, 13000), F(0))]
    for i, price in enumerate((40, 2, F(1, 10))):
        vals = [(v+price*u, (u, v)) for u, v in costs.values()]
        best = min(z for z, _ in vals)
        assert sorted(pair for z, pair in vals if z == best) == expected[i:i+2]
    budget, value = ((x+y)/2 for x, y in zip(expected[1], expected[2]))
    assert (budget, value) == (F(1039, 13000), F(63, 325))
    assert (budget, value) not in costs.values()
    print("8 assignments, conditional means, floors, mixture", budget, value)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    ranges()
    bounded_angles()
    stress()
    grouped()
    example()
