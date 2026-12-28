"""Finite witnesses matching signed and mixed spectral moments, with exact prices."""

from fractions import Fraction as F
from math import comb

from calibration import curve, q, ell
from separation import value


def degree(s):
    # Track z power and parity of both signs for X,Y1,Y2,F,G.
    factors = [(1, 1, 0), (0, 0, 1), (1, 0, 0), (1, 1, 1), (2, 1, 0)]
    mon = {(0, 0, 0)}
    for _ in range(s):
        mon |= {(i+a, j ^ b, k ^ c) for i,j,k in mon for a,b,c in factors}
    seen = {i for i,j,k in mon if (j,k) == (0,1)}
    assert seen == set(range(2*s - int(s % 2)))
    return max(seen)


def paired(s):
    # Parameterize z and sqrt(1+z²) by Laurent polynomials. An alternating
    # binomial row integrates t^j to zero after restoring nonnegative powers.
    order = 4*s + 1
    t = [F(9, 4) + F(3*j, 20*order) for j in range(order+1)]
    z = [(a-1/a)/2 for a in t]
    r = [(a+1/a)/2 for a in t]
    assert ell <= min(z) and max(z) <= 1
    assert all(b*b == 1+a*a for a, b in zip(z, r))
    weights = [(-1)**j * comb(order, j) * a**(2*s) for j, a in enumerate(t)]
    total = sum(weights[::2])
    assert total == -sum(weights[1::2]) > 0
    weights = [a / total for a in weights]
    for j in range(-2*s, 2*s+1):
        assert sum(w * a**j for a, w in zip(t, weights)) == 0
    for j in range(2*s+1):
        assert sum(w * a**j for a, w in zip(z, weights)) == 0
        if j < 2*s:
            assert sum(w * a**j * b for a, b, w in zip(z, r, weights)) == 0
    return z, weights


def make_rows(z, weights, joint):
    left, right = [], []
    for magnitude, w in zip(z, weights):
        x = (magnitude-ell)/(1-ell)
        if joint:
            mass = abs(w)/2
            lp, rp = (2*q, F()) if w > 0 else (F(), 2*q)
        else:
            mass = (1-q)*w if w > 0 else -q*w
            lp, rp = q, F(w < 0)
        left.append((x, lp, mass))
        right.append((x, rp, mass))
        assert mass*(lp-rp) == w*(q if joint else q*(1-q))
    for rows in [left, right]:
        assert sum(w for _, _, w in rows) == 1
        assert sum(w*p for _, p, w in rows) == q
    return left, right


def round_trip(s):
    n = degree(s)
    z, weights = paired(s)
    la, lb = make_rows(z, weights, True)
    a, b = curve(la, True, None), curve(lb, True, None)
    assert a[0] == b[0] and a[-1] == b[-1]
    difference, budget = max((abs(value(a, x) - value(b, x)), x)
                             for x, _ in a+b)
    support = max(abs(4*q*sum(w*min(u, u*u/v) for u, w in zip(z, weights)))
                  for v in z)
    assert difference == support > 0
    assert curve(la, False, None) == curve(lb, False, None)
    lc, ld = make_rows(z, weights, False)
    c, d = curve(lc, False, None), curve(ld, False, None)
    separate = c[-1][1] - d[-1][1]
    assert c[0] == d[0] and d[-1][1] == 0 and 4*q*min(z) <= separate < 4*q
    # This is a witness, not the maximizing pair of (4).
    print(f"s={s} ordinary degree={n} spectral atoms={len(z)} "
          f"joint gap={float(difference):.10g} at b={float(budget):.10g} "
          f"other pair separate gap={float(separate):.10g}")


def kernel(s):
    n = 4*s
    coefficients = {2*(2*n+j): 1-F(abs(j), n) for j in range(1-n, n)}
    assert sum(coefficients.values()) == n
    assert min(coefficients) > 8*s and max(coefficients) < 6*n
    # pi times the absolute test integral.
    bound = sum(2*w/(k*k-1) for k, w in coefficients.items())
    assert bound >= F(1, 18*n)
    delta = F(1, 64)
    assert 8*(4*delta**2)**(s+1) < 1/(144*F(22,7)*s)


if __name__ == "__main__":
    for degree_limit in [2, 3, 4, 5, 8, 12, 16]:
        round_trip(degree_limit)
        kernel(degree_limit)
