"""Exact challenge of the saved rational brackets. No imports from the proof."""

from fractions import Fraction as F
from itertools import pairwise, product
from math import comb, isqrt
from pathlib import Path
import re


def search(rho, sigma, d):
    # Bernstein coefficients on the full localization interval in (47).
    # The polynomial is sigma*h*z*(1-z)^2*G, of degree four in z.
    left, right = F(".72"), F(".92")
    h, q = 2*d, rho**2
    b = sigma*h
    power = [b*b, b*(2*h-3-q)-2*b*b, b*b+b*(7-4*h+q)-q*(1-h)**2,
             b*(2*h-5), b]
    scaled = [(right-left)**i * sum(comb(j, i)*power[j]*left**(j-i)
                                    for j in range(i, 5)) for i in range(5)]
    coeff = [sum(scaled[j]*F(comb(i, j), comb(4, j)) for j in range(i+1))
             for i in range(5)]
    todo = [(left, right, coeff)]
    leaves = 0
    while todo:
        a, b, c = todo.pop()
        assert b-a > F(1, 2**100)
        if min(c) > 0:
            leaves += 1
            continue
        for z, value in [(a, c[0]), (b, c[-1])]:
            if value < 0:
                return z, leaves
        low, high = [], []
        while c:
            low.append(c[0])
            high.append(c[-1])
            c = [(x+y)/2 for x, y in pairwise(c)]
        mid = (a+b)/2
        todo.extend([(a, mid, low), (mid, b, high[::-1])])
    return None, leaves


# Row-major 2 by 2 matrices.
I, swap, zero = (1, 0, 0, 1), (0, 1, 1, 0), (0,)*4


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def inv(x):
    a, b, c, d = x
    return tuple(F(u, a*d-b*c) for u in (d, -b, -c, a))


def signs():
    count = [0, 0]
    for a, b in product((0, 1), repeat=2):
        for c, e, f, g, j, k in product((-1, 0, 1), repeat=6):
            h, *rest = mul((a, b, c, e), (f, g, j, k))
            if any(rest) or h not in (0, 1):
                continue
            # This implication holds even before the restriction on signs.
            for A, T, J, K in ((a, f, e, k), (b, j, c, g)):
                assert not (h and A == T == 0 and (J or K))
            if min(-c, e, f, -g, j, k) >= 0:
                count[h] += 1
                assert c*g == e*k == 0
                assert abs(e)+abs(k)+h <= 1+int(bool(a or f))
                assert abs(c)+abs(g)+h <= 1+int(bool(b or j))
    assert count == [51, 18]
    # Opposite signs in the inactive dot product allow cancellation at 1/3.
    sample = [(1, 1, 1, -1), (1, 0, 0, 0), (0, 0, 1, 0)]
    assert all(a*c+b*d == 0 for a, b, c, d in sample)
    a, b, c, d = (F(sum(col), 3) for col in zip(*sample))
    assert a*c+b*d == F(1, 3)
    print("2916 signed patterns, canonical counts", count, "opposite-sign boundary", a*c+b*d)


def endpoint_bounds():
    # Uniform bounds for the alternative coupling using (48)-(50).
    margin = 1-F(".681")-2*F(".009")*F(".19")/F(".67712")
    assert margin > F(".31")
    assert F(".82")*F(".402") > F(".323")
    assert F(".84")*F(".595")-margin < F(".19") < 1-F(".681")


def policy(rho, sigma, d, z):
    h, l, r = 2*d, 1-z, 1-2*d
    shift = rho*r*z/(2*l*sigma)
    p = d+shift, d-shift
    a, b = (sigma*x/z-r for x in p)
    w = l*a+rho*b, l*b-rho*a
    # Rescale the solution to restore p dot y = d below the endpoint.
    scale = d/(w[0]*p[0]+w[1]*p[1])
    assert scale*(l*l+rho*rho) > 1
    y = tuple(scale*x for x in w)
    X = p + (-z*y[1], z*y[0])
    target = d, d*rho, 0, d*sigma
    Y = mul(inv(X), target)
    assert (Y[0], Y[2]) == y
    R = sum(y)-h
    alpha = [z*u-R for u in y]
    beta = [Y[3]-h+y[1], -Y[1]-h+y[0]]
    cuts = {0, r}
    for u, v in zip(alpha, beta):
        assert 0 < u < u+v < r
        cuts.update((u, u+v))
    draws = [
        (y[1]-p[1], (1, 0, -1, 1), (1, 0, 1, 0)),
        (y[0]-p[0], (0, 1, -1, 1), (1, 0, 1, 0)),
        (h-y[1], (1, 0, 0, 0), (1, 0, 0, 1)),
        (h-y[0], (0, 1, 0, 0), (0, -1, 1, 0)),
    ]
    for u, v in pairwise(sorted(cuts)):
        j, k = (int(u < t) for t in alpha)
        m, n = (int(t <= u < t+s) for t, s in zip(alpha, beta))
        draws.append((v-u, (0, 0, -k, j), (0, -n, 0, m)))
    assert all(prob > 0 for prob, _, _ in draws)
    assert sum(prob for prob, _, _ in draws) == 1
    return X, target, draws


def verify(rho, sigma, d, z):
    X, B, draws = policy(rho, sigma, d, z)
    ref = rho, sigma, sigma, -rho
    signs = [(a, 0, 0, b) for a, b in product((-1, 1), repeat=2)]
    permutations = signs + [mul(s, swap) for s in signs]
    for S, P, R in product(permutations, permutations, signs):
        outputs = []
        for left, columns in [(I, I), (ref, swap)]:
            L = mul(S, left)
            G = mul(mul(left, X), P)
            centers = mul(L, G) + mul(mul(inv(G), B), R)
            realized = []
            for prob, U, V in draws:
                u = mul(mul(S, U), P)
                v = mul(mul(inv(P), V), mul(columns, R))
                realized.append((prob, u+v))
                out = mul(mul(inv(L), mul(u, v)), R)
                outputs.append((prob/2, out))
            for i, x in enumerate(centers):
                assert abs(x) <= 1 and all(abs(w[i]-x) < 1 for _, w in realized)
                assert sum(prob*w[i] for prob, w in realized) == x
        assert all(sum(prob*w[i] for prob, w in outputs) == x for i, x in enumerate(B))
        for j in (0, 1):
            assert sum(prob*(w[i]-B[i])**2 for prob, w in outputs
                       for i in (j, j+2)) == d-d*d
    return len(draws)


if __name__ == "__main__":
    signs()
    endpoint_bounds()
    data = Path(__file__).resolve().parents[2] / "axes" / "narrow_interval.txt"
    rows = re.findall(r"rho=(\S+) attainable d=(\S+) excluded d=(\S+)", data.read_text())
    assert len(rows) == 3
    for row in rows:
        rho, low, high = map(F, row)
        q = 1-rho*rho
        sigma = F(isqrt(q.numerator), isqrt(q.denominator))
        assert sigma*sigma == q and 0 < high-low < F(1, 10**18)
        assert (2-2*low)**2 < F(7, 4) and high < F(".681")/2
        point, _ = search(rho, sigma, low)
        obstruction, leaves = search(rho, sigma, high)
        assert point is not None and obstruction is None
        size = verify(rho, sigma, low, point)
        print(f"rho={rho} lower z={point} patterns={size} gauges=256 upper positive pieces={leaves}")
