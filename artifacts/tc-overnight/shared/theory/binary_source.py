"""Rational fixtures for binary-source.md. Python standard library only."""
from fractions import Fraction as F
from itertools import product


def evaluate(law, rule):
    """Two posterior means and variance gains, using both cells of the bit."""
    cells = []
    for flip in (False, True):
        weights = [w * (1 - b if flip else b) for (w, _), b in zip(law, rule)]
        p = sum(weights)
        means = tuple(sum(v * x[i] for v, (_, x) in zip(weights, law)) / p
                      if p else F(0) for i in (0, 1))
        cells.append((p, means))
    (p, a), (s, b) = cells
    assert p + s == 1
    assert all(p * x + s * y == 0 for x, y in zip(a, b))
    return p, a, b, tuple(p * x*x + s * y*y for x, y in zip(a, b))


def signs(c):
    return tuple(((1 + c*x*y) / 4, (x, y)) for x, y in product((1, -1), repeat=2))


def sign_grid():
    total = 0
    for c in map(F, ("0", "1/5", "1/3", "1/2", "3/4", "7/8", "1")):
        law = signs(c)
        t, u = (1+c)/2, (1-c)/2
        h = t/(2-t)

        def weak(q):
            return (t - u*q)**2/q

        det = {evaluate(law, rule)[3] for rule in product((0, 1), repeat=4)}
        assert det == {(0, 0), (h, h), (u/(2-u),)*2, (1, c*c), (c*c, 1)}
        assert 1 + c*c - 2*h == (1-c)**3/(3-c)
        for rule in product([F(j, 4) for j in range(5)], repeat=4):
            p, a, b, gains = evaluate(law, rule)
            q, r = sorted(gains, reverse=True)
            assert 0 <= r <= q <= 1 and q+r <= 1 + c*c
            if q >= h:
                assert r <= weak(q)
            if c < 1 and q+r == 1 + c*c:
                assert q == 1 and r == c*c
            total += 1

        for j in range(17):
            split = F(j, 16)
            p, a, b, (q, r) = evaluate(law, (1, split, 0, 0))
            assert p == (t+u*split)/2 and q == p/(1-p)
            assert h <= q <= 1 and c*c <= r <= h and r == weak(q)
            # After multiplying by sqrt(q), the two inverse radicals give
            # t-uq and t+uq, so their sum is 2t.
            assert 0 <= t-u*q and q*(r+4*t*u) == (t+u*q)**2
            assert evaluate(law, (1, 0, split, 0))[3] == (r, q)
    print(total, "private rules, 7 deterministic gain sets, 119 split checks in both orders")


def worked_example():
    law, z = signs(F(1, 3)), F(3, 5)
    det = max(g for g, k in (evaluate(law, rule)[3]
                             for rule in product((0, 1), repeat=4)) if k >= z)
    p, a, b, (private, g2) = evaluate(law, (1, 0, F(1, 4), 0))
    assert p == F(3, 8) and a == (F(7, 9), 1) and b == (-F(7, 15), -F(3, 5))
    g, h = evaluate(law, (1, 1, 0, 0))[3], evaluate(law, (1, 0, 1, 0))[3]
    public, scheduled = (F(9, 20)*x + F(11, 20)*y for x, y in zip(g, h))
    assert g2 == scheduled == z
    assert (det, private, public) == (F(1, 9), F(49, 135), F(23, 45))
    assert tuple(1-g for g in (det, private, public)) == (F(8, 9), F(86, 135), F(22, 45))
    print("c=1/3 B=2/5 first gains, deterministic/private/public", det, private, public)

    # Integrating the alternating geometric bounds on 4/(1+x^2) from 0 to 1
    # gives lower and upper bounds for pi. The Gaussian gain at c=1/3
    # is (sqrt(z)+sqrt(8*(2/pi-z)))^2 / 9.
    lo = 4 * sum(F((-1)**j, 2*j+1) for j in range(20))
    assert 3 < lo < lo + F(4, 41) < F(16, 5)
    assert F(3, 4)**2 < z < F(4, 5)**2
    assert F(1, 4)**2 < 8*(F(5, 8)-z) < 8*(F(2, 3)-z) < F(4, 5)**2
    assert det == F(1, 3)**2 and F(8, 15)**2 < private
    print("Gaussian first gain strictly between 1/9 and 64/225 < 49/135")


def exponential_family():
    counts = []
    for m in range(1, 9):
        weights = [F(1, 2**(j+4)) for j in range(1, m+1)]
        delta = sum(weights)
        mu = sum(w*(1+w) for w in weights)
        a, b = (1-mu)/(1-delta), (1+mu)/(1-delta)
        heavy = (1-delta)/2
        law = [(heavy, (a, b)), (heavy, (-b, -a))]
        law.extend((w, (1+w, -1-w)) for w in weights)
        pairs = []
        for small in product((0, 1), repeat=m):
            # Complement symmetry fixes the bit to zero on the second anchor.
            assert max(evaluate(law, (0, 0)+small)[3]) < F(4, 15)
            p, _, _, (x, y) = evaluate(law, (1, 0)+small)
            assert min(x, y) > F(49, 64)
            pairs.append((p, x, y))
        pairs.sort()
        for (p, x, y), (q, r, s) in zip(pairs, pairs[1:]):
            assert p < q and x < r and y > s
        assert len(pairs) == 2**m
        counts.append(len(pairs))
    print("deterministic Pareto counts for n=3..10", *counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    sign_grid()
    worked_example()
    exponential_family()
