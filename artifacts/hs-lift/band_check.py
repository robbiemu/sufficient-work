"""Exact small examples for quotient.md and reverse.md. Run with Python 3.15.

Use four copies in the mean-energy example and order-four private tables
in the precision comparison. The asymptotic parameter choices, the walk
and its cost are outside these finite checks.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import isqrt, sumprod


def walsh(n):
    return tuple(tuple((-1)**(i & j).bit_count() for j in range(n)) for i in range(n))


def signed(x, z):
    return tuple(a*b for a, b in zip(x, z, strict=True))


def apply(A, x):
    return tuple(sumprod(row, x) for row in A)


def norm2(x):
    return sum(v*v for v in x)


def band(y, t):
    return {p for p, v in enumerate(y) if t <= abs(v) <= 2*t}


def lift(*blocks):
    # (W_r tensor I) diag(blocks), in outer-frequency order.
    M = tuple(tuple(c*v for c, A in zip(w, blocks) for v in A[p])
              for w in walsh(len(blocks)) for p in range(len(blocks[0])))
    assert all(norm2(row) == len(M) for row in M)
    assert all(sumprod(u, v) == 0 for u, v in combinations(M, 2))
    return M


W = walsh(4)
P = tuple(signed(row, (1, -1, 1, 1)) for row in W)
Q = tuple(signed(row, (-1, -1, 1, 1)) if p in (0, 2) else row
          for p, row in enumerate(P))


def markers(A, a, s, tau):
    values = signed(tuple(row[0] for row in A), apply(A, a))
    for rho in (-1, 1):
        x = [s*v for v in a]
        x[0] += (1 if s == 1 else 3)*tau
        x[1] += s*rho*tau
        y = apply(A, x)
        selected = band(y, 2*tau if s == 1 else tau)
        assert selected == {p for p, row in enumerate(A)
                            if row[0]*row[1] == rho and values[p] >= 0}
        assert all(abs(y[p]) == 2*tau+s*values[p] for p in selected)
        yield x, selected


def edges():
    tau = 64
    for a in product((-1, 0, 1), repeat=4):
        for s, c in ((1, 2), (-1, 6)):
            for x, selected in markers(Q, a, s, tau):
                for z in product((-1, 1), repeat=4):
                    y = apply(Q, signed(x, z))
                    leading = s*c*tau**2*z[0]*z[1]
                    for p in selected:
                        error = y[p]**2 - norm2(x) - leading
                        assert abs(error) < abs(leading)//2
                        if not any(a):
                            assert error == 0
    print("Both edges and orientations passed for 81 markers and 16 masks")


def mean_energy():
    d = r = 4
    M = lift(Q, Q, Q, Q)
    t = d**5
    K = 16*t*d**10
    z = (-1, 1, 1, -1) + W[1] + W[2] + W[3]
    for extra in (False, True):
        f = tuple(Fraction(v, 5) for v in (3, 0 if extra else 2, 2, 1))
        x = [16*t*round(d**10*v) + 3*t*(j == 0) for j, v in enumerate(f)]*r
        if not extra:
            # t e_0 + a, with a = (0, 1, 1, 0).
            x[0] += t
            x[1] += 1
            x[2] += 1
        selected = band(apply(M, x), t)
        inner = () if extra else (1, 2, 3)
        assert selected == {h*d+p for h, p in product(range(1, r), inner)}
        y = apply(M, signed(x, z))
        assert max(map(abs, y))**2 <= 9*norm2(x)
        ideal = apply(M, signed(f*r, z))
        assert all(abs(Fraction(v, K)-u)*d**7 <= r for v, u in zip(y, ideal))
        if extra:
            continue
        copies = [apply(Q, signed(f, z[i:i+d])) for i in range(0, r*d, d)]
        for p in range(d):
            assert norm2(ideal[p::d]) == r*norm2(row[p] for row in copies)
        dc = norm2(ideal[p] for p in inner)
        subtotal = norm2(ideal[i] for i in selected)
        assert (dc, subtotal) == (Fraction(96, 25), Fraction(640, 25))
        assert dc+subtotal <= len(inner)*r*r*norm2(f)
        # Only the aggregate is constrained. Two of the three rows exceed their shares.
        energies = [norm2(y[d+p::d]) for p in inner]
        assert sum(v > (r-1)*norm2(x) for v in energies) == 2
        assert sum(energies) <= len(selected)*norm2(x)
        print("Ideal energy, excluded DC and selected subtotal", dc, subtotal)


def precision(B, binary):
    t = len(P)
    M = lift(P, B, W, W)
    d = len(M)
    v = tuple(2**j if binary else 1 for j in range(t))
    K = 2**(t+1) if binary else 2*t
    y = v + tuple(-u for u in v) + ((K,) + (0,)*(t-1))*2
    count = sum(abs(u) >= 2*K+1 for u in apply(M, y))
    assert count == sum(a != b for a, b in zip(apply(P, v), apply(B, v)))

    # Compare count with 1/2. The divisor is c_s / gamma in each term.
    terms = [(tuple(s*u-(2*K+1)*(j == 0) for j, u in enumerate(y)), 1, 2)
             for s in (-1, 1)]
    terms.append(((0,)*d, -1, 6*8*t))
    scale = d**10*(K if binary else 1)
    coeff = Counter()
    baseline = 0
    for a, s, divisor in terms:
        tau = (1+isqrt(4*scale**2//divisor))//2
        for x, selected in markers(M, a, s, tau):
            baseline += len(selected)*norm2(x)
            for p in selected:
                row = signed(M[p], x)
                for j, k in combinations(range(d), 2):
                    coeff[j, k] += 2*row[j]*row[k]
    # The diagonal cancels the baseline. Bound every other cross term
    # in absolute value to certify the forced bit even at 1/1000 slack.
    gap = (1 if count else -1)*coeff.pop((0, 1)) - sum(map(abs, coeff.values()))
    assert 1000*gap > baseline
    return count


def common_products():
    assert sum(a != b for u, v in zip(P, Q) for a, b in zip(u, v)) == 4
    x = (1, 1, 1, 0)*2
    z = (1, 1, -1, 1)*2
    for A, B in product((P, Q), repeat=2):
        M = lift(A, B)
        u, y = apply(M, x), apply(M, signed(x, z))
        assert u == (2, 6, -2, 2, 0, 0, 0, 0)
        assert y == (-2, 2, 2, 6, 0, 0, 0, 0)
        assert band(u, 6) == {1}
        assert y[1]**2 == 4 < norm2(x) == 6 < u[1]**2 == 36
    print("Four assignments agree, subtotal 4, baseline 6, all-positive 36")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    edges()
    mean_energy()
    counts = [(precision(B, True), precision(B, False)) for B in (P, Q, W)]
    assert counts == [(0, 0), (2, 0), (4, 4)]
    print("Binary and row-sum counts against P, Q, W", counts)
    common_products()
