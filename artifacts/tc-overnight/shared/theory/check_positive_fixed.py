"""Exact finite cases for positive-fixed.md. Python 3.11, standard library."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import gcd, isqrt


@cache
def errors(limit):
    width = isqrt(limit)
    return tuple(v for v in product(range(-width, width + 1), repeat=4)
                 if norm2(v) <= limit)


def norm2(v):
    return sum(z * z for z in v)


@cache
def powers(det):
    """All residues of 4**d for d >= 4, including any transient values."""
    out = set()
    r = pow(4, 4, det)
    while r not in out:
        out.add(r)
        r = 4 * r % det
    return out


def finite_cases():
    """Filter the bounded determinants. Every test is necessary, never sufficient."""
    cases = Counter()
    exceptional = set()
    pairs = 0
    for a, A, f, F in errors(7):
        low = norm2((a, A, f, F))
        b, B = f - 2 * a, F - 2 * A
        s, t = A - a, B - b
        m = abs(t)
        if m < 4:
            continue
        C = a * t - b * s
        for c, h, g, G in errors(7 - low):
            pairs += 1
            E = low + norm2((c, h, g, G))
            e, j = g - 2 * c, G - 2 * h
            J = gcd(t * (t * c - s * e) - (4 * t - 3 * s) * C,
                    t * (t * h - s * j) - (7 * t - 6 * s) * C)
            assert J <= 67 and (J or m <= 6)
            if J == 0 and m == 6:
                # Simultaneous sign reversal of all errors makes t positive.
                sign = t // m
                exceptional.add(tuple(sign * i for i in (a, A, f, F, c, h, g, G)))
            for D in range(1, (J or 212) + 1):
                if J % D:
                    continue
                # D divides the three minors involving (s,t).
                residues = [r for r in powers(D) if
                            (t * r + C) % D == 0 and
                            ((4 * t - 3 * s) * r + t * c - s * e) % D == 0 and
                            ((7 * t - 6 * s) * r + t * h - s * j) % D == 0]
                if not residues:
                    continue
                for y, Y in product(range(1, m), repeat=2):
                    if y + Y < 6 or b % gcd(y, Y) or B % gcd(y, Y):
                        continue
                    # x=(x,X), y=(y,Y), det(x,y)=D>0. First entry of H_2.
                    for X in range(-((D - 7 * Y) // 6), (D + 7 * Y) // 6 + 1):
                        if (D + X * y) % Y:
                            continue
                        x = (D + X * y) // Y
                        cols = ((Y, -X), (-y, x))
                        rows = ((1, 0, a, b), (1, 0, A, B),
                                (4, 3, c, e), (7, 6, h, j))
                        terms = [(u * i + v * k, w * i + z * k)
                                 for u, v, w, z in rows for i, k in cols]
                        # Each actual integer entry is (L*T+R)/D.
                        if any(abs(L) > D or (abs(L) == D and L * R > 0)
                               for L, R in terms):
                            continue
                        if not any(all((L * r + R) % D == 0 for L, R in terms)
                                   for r in residues):
                            continue
                        if m == 6:
                            assert a == t // 6 and (A, f, F) == (-a, -a, a)
                            assert (x, X, y, Y, D) == (9, -1, 5, 3, 32)
                        else:
                            assert m == 7 and E == 7 and j == 0 and D == 67
                            assert (y, Y) in ((5, 1), (5, 6), (6, 1))
                        cases[E, m, y, Y, D] += 1
    expected = set()
    for c, h in product(range(-1, 2), repeat=2):
        if c * c + h * h <= 1:
            expected.add((1, -1, -1, 1, c, h, -c, -h))
        for a in (1, 2):
            expected.add((a, a - 3, 0, 0, c, h, 0, 0))
    assert exceptional == expected
    assert pairs == 2684 and sum(cases.values()) == 16
    print(f"E<=7, |t|>=4: {pairs} error pairs, {len(expected)} large-determinant patterns up to sign")
    print("bounded determinants: (E, |t|, y1, y2, determinant) and count")
    for key in sorted(cases):
        print(key, cases[key])


def tiny_cases():
    survivors = []
    for a, A, f, F in errors(9):
        b, B = f - 2 * a, F - 2 * A
        s, t = A - a, B - b
        C = a * t - b * s
        if abs(t) < 8:
            continue
        for r, R in ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)):
            if t * (t * r - b * (R - r)) == 2 * (t - b) * C:
                survivors.append((a, A, f, F, r, R))
    assert survivors == [(-2, 2, 0, 0, 0, 0), (2, -2, 0, 0, 0, 0)]
    print("symmetric cap, E<=9, second numerator <=1: low candidates", survivors)


def mv(M, v):
    return tuple(a * v[0] + b * v[1] for a, b in M)


def residual(M, v, target, T):
    return tuple(i - T * j for i, j in zip(mv(M, v), target))


def witness(T, limit, mode, x, y, w, a, f, c, g, expected):
    """Recover both matrices from the first errors and evaluate all four draws."""
    D = x[0] * y[1] - x[1] * y[0]
    cols = ((y[1], -x[1]), (-y[0], x[0]))

    def row(u, v, p, q):
        nums = [(T * u + p) * i + (T * v + q - 2 * p) * j for i, j in cols]
        assert all(n % D == 0 for n in nums)
        return tuple(n // D for n in nums)

    M = (row(1, 0, a[0], f[0]), row(1, 0, a[1], f[1]))
    H = (row(4, 3, c[0], g[0]), row(7, 6, c[1], g[1]))
    z = tuple(2 * i + j for i, j in zip(x, y))
    entries = M + H + (x, z, w, y)
    assert len(entries) == 8
    for i in range(2):
        values = [r[i] for r in entries]
        if mode == "signed":
            assert any(all(-limit <= sign * q < limit for q in values) for sign in (-1, 1))
        else:
            assert max(map(abs, values)) <= limit - int(mode == "symmetric")
    actual = (residual(M, x, (1, 1), T), residual(M, z, (2, 2), T),
              residual(H, x, (4, 7), T), residual(H, z, (11, 20), T))
    assert actual == (a, f, c, g)
    E = sum(map(norm2, actual))
    Q = norm2(residual(M, w, (2, 4), T)) + norm2(residual(H, y, (3, 6), T))
    assert (E, Q) == expected


def fixtures(d):
    T = 4 ** d
    zero = (0, 0)
    s = (T + 32) % 5
    j = (17 * (T + 1) + 30) // 61
    Q4 = 2 * ((2 * T - 96 + 3 * s) // 5) ** 2
    Q7 = 8 + (5 * j - T - 1) ** 2 + (6 * j - 2 * T - 2) ** 2
    assert s in (1, 3)
    assert 9 < Q7 < Q4 and 25 * Q4 < 8 * T * T
    assert 61 * Q7 > 16 * T * T
    witness(T, T, "signed", (14, -2), (4, 4), (48 - T, -T),
            (-2, 2), zero, zero, zero, (8, 0))
    witness(T, 2 * T, "signed", (7, -1), (2, 2), (32 - 2 * T, -2 * T),
            (-1, 0), zero, zero, zero, (1, 0))
    witness(T, T, "symmetric", (7, 3), (4, 4), (24 - T, 12 - T),
            (-1, 1), (2, -2), zero, zero, (10, 0))
    witness(T, T, "symmetric", (14, -2), (4, 4), (49 - T, 1 - T),
            (-2, 2), zero, zero, zero, (8, 2))
    witness(T, T, "symmetric", (4 - T // 4, T // 4 - 1), (-8, 2), (T - 1, j),
            (-1, 2), zero, (-1, -1), zero, (7, Q7))
    witness(T, T, "signed", (4 - T // 2, T // 2 - 1), (-8, 2), (T - 1, T),
            (-2, 1), zero, (1, 1), zero, (7, 9))
    witness(T, T, "symmetric", (9, -1), (5, 3), (s - T, (3 * (s - T) - 96) // 5),
            (-1, 1), (1, -1), zero, zero, (4, Q4))
    witness(T, 2 * T, "symmetric", (7, -1), (2, 2), (33 - 2 * T, 1 - 2 * T),
            (-1, 0), zero, zero, zero, (1, 1))
    witness(T, 7 * T // 4, "inclusive", (7, -1), (2, 2), (24 - T, -T),
            (-1, 1), zero, zero, zero, (2, 0))
    witness(T, T + 5, "inclusive", (4, 3), (3, 3), (15 - T, 12 - T),
            (-1, 1), (1, -1), zero, zero, (4, 0))
    if d in (5, 8):
        print(f"d={d}, T={T}: symmetric Q7={Q7}, Q4={Q4}, j={j}, s={s}")


def mixed_switch():
    A = ((1, 11), (1, 20))
    B = ((4, 2), (7, 2))
    u = (F(1410, 1813), F(270, 1813))
    v = (F(2510, 5439), F(1445, 5439))
    C = F(1565, 7252)
    draws = ((A, u, 2), (B, v, 2), (B, u, 3), (A, v, 3))
    assert sum(norm2(residual(P, w, (z, 2*z), 1)) for P, w, z in draws) == 4*C
    saving = norm2(residual(A, u, (2, 4), 1)) - norm2(residual(B, v, (2, 4), 1))
    assert saving == F(109400, 3286969)
    energy = sum(norm2(mv(P, w)) for P, w, _ in draws) / 4
    for d in range(18, 41):
        R = 2 ** d
        k = R % 5439
        T = R ** 2
        assert 20 * (R + k) < 32 * R
        losses = []
        for P, w, z in draws:
            W = tuple((R - k) * a for a in w)
            assert all(a.denominator == 1 and abs(a) < 32 * R for a in W)
            M = tuple(tuple((R + k) * a for a in row) for row in P)
            losses.append(norm2(residual(M, W, (z, 2*z), T)) / T**2)
        excess = sum(losses) / 4 - C
        assert excess == energy * F(k**4, T**2)
        p = 4 * excess / (losses[0] - losses[1])
        assert 0 < p <= 1 and sum(losses) / 4 - p * (losses[0] - losses[1]) / 4 == C
    print(f"mixed switch d=18..40: C={C}, limiting conditional saving={saving}")


if __name__ == "__main__":
    finite_cases()
    tiny_cases()
    for exponent in range(5, 41):
        fixtures(exponent)
    print("10 integer book fixtures per d for d=5..40 passed")
    mixed_switch()
