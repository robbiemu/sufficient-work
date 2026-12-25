"""Finite cases for positive-small-caps.md. Python 3.11, standard library."""
from collections import Counter
from functools import cache
from itertools import product
from math import gcd, isqrt


@cache
def errors(limit):
    width = isqrt(limit)
    return tuple(v for v in product(range(-width, width + 1), repeat=4)
                 if sum(i * i for i in v) <= limit)


@cache
def powers(modulus):
    """All residues of 4**d modulo modulus for d >= 12."""
    out = set()
    residue = pow(4, 12, modulus)
    while residue not in out:
        out.add(residue)
        residue = 4 * residue % modulus
    return out


def finite_cases():
    counts = Counter()
    for a, A, f, F in errors(19):
        low = a * a + A * A + f * f + F * F
        b, B = f - 2 * a, F - 2 * A
        s, t = A - a, B - b
        m = abs(t)
        C = a * t - b * s
        assert m <= 13
        if m == 13:
            for c, h, g, G in errors(19 - low):
                J1 = t * (t * c - s * (g - 2 * c)) - (4 * t - 3 * s) * C
                J2 = t * (t * h - s * (G - 2 * h)) - (7 * t - 6 * s) * C
                assert J1 or J2
                counts["unbounded m=13 pairs excluded"] += 1
        if m < 9 or C:
            continue
        assert m in (9, 10, 12)
        if m == 12:
            assert 2 * b == -t
        counts["bounded low errors"] += 1
        assert 19 - low < 20
        for c, h in product(range(-1, 2), repeat=2):
            if low + 5 * (c * c + h * h) > 19:
                continue
            counts["bounded full errors"] += 1
            for D in range(1, 566):
                # D divides t*T, t*(4*T+c)-3*s*T, t*(7*T+h)-6*s*T.
                # For the last two congruences, require that t*c and t*h
                # vanish modulo the two-part of D only.
                two_part = D & -D
                if t % (D // two_part):
                    continue
                if (c * t) % two_part or (h * t) % two_part:
                    continue
                for y, Y in product(range(1, (m + 1) // 2), repeat=2):
                    if y + Y < 7 or b % gcd(y, Y) or B % gcd(y, Y):
                        continue
                    # x=(x,X), y=(y,Y), det(x,y)=D>0 and |7Y-6X| < D.
                    for X in range(-((D - 1 - 7 * Y) // 6), (D - 1 + 7 * Y) // 6 + 1):
                        if (D + X * y) % Y:
                            continue
                        x = (D + X * y) // Y
                        cols = ((Y, -X), (-y, x))
                        rows = ((1, 0, a, b), (1, 0, A, B),
                                (4, 3, c, 0), (7, 6, h, 0))
                        terms = [(u * i + v * k, w * i + z * k)
                                 for u, v, w, z in rows for i, k in cols]
                        if any(abs(i) >= D for i, k in terms):
                            continue
                        counts["after limiting cap"] += 1
                        for T in powers(D * m * m):
                            if any((i * T + k) % D for i, k in terms):
                                continue
                            # w = [2(t-b)(t*x-s*y) + 2*T*t*y]/t².
                            if any((2 * (t - b) * (t * i - s * k) + 2 * T * t * k) % (m * m)
                                   for i, k in ((x, y), (X, Y))):
                                continue
                            raise AssertionError((a, A, f, F, c, h, D, (x, X), (y, Y), T))
    for key, count in counts.items():
        print(f"{key}: {count}")
    print("survivors after divisibility: 0")


def witness(d):
    T = 4 ** d
    x, y = (9, -1), (5, 3)
    z = tuple(2 * a + b for a, b in zip(x, y))
    assert (224 - 5 * T) % 6 == 0
    w = ((224 - 5 * T) // 6, -T // 2)
    M = ((3 * T // 32, -5 * T // 32 + 3),
         (3 * T // 32, -5 * T // 32 - 1))
    H = ((15 * T // 32, 7 * T // 32),
         (27 * T // 32, 19 * T // 32))
    assert max(abs(q) for v in M + H + (x, z, w, y) for q in v) == 27 * T // 32

    def residual(P, v, target):
        return tuple(a * v[0] + b * v[1] - q * T for (a, b), q in zip(P, target))

    assert residual(M, x, (1, 1)) == (-3, 1)
    assert residual(M, z, (2, 2)) == (3, -1)
    assert residual(H, x, (4, 7)) == (0, 0)
    assert residual(H, z, (11, 20)) == (0, 0)
    assert residual(M, w, (2, 4)) == (0, 0)
    assert residual(H, y, (3, 6)) == (0, 0)


if __name__ == "__main__":
    finite_cases()
    for exponent in range(5, 41):
        witness(exponent)
    print("E=20 witness for d=5..40 passed")
