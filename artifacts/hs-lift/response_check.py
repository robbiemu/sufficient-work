"""Exact finite examples in smooth.md and direct.md. Run with Python 3.15.

Use the rational phase with period 16 and the specified low bit at ties.
These checks do not test the asymptotic walk or the batch bound.
"""
from itertools import product
from math import sumprod


def words(n):
    return product((-1, 1), repeat=n)


def apply(A, x):
    return tuple(sumprod(row, x) for row in A)


def bit(n):
    return ((abs(n)+4)//8) % 2


def smooth():
    assert tuple(map(bit, (-12, -4, 4, 12))) == (0, 1, 1, 0)
    for n in range(-40, 41):
        distance = min(n % 16, -n % 16)
        if distance != 4:
            assert bit(n) == (distance > 4)

    W = tuple(tuple((-1)**(i & j).bit_count() for j in range(4)) for i in range(4))
    for b, magnitudes, excess in [(-14, (5, 33), -532), (18, (37, 1), 684)]:
        x = (19, b, 0, 0)
        y = apply(W, x)
        assert tuple(v % 16 for v in y) == (5, 1, 5, 1)
        assert tuple(map(abs, y)) == magnitudes*2
        assert tuple(map(bit, y)) == (1, 0, 1, 0)
        for z in words(4):
            signed = apply(W, tuple(a*s for a, s in zip(x, z)))
            for row, u, v in zip(W, y, signed):
                assert bit(u) == (row[0] == row[1])
                assert v*v - sumprod(x, x) == row[0]*row[1]*excess*z[0]*z[1]
        print(x, "magnitudes", magnitudes, "selected excess coefficient", excess)


indices = tuple(product(range(2), repeat=3))


def lift(T):
    def entry(i, f, p, j, b, q):
        core = T[i][j] if p == b == 0 else (-1)**(i*j + f*b + p*q)
        return core * (-1)**(f*(1-p) + q*(1-b))

    return tuple(tuple(entry(*r, *c) for c in indices) for r in indices)


def direct():
    family = {lift((u, v)) for u in words(2) for v in words(2) if sumprod(u, v) == 0}
    assert len(family) == 8
    for A in family:
        for i, row in enumerate(A):
            assert apply(A, row) == tuple(8*(i == j) for j in range(8))
    W = lift(((1, 1), (1, -1)))
    flipped = lift(((-1, -1), (1, -1)))
    assert sum(a != b for r, s in zip(W, flipped) for a, b in zip(r, s)) == 8

    x = (1,)*8
    witness = tuple((-1)**j for j, b, q in indices)
    for orientation, pairs in [("forward", [(0, 1), (4, 5)]),
                               ("transpose", [(0, 2), (4, 6)])]:
        tables = family if orientation == "forward" else [tuple(zip(*A)) for A in family]
        unsigned = {apply(A, x) for A in tables}
        assert unsigned == {(4,)*4 + (0,)*4}
        y = unsigned.pop()
        band = {i for i, v in enumerate(y) if 4 <= abs(v) <= 8}
        assert band == {i for i, v in enumerate(y) if bit(v)} == set(range(4))
        signed = {apply(A, witness) for A in tables}
        assert signed == {(0,)*4 + (4,)*4}
        v = signed.pop()
        witness_energy = sum(v[i]**2 for i in band)
        assert witness_energy == 0
        print(orientation, "witness", witness, "products", y, v, "band energy", witness_energy)

        fixed = sharp = energy = both = 0
        for z in words(8):
            replies = {apply(A, z) for A in tables}  # x is all ones
            assert (len(replies) == 1) == all(z[i] == z[j] for i, j in pairs)
            if len(replies) != 1:
                continue
            v = replies.pop()
            # Squared sharp threshold 16 ln(32) = 80 ln(2) lies in (40,60)
            # by integrating 1/t between its minimum and chord on [1,2].
            # Every output is even, so this permits exactly peaks <= 6.
            peak_ok = max(map(abs, v)) <= 6
            total = sum(v[i]**2 for i in band)
            energy_ok = total <= len(band)*sumprod(x, x)
            fixed += 1
            sharp += peak_ok
            energy += energy_ok
            both += peak_ok and energy_ok
        assert (fixed, sharp, energy, both) == (64, 56, 40, 36)
        print(orientation, "fixed, sharp among fixed, band/bit among fixed, both",
              fixed, sharp, energy, both)


if __name__ == "__main__":
    smooth()
    direct()
