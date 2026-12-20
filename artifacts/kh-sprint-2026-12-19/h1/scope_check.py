"""Finite witnesses for scope.md and the scale example in the scan manuscript."""
from decimal import Decimal, localcontext
from math import ceil


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def gram(rows):
    return [[dot(x, y) for y in rows] for x in rows]


def diagonal(values):
    return [[v if i == j else 0 for j in range(len(values))] for i, v in enumerate(values)]


def examples():
    indices = range(16)
    w = [[(-1) ** ((i & j).bit_count()) for j in indices] for i in indices]
    p = (0, 1, 3, 6, 7, 4, 5, 2)
    for diagonal_flip in (True, False):
        a = [row.copy() for row in w]
        for i in indices:
            for j in indices:
                flip = i == j if diagonal_flip else i < 8 and j % 8 == p[i]
                if flip:
                    a[i][j] *= -1
        delta = [[(w[i][j] - a[i][j]) // 2 for j in indices] for i in indices]
        assert sum(abs(v) for row in delta for v in row) == 16
        if diagonal_flip:
            assert gram(delta) == diagonal([1] * 16) and dot(a[0], a[3]) == -4
        else:
            assert gram(delta) == diagonal([2] * 8 + [0] * 8) and gram(a) == diagonal([16] * 16)
    s = [(-1) ** ((j & 3 == 3) + (j & 12 == 12)) for j in indices]
    assert {abs(dot(row, s)) for row in w} == {4}
    changed = w[0][:4] + s[4:]
    assert sum(x != y for x, y in zip(changed, w[0])) == 5
    assert dot(changed, s) == 14 > (32 * Decimal(64).ln()).sqrt() > 4
    print("16 edits, ranks 16 and 8. Five flips in one row raise 4 to 14.")


def one_row():
    # A transcript observes p positive and n negative products. Every unread
    # product can independently finish with either sign in the whole-row model.
    for d in (1, 2, 4, 8, 16, 32):
        b = (2 * d * Decimal(4*d).ln()).sqrt()
        ell = max(0, ceil((d - b) / 2))
        for p in range(d + 1):
            for n in range(d - p + 1):
                q = d - p - n
                worst = max(abs(p - n + 2*j - q) for j in range(q + 1))
                assert worst == d - 2 * min(p, n)
                assert (worst <= b) == (min(p, n) >= ell)
        print("Order", d, "minimum reads per row on Walsh with arbitrary one-row edits", 2 * ell)


def scale():
    m, d = 128, 64
    with localcontext() as ctx:
        ctx.prec = 50
        ell = ceil(Decimal(128*m*d).ln())
        c = ceil((2*Decimal(4*m*d).ln()).sqrt() * Decimal(4).exp())
    assert (ell, c) == (14, 249)
    cap = 16 * 10**4 * ell**5
    b = 2 * c * cap
    k = 10**6 * ell * b**3
    steps = 128 * ell * k**2
    assert (cap, b) == (86051840000, 42853816320000)
    assert 2175 * 10**96 < steps < 2185 * 10**96
    print("Outer steps for m=128, d=64", steps)


if __name__ == "__main__":
    examples()
    one_row()
    scale()
