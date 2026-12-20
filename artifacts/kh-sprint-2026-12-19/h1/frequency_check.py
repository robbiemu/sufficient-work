"""Indicator spectra and unchanged Walsh pivots for frequency.md."""

from rank2_boundary_check import rank, verify
from rank2_check import dot


def check(r, masks=None):
    q = 1 << r
    n = q * q
    bits = [1 << j for j in range(r)]
    labels = [0] * q
    for j, e in enumerate(bits):
        f = bits[(j + 1) % r]
        assert labels[f] == labels[f ^ e] == 0
        labels[f] = labels[f ^ e] = e
    F = [x & labels[x // q] for x in range(n)]
    G = [
        sum(e for e in bits if ((y % q) | e) == q - 1 and not (y // q & e))
        for y in range(n)
    ]
    if masks is not None:
        assert r == 3 and all(m.bit_count() % 2 for m in masks)
        G = [0] * n
        for y in range(n):
            for i, m in enumerate(masks):
                a = (i + 1) % r
                b = (i + 2) % r
                h = ((y >> a) & 1) + 2 * ((y >> b) & 1) + 4 * ((y >> (r + i)) & 1)
                if h in (3, 5, 6, 7):
                    G[y] |= ((m >> (3, 5, 6, 7).index(h)) & 1) << i
    verify(F, G, r)
    for values in F, G:
        assert values[0] == 0 and all(values[1 << j] == 0 for j in range(2 * r))
        assert rank([x + n * values[x] for x in range(n)]) == 3 * r
        assert all(
            any(values[x ^ s] != values[x] for x in range(n)) for s in range(1, n)
        )
    t = q - 1
    assert {F[x ^ t] ^ F[x] for x in range(n)} == {0, *bits}
    coeff = [
        sum((-1) ** dot(y, t) for y in range(n) if dot(u, G[y]))
        for u in range(1, q)
    ]
    if masks is None:
        assert coeff == [
            (-1) ** (r + 1) * (q // 2) * (u.bit_count() - 1) for u in range(1, q)
        ]
    print("indicator coefficients", coeff)
    return coeff


if __name__ == "__main__":
    assert check(3) == [0, 0, 4, 0, 4, 4, 8]
    assert rank([3, 5, 6]) == 2 and rank([3, 5, 7]) == 3
    check(4)
    for masks, expected in [
        ((1, 4, 7), [0, 0, 0, 0]),
        ((1, 1, 7), [4, 0, 0, 0]),
        ((1, 1, 4), [4, -4, 0, 0]),
        ((1, 2, 13), [-4, 4, -4, 0]),
        ((1, 2, 11), [-4, 8, 0, 4]),
        ((1, 1, 1), [4, 4, 4, 8]),
    ]:
        a, b, c, e = expected
        assert check(3, masks) == [0, 0, a, 0, b, c, e]
