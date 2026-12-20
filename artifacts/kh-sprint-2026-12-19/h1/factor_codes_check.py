"""Residue representatives from binary labels and short column formulas."""

from math import prod
from random import Random

from crt_check import evaluate, setup


def signs(x, y):
    return 1 - 2 * (bin(x & y).count("1") % 2)


def packed(x, y, alpha, beta, r, basis, use_or):
    u = [sum(e for a, e in zip(x, basis) if a >> i & 1) for i in range(r)]
    if use_or:
        # NOT of the product of NOTs, evaluated over the integers.
        return [2 * prod(1 - a for i, a in enumerate(u) if b >> i & 1) - 1 for b in y]
    d = sum(a * e for a, e in zip(alpha, basis))
    return [
        sign * d * prod(1 - 2 * a for i, a in enumerate(u) if b >> i & 1)
        for sign, b in zip(beta, y)
    ]


def trial(rng, x, y, r, k, use_or=False):
    d = len(x)
    assert len(y) == d
    alpha, beta = [
        [1 if use_or else rng.choice([-1, 1]) for _ in range(d)] for _ in range(2)
    ]
    lists = [
        [
            [(j, rng.choice([-1, 1])) for j in range(d) if rng.randrange(3)]
            for _ in range(k)
        ]
        for _ in range(d)
    ]
    singleton = [[(0, 1)]] * k
    lists += [singleton, [[(0, -1)]] + singleton[1:], [[]] * k]
    bound = len(lists) * (6 * d) ** k
    moduli, basis, decode = setup(d, bound)
    codes = packed(x, y, alpha, beta, r, basis, use_or)
    power = (
        2 * (1 + d * prod(moduli)) ** max(1, r)
        if use_or
        else (1 + 2 * d * prod(moduli)) ** (r + 1)
    )
    assert all(abs(c) <= power for c in codes)
    for _ in range(4):
        a, b = [[rng.randrange(-3, 4) for _ in range(d)] for _ in range(2)]
        value = evaluate([u + v * c for u, v, c in zip(a, b, codes)], lists)
        assert abs(value) <= bound * power**k
        actual = decode(value)
        for i in range(d):
            row = [
                1 - 2 * bool(x[i] & y[j])
                if use_or
                else alpha[i] * beta[j] * signs(x[i], y[j])
                for j in range(d)
            ]
            assert all((c - w) % moduli[i] == 0 for c, w in zip(codes, row))
            direct = [u + v * w for u, v, w in zip(a, b, row)]
            assert actual[i] == evaluate(direct, lists) == evaluate(direct, lists[:-3])
    return 4 * d


def main():
    moduli, basis, decode = setup(2, 16)
    codes = packed([0, 1], [0, 1], [1, 1], [1, 1], 1, basis, False)
    assert codes == [5185, 5185 * (1 - 2432)]
    assert codes[1] != 2753 and (codes[1] - 2753) % prod(moduli) == 0
    assert decode(prod(codes)) == [1, -1]
    rng = Random(22190)
    cells = 0
    for r, d, k in ((0, 3, 1), (1, 5, 3), (4, 7, 4), (10, 4, 2)):
        x, y = [[rng.randrange(1 << r) for _ in range(d)] for _ in range(2)]
        cells += trial(rng, x, y, r, k)
    for r in range(2, 6):
        x = list(range(1 << r))
        cells += trial(rng, x, x, r, 2, use_or=True)

    # A degree-one query on a switched order-16 factor times Walsh of order two.
    def tensor(row):
        f = [a + 16 * ((a >> 2 == 1) if row else (a % 4 == 2)) for a in range(16)]
        values = [a + 32 * b for a in f for b in range(2)]
        rng.shuffle(values)
        return values

    cells += trial(rng, tensor(True), tensor(False), 6, 1)
    print("signed outputs", cells, "including formula and tensor cases")


if __name__ == "__main__":
    main()
