"""Tiny exact merge trees for scan.md §2. Run with python3 -B cap_check.py.

Use artificial L=3, C0=1, eta=1/N. Check |y| <= 1/2 directly on both
proposals before using F. These constants do not imply that range in general.
Enumerate relative signs instead of running the rough walk. No outer walk.
Use powers_check's comparison decoder for k <= 2 and for the d=2 quartic.
At d=4 use direct rational powers above k=2. The N=1 cap is just a square.
"""

from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb

from powers_check import power2, replay


def tree(A, u, v, weights, N, scale=4):
    # One pair of labels. The second is zero, with positive weight allowed.
    d = len(A)
    U, V = (u, (0,) * d), (v, (0,) * d)
    rows = [
        tuple(Q(a + b * t, scale) for a, b, t in zip(x, y, p))
        for x, y in zip(U, V)
        for p in A
    ]
    assert len(weights) == len(rows) and min(weights) >= 0 and sum(weights) == 1
    J = max(map(abs, u + v))
    L, eta = 3, Q(1, N)
    budget = Q(1, 2 * L)

    def values(row, blocks):
        return [sum((s * row[j] for j, s in block), Q(0)) for block in blocks]

    encoded = 0

    @cache
    def power(blocks, k):
        nonlocal encoded
        direct = tuple(sum(z**k for z in values(row, blocks)) for row in rows)
        if d > 2 and k > 2:
            return direct
        encoded += 1
        lists = [[block] * k for block in blocks]
        packed = replay(1, d, J, lists, (U, V), ([(1,) * d] * d, A), collect=True)
        result = tuple(Q(x, scale**k) for x in packed)
        assert result == direct
        return result

    def f(z):
        assert abs(z) <= Q(1, 2)
        return eta * (1 - (1 - z**2) ** N)

    def cap(blocks):
        direct = [sum(map(f, values(row, blocks))) for row in rows]
        terms = [power(blocks, 2 * k) for k in range(1, N + 1)]
        result = [
            eta * sum((-1) ** (k + 1) * comb(N, k) * x for k, x in enumerate(xs, 1))
            for xs in zip(*terms)
        ]
        assert result == direct
        return result

    def energy(blocks):
        return sum(w * x for w, x in zip(weights, power(blocks, 2)))

    blocks = tuple(((j, 1),) if j < d else () for j in range(power2(d)))
    phi = cap(blocks)
    assert all(p <= e <= 1 for p, e in zip(phi, power(blocks, 2)))
    initial = energy(blocks)
    choices = []
    # For each node cache the number of frontier leaves if reached from above.
    frontier = [[1] * len(blocks) for _ in rows]
    largest = 0
    while len(blocks) > 1:
        pairs = list(zip(blocks[::2], blocks[1::2]))

        def merge(signs):
            return tuple(x + tuple((j, t * s) for j, s in y) for (x, y), t in zip(pairs, signs))

        columns = []
        for plus, minus in zip(merge([1] * len(pairs)), merge([-1] * len(pairs))):
            a, b = cap((plus,)), cap((minus,))
            columns.append([(x - y) / 2 for x, y in zip(a, b)])
        c = list(zip(*columns))
        for row, cs, p in zip(rows, c, phi):
            zs = values(row, blocks)
            for x, y in zip(zs[::2], zs[1::2]):
                assert (f(x + y) + f(x - y)) / 2 <= f(x) + f(y)
            assert sum(map(abs, cs)) <= p <= 2 and max(map(abs, cs)) <= eta / 2
            assert sum(x * x for x in cs) <= eta

        def feasible(ts):
            return all(abs(sum(x * t for x, t in zip(cs, ts))) <= budget for cs in c)

        tau = next(ts for ts in product((1, -1), repeat=len(pairs)) if feasible(ts))
        reverse = tuple(-t for t in tau)
        first, second = energy(merge(tau)), energy(merge(reverse))
        assert first + second == 2 * energy(blocks)
        chosen = tau if first <= second else reverse
        assert feasible(chosen)
        choices.append(chosen)
        new_phi = cap(merge(chosen))
        opposite = cap(merge(tuple(-t for t in chosen)))
        for q, r, cs in zip(new_phi, opposite, c):
            assert (q - r) / 2 == sum(x * t for x, t in zip(cs, chosen))
        blocks = merge(chosen)
        for row, p, q, leaves in zip(rows, phi, new_phi, frontier):
            assert q <= p + budget and q <= 2
            zs = values(row, blocks)
            assert all(f(z) > eta / 2 for z in zs if z**2 >= eta)
            assert sum(z**2 >= eta for z in zs) <= 4 / eta
            counts = [x + y for x, y in zip(leaves[::2], leaves[1::2])]
            largest = max(largest, *counts)
            assert max(counts) <= 2 + (2 * L + 1) * 4 / eta <= 16 * L / eta
            leaves[:] = [b if z**2 >= eta else 1 for b, z in zip(counts, zs)]
        phi = new_phi
    roots = power(blocks, 1)
    assert energy(blocks) == sum(w * x**2 for w, x in zip(weights, roots)) <= initial
    print(
        f"N={N} d={d} encoded={encoded}/{power.cache_info().misses} power queries "
        f"weighted energy {initial} -> {energy(blocks)} max frontier {largest}"
    )
    return choices, roots, largest


if __name__ == "__main__":
    walsh = ((1, 1, 1, 1), (1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1))
    choices, roots, _ = tree(
        ((1, 1), (1, -1)), (-1, 0), (0, -1), (Q(1, 2), Q(1, 6), Q(1, 3), 0), 2
    )
    assert choices == [(-1,)] and roots == (0, Q(-1, 2), 0, 0)
    tree([p[:3] for p in walsh[:3]], (0,) * 3, (1, 1, -1), (Q(1, 6),) * 6, 1, scale=8)
    for degree in (1, 2, 3, 4):
        choices, _, frontier = tree(walsh, (0,) * 4, (1,) * 4, (Q(1, 8),) * 8, degree)
        assert choices[0] == (1, -1)  # equal columns cancel
        assert frontier == (3 if degree == 4 else 2)
