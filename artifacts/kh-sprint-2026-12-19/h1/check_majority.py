"""Finite checks of the two obstructions in majority.md. Python standard library only."""

from itertools import product
from math import log


def walsh_rows(d):
    return tuple(
        sum(((i & j).bit_count() % 2) << j for j in range(d))
        for i in range(d)
    )


def sparse():
    k = 8
    d = 2**k
    rows = walsh_rows(d)
    last = 1 << (k - 2)
    half = d // 2
    active = tuple(half * b + z for b in range(2) for z in (0, 1, 2, 4, 8, 16, 32))
    t = len(active)
    assert t > 2 * log(4 * d)
    supports = set()
    # For every choice of half and g, the row cosets partition all rows.
    coverage_per_row = [0] * d
    for b, c, u in product((0, 1), (0, 1), range(last, half)):
        cols = [half * b + z for z in range(half) if ((u & z).bit_count() ^ c) & 1]
        assert len(cols) == d // 4
        colmask = sum(1 << y for y in cols)
        for y in cols:
            coverage_per_row[y] += 1
        linear = {0, half, u, u ^ half}
        # Every row difference outside the four-point direction cancels.
        assert {a for a, row in enumerate(rows)
                if 2 * (row & colmask).bit_count() != len(cols)} == linear
        remaining = set(range(d))
        while remaining:
            a = min(remaining)
            block = frozenset(a ^ v for v in linear)
            assert block <= remaining
            remaining -= block
            supports.add((block, colmask))
    assert len(supports) == d * d // 4
    assert set(coverage_per_row) == {len(supports) // d}
    for mask in range(1 << t):
        first = mask & ((1 << 7) - 1)
        second = mask >> 7
        a = half * (second & 1) + sum(
            ((((second >> j) ^ second) & 1) << (j - 1)) for j in range(1, 7)
        )
        g = first ^ sum(((rows[a] >> active[j]) & 1) << j for j in range(7))
        u = last + sum((((g >> j) ^ g) & 1) << (j - 1) for j in range(1, 7))
        block = frozenset((a, a ^ half, a ^ u, a ^ u ^ half))
        colmask = (rows[u] ^ ((1 << half) - 1 if g & 1 else 0)) & ((1 << half) - 1)
        assert (block, colmask) in supports
        signed = rows[a] ^ colmask
        assert sum(((signed >> y) & 1) << j for j, y in enumerate(active)) == mask
    print(f"Sparse d={d}, {len(supports)} switches, all {1 << t} active masks defeated, p=1/{d}.")


def dense():
    d = 128
    rows = walsh_rows(d)
    target_sq = 2 * log(4 * d) * d
    g = 1
    while g < 4 * target_sq / d:
        g *= 2
    assert g == 64
    a = d // g
    # Tensoring three order-four signs with an order-two constant factor.
    s = sum((((j & (j >> 1) & 21).bit_count()) & 1) << j for j in range(d))
    modulated = [row ^ s for row in rows]
    peak = max(abs(d - 2 * w.bit_count()) for w in modulated)
    assert peak**2 <= target_sq
    second = fourth = total = count = 0
    best = 0
    # Each nonzero u generates a different subspace of size two.
    for u in range(1, d):
        pairs = tuple((1 << j) | (1 << (j ^ u)) for j in range(d) if j < (j ^ u))
        for xi, w in enumerate(modulated):
            equal = sum((pair & w).bit_count() != 1 for pair in pairs)
            magnitude = 2 * equal
            second += 4 * equal
            fourth += 16 * equal
            total += magnitude
            count += g
            if magnitude > best:
                changed = sum(pair for pair in pairs if pair & w == pair)
                assert d - 2 * (w ^ changed).bit_count() == magnitude
                # All frequencies outside U^perp cancel on every changed pair.
                assert all((row & changed).bit_count() * 2 == changed.bit_count()
                           for z, row in enumerate(rows) if (z & u).bit_count() & 1)
                best = magnitude
    assert second == a * count
    assert fourth == (3 * a * a - 2 * a) * count
    assert (g * total / count) ** 2 > target_sq
    print(f"Dense d={d}, {count} coset sums, center peak {peak}, mean aligned sum {g*total/count:g}, best {best}.")


if __name__ == "__main__":
    sparse()
    dense()
