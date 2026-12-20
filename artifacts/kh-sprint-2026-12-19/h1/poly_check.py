"""Small exact checks of translated grids, Fourier groups and inverse pruning."""

from collections import Counter
from fractions import Fraction
from itertools import product


def walsh(a):
    a = list(a)
    width = 1
    while width < len(a):
        for start in range(0, len(a), 2 * width):
            for i in range(start, start + width):
                u, v = a[i], a[i + width]
                a[i], a[i + width] = u + v, u - v
        width *= 2
    return a


def dense_rectangle():
    # A target with no complete row in a 4-by-4 switched Walsh rectangle.
    target = [(x, y) for x, y in product(range(4), repeat=2) if x != y]
    e = 16
    sums = Counter((x ^ u, y ^ v) for (x, y), (u, v) in product(target, repeat=2))
    energy = sum(a * a for a in sums.values())
    # Here the full switch has Fourier A-norm one.
    assert energy * e >= len(target) ** 4
    cycles = sum(
        (x, v) in target and (u, y) in target
        for (x, y), (u, v) in product(target, repeat=2)
    )
    assert cycles * e**2 >= len(target) ** 4
    print("target size, energy, ordered four-cycles", len(target), energy, cycles)


def grids():
    # Two disjoint switches on paired perpendicular cosets at d=256.
    d = 256
    cells1 = set(product(range(16), range(0, d, 16)))
    cells2 = set(
        product(
            [x ^ 128 for x in range(d) if not x & 0x8E],
            [y ^ 1 for y in range(d) if not y & 0x71],
        )
    )
    changed = cells1 | cells2
    assert len(changed) == 2 * d
    # Check the Hadamard condition by counting agreements with packed rows.
    rows = [
        sum(1 << y for y in range(d) if ((x & y).bit_count() & 1) ^ ((x, y) in changed))
        for x in range(d)
    ]
    assert all(
        (rows[x] ^ rows[y]).bit_count() == d // 2 for x in range(d) for y in range(x)
    )

    recovered = set()
    for mask, target in [(0x0F, cells1), (0x71, cells2)]:
        # Enumerate all quotient translates, each weighted equally.
        grids = [
            [((t & mask) | (i & ~mask), (t & ~mask) | (i & mask)) for i in range(d)]
            for t in range(d)
        ]
        h = []
        for grid in grids:
            hits = set(grid) & changed
            assert len(hits & target) == 1
            h.append(walsh(int(c in hits) for c in grid))
            # An illustrative smaller cap than the theorem uses.
            if len(hits) <= 8:
                for u, v in hits:
                    r = [x for x in range(d) if (x, v) in changed]
                    s = [y for y in range(d) if (u, y) in changed]
                    assert len(r) * len(s) == d
                    recovered.update(product(r, s))
        f = [r[0] for r in h]
        assert Counter(f) == {1: 252, 65: 4}
        # The h values above use denominator d. Masses below use d^2.
        masses = [sum(map(abs, walsh(col))) for col in zip(*h)]
        assert sum(masses) <= 2 * d * d  # take L=2
        assert all(sum(z * z for z in row) == d * row[0] for row in h)
        for q in (1, 64):
            keep = [z for z in range(d) if masses[z] <= 8 * 2 * q * d]
            g = [sum(row[z] ** 2 for z in keep) for row in h]  # denominator d
            assert all(0 <= v <= a * d for a, v in zip(f, g))
            assert all(2 * v >= q * d for a, v in zip(f, g) if q <= a < 2 * q)
            assert sum(map(abs, walsh(g))) <= 8 * 4 * q * d * d
            if q == 1:
                assert 0 < len(keep) < d
        print(
            "mask, grid-count histogram, groups excluded at Q=1",
            hex(mask),
            dict(Counter(f)),
            sum(a > 16 * d for a in masses),
        )
    assert recovered == changed
    print("grid changes recovered", len(recovered))


def inverse():
    d = 256
    r = set(range(16))
    s = set(range(0, d, 16))
    target = set(product(r, s))  # W has constant sign +1 here
    # Z is the genuine change with (0,0) omitted, in two disjoint blocks.
    x = [r - {0}, {0}]
    y = [s, s - {0}]
    assert set().union(*(set(product(i, j)) for i, j in zip(x, y))) == target - {(0, 0)}

    def transform(v):
        return walsh(int(j in v) for j in range(d))

    wy = [transform(v) for v in y]
    wx = [transform(v) for v in x]
    # P = -WY(dI - 2X^T WY)^(-1) X^T W = left right^T / denom.
    a, b, c, e = [
        d * (i == j) - 2 * sum(wy[j][u] for u in x[i])
        for i, j in product(range(2), repeat=2)
    ]
    denom = a * e - b * c
    assert denom
    left = [(c * v - e * u, b * u - a * v) for u, v in zip(*wy)]
    right = list(zip(*wx))

    def gram(vectors):
        result = {}

        def fill(start, end):
            if end == start + 1:
                u, v = vectors[start]
                result[start, end] = (u * u, u * v, v * v)
            else:
                mid = (start + end) // 2
                p = fill(start, mid)
                q = fill(mid, end)
                result[start, end] = tuple(i + j for i, j in zip(p, q))
            return result[start, end]

        fill(0, d)
        return result

    g, h = gram(left), gram(right)
    stack = [(0, d, 0, d)]
    seen = set()
    tests = 0
    while stack:
        row_start, r1, p, q = stack.pop()
        tests += 1
        xx, xy, yy = g[row_start, r1]
        uu, uv, vv = h[p, q]
        if 4 * (xx * uu + 2 * xy * uv + yy * vv) < denom**2:
            continue
        if r1 > row_start + 1:
            mid = (row_start + r1) // 2
            stack.extend([(row_start, mid, p, q), (mid, r1, p, q)])
        elif q > p + 1:
            mid = (p + q) // 2
            stack.extend([(row_start, r1, p, mid), (row_start, r1, mid, q)])
        else:
            seen.add((row_start, p))
    assert seen == target
    # A dense oracle is used only to check the finite example.
    error = max(
        abs(u * v + w * z - denom * ((i, j) in target))
        for i, (u, w) in enumerate(left)
        for j, (v, z) in enumerate(right)
    )
    assert 0 < 30 * error <= abs(denom)
    print(
        "inverse max error, visited nodes, recovered changes",
        Fraction(error, abs(denom)),
        tests,
        len(seen),
    )


if __name__ == "__main__":
    dense_rectangle()
    grids()
    inverse()
