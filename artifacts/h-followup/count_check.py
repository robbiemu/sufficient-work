"""Exact finite checks of the modular obstruction and balanced-block injection."""

from itertools import combinations, product


def walsh(i, j):
    return (-1) ** ((i & j).bit_count() % 2)


def prefix(d):
    copies, rem = divmod(d - 16, 72)
    assert copies >= 0 and not rem
    rows = []
    for i in range(8):
        w = [walsh(i, j) for j in range(8)]
        block = [1 - 2 * (i == j) for j in range(8)] + w[1:] * 4
        rows.append((w + block * copies) * 2)
    exceptional = [(i, sum(column)) for i, column in enumerate(zip(*rows))
                   if sum(column) % 3]
    assert exceptional == [(0, 8), (d // 2, 8)]
    return rows


def gram(rows, d):
    # Positive signs use byte 0, negative signs byte 1. XOR counts Hamming distance.
    assert all(len(row) == d and set(row) <= {-1, 1} for row in rows)
    packed = [int.from_bytes(bytes(x < 0 for x in row), 'little') for row in rows]
    assert all((a ^ b).bit_count() * 2 == d for a, b in combinations(packed, 2))


def opposite(i, width):
    first = [walsh(i, j) for j in range(width // 2)]
    return first + [-x for x in first]


def endpoint(d):
    rows = prefix(d) + [opposite(i, d) for i in range(d // 2)]
    gram(rows, d)
    assert all(z[0] == -z[d // 2] for z in rows[8:])
    assert (len(rows) == d) == (d == 16)
    print(f"width {d}, attained height {len(rows)}, full extension dot would be {16 - d}")


def grouped():
    d, t, w = 65536, 64, 1024
    length = (d - w) // 36
    assert length == 7 * 256 and 16 < 2 * t <= w
    old = prefix(d)
    # First w/2 positions of both halves, then group by the offset within B.
    order = [base + i for base in (0, d // 2) for i in range(w // 2)]
    for a in range(36):
        order.extend(base + i for base in (0, d // 2)
                     for i in range(w // 2 + a, d // 2, 36))
    assert sorted(order) == list(range(d))
    top = [[row[j] for j in order] for row in old]
    assert [row[:w] for row in top] == prefix(w)
    assert all(len(set(row[i:i+length])) == 1 for row in top for i in range(w, d, length))
    added = []
    for i in range(t):
        row = opposite(i, w)
        for group in range(36):
            row.extend([walsh(i + 1, j ^ group) for j in range(256)] * 7)
        added.append(row)
    gram(top + added, d)
    print(f"width {d}, {t} extra rows, 36 balanced groups of length {length}")


def normalize():
    vectors = list(product((-1, 1), repeat=4))
    partial = balanced = 0
    for u, v, w in product(vectors, repeat=3):
        if all(sum(a*b for a, b in zip(x, y)) == 0 for x, y in combinations((u, v, w), 2)):
            partial += 1
            balanced += u == (1,) * 4
    assert partial == 2**4 * balanced == 384
    print(f"H(3,4) = {partial}, balanced pairs = {balanced}")


if __name__ == "__main__":
    normalize()
    endpoint(16)
    endpoint(1024)
    grouped()
