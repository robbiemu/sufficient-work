"""Exact finite verification for the two questions on rectangular trades.

Encode -1 by a set bit. All integers label finite sets or sums.
No Hadamard classification or input database is used.
"""

from collections import Counter
from itertools import combinations


def words(matrix):
    n = len(matrix)
    assert all(len(row) == n and set(row) <= {1, -1} for row in matrix)
    out = [sum((s < 0) << j for j, s in enumerate(row)) for row in matrix]
    assert all(2 * (a ^ b).bit_count() == n for a, b in combinations(out, 2))
    return out


def transpose(rows):
    return [
        sum(((x >> j) & 1) << i for i, x in enumerate(rows)) for j in range(len(rows))
    ]


def examples20():
    squares = {i * i % 19 for i in range(1, 19)}
    paley = words(
        [
            [1 if i * j == 0 or (j - i) % 19 in squares else -1 for j in range(20)]
            for i in range(20)
        ]
    )
    patterns = ["+----", "+----", "+-++-", "++--+"]
    blocks = [[1, 2, 3, 4], [-2, 1, -4, 3], [-3, 4, 1, -2], [-4, -3, 2, 1]]

    def entry(f, i, j):
        v = 1 if patterns[abs(f) - 1][(j - i) % 5] == "+" else -1
        return v if f > 0 else -v

    other = words(
        [
            [entry(f, i, j) for f in row for j in range(5)]
            for row in blocks
            for i in range(5)
        ]
    )
    return paley, other


def halves(rows):
    # Choose the representative containing column zero. An opposite pair of
    # rows must disagree in exactly five of the ten selected positions.
    tally = Counter()
    examined = 0
    for part in combinations(range(1, 20), 9):
        cols = 1 + sum(1 << j for j in part)
        restricted = [x & cols for x in rows]
        left = [x for x in restricted if x.bit_count() % 2 == 0]
        right = [x for x in restricted if x.bit_count() % 2]
        examined += 1
        if not left or not right:
            continue
        if all((x ^ y).bit_count() == 5 for x in left for y in right):
            tally[min(len(left), len(right))] += 1
    assert examined == 92378 and tally == Counter({2: 190})
    return examined, tally


def quadruples(rows):
    high = {
        (1 << i) + (1 << j) + (1 << k) + (1 << h)
        for i, j, k, h in combinations(range(20), 4)
        if abs(20 - 2 * (rows[i] ^ rows[j] ^ rows[k] ^ rows[h]).bit_count()) == 12
    }
    return len(high), sum((x ^ y) in high for x, y in combinations(high, 2))


def pairing(a, b, i, j):
    # The two even vectors are e_0+e_i and e_0+e_j.
    return ((a[0] ^ a[i] ^ b[0] ^ b[i]) & (a[0] ^ a[j])).bit_count()


def twenty():
    p, w = examples20()
    for rows in [p, transpose(p)]:
        print("half panels", halves(rows))
    a, b = quadruples(p), quadruples(w)
    assert a == (285, 1710) and b == (285, 3960)
    assert (pairing(p, w, 1, 4), pairing(p, w, 4, 1)) == (6, 5)
    print("quadruples and pairs", a, b, "fixed-table counts", 6, 5)


def binary_rank(values):
    pivots = {}
    for x in values:
        while x and x.bit_length() in pivots:
            x ^= pivots[x.bit_length()]
        if x:
            pivots[x.bit_length()] = x
    return len(pivots)


def small():
    # Enumerate every nonempty pair of subsets, with no complement reduction.
    for n in [4, 8]:
        rows = words(
            [[(-1) ** ((i & j).bit_count()) for j in range(n)] for i in range(n)]
        )
        if n == 4:
            target = [rows[i] for i in [0, 2, 3, 1]]
            assert (pairing(rows, target, 1, 2) + pairing(rows, target, 2, 1)) % 2
        else:
            perm = [0, 1, 3, 6, 7, 4, 5, 2]
            target = [x ^ (1 << j) for x, j in zip(rows, perm)]
        assert all(2 * (a ^ b).bit_count() == n for a, b in combinations(target, 2))
        delta = sum((a ^ b) << (i * n) for i, (a, b) in enumerate(zip(rows, target)))
        rect = []
        for r in range(1, 1 << n):
            for c in range(1, 1 << n):
                if all(
                    ((r >> i) ^ (r >> j)) % 2 == 0
                    or 2 * ((rows[i] ^ rows[j]) & c).bit_count() == c.bit_count()
                    for i, j in combinations(range(n), 2)
                ):
                    rect.append(sum(c << (i * n) for i in range(n) if (r >> i) & 1))
        rank = binary_rank(rect)
        assert binary_rank([*rect, delta]) == rank + 1
        if n == 4:
            assert rank == n * (n + 1) // 2
        print("order, rectangles, rank, augmented", n, len(rect), rank, rank + 1)


if __name__ == "__main__":
    small()
    twenty()
