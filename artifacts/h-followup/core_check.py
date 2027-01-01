"""Integer replay of the order-65 construction and the localized edit witness.

Use the formulas in John Colvin's SignMatrices (source and pin in cores.md).
Indices for the two joins are bits, and the inner order-four table is Walsh.
"""

from itertools import combinations, permutations, product


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def distance(a, b):
    return sum(x != y for r, s in zip(a, b, strict=True) for x, y in zip(r, s, strict=True))


def hadamard(a):
    assert all(len(row) == len(a) and set(row) <= {-1, 1} for row in a)
    assert all(dot(r, s) == 0 for r, s in combinations(a, 2))


def determinant(matrix):
    """Bareiss elimination with exact divisions and row pivoting."""
    a = [row[:] for row in matrix]
    den = orientation = 1
    for i in range(len(a)-1):
        p = next(j for j in range(i, len(a)) if a[j][i])
        if p != i:
            a[i], a[p] = a[p], a[i]
            orientation *= -1
        for r in range(i+1, len(a)):
            for c in range(i+1, len(a)):
                num = a[i][i]*a[r][c] - a[i][c]*a[r][i]
                a[r][c], rem = divmod(num, den)
                assert not rem
        den = a[i][i]
    return orientation * a[-1][-1]


def walsh(i, j):
    return (-1) ** ((i & j).bit_count() % 2)


def swap(x, u, v):
    return v if x == u else u if x == v else x


def entry(row, col):
    a, b, c = 0, 1, 2
    outer, i, u, k = row
    half, j, v, l = col
    marked = i == a and k in (a, b, c)
    scale = walsh(outer, 1-u) * (1 if marked and not u else walsh(a, k))
    if half and not marked:
        u = 1-u
    p = swap((u, k), (1, j), (1, b))
    bit, index = swap(p, (0, c), (1, a))
    inner = walsh(i, j) * walsh(bit, v) * walsh(index, l)
    left = walsh(i, k) if u else 1
    right = walsh(1, v) * walsh(b, l) * walsh(a, j)
    return scale * walsh(outer, half) * left * inner * right


def check():
    labels = list(product(range(2), range(4), range(2), range(4)))
    f = [[entry(i, j) for j in labels] for i in labels]
    hadamard(f)
    target = [labels.index((0, 0, 0, k)) for k in range(3)]
    assert all(sum(f[i]) == 0 for i in target)
    assert all(f[0][j]*f[1][j]*f[2][j] == 1 for j in range(64))
    mask = [-1 if all(f[i][j] == 1 for i in target) else 1 for j in range(64)]
    assert mask.count(-1) == 16
    k = [[a*b for a, b in zip(row, mask)] for row in f]
    hadamard(k)
    core = [f[i] if i in target else row for i, row in enumerate(k)]
    assert distance(core, k) == 48
    assert [dot(core[i], mask) for i in target] == [-32]*3
    assert max(abs(dot(row, mask)) for row in k) == 16
    assert max(abs(dot(row, mask)) for row in core) == 32
    assert 100 * 16**2 < 2*64*8*69 < 2*64*8*70 < 100 * 32**2
    bordered = [[1] + [-1]*64] + [[1] + row for row in core]
    assert 4 * abs(determinant(bordered)) == 37 * 64**32

    # Check the six predicted nearest tables and all other signed permutations.
    counts = []
    for perm in permutations(target):
        for signs in product((-1, 1), repeat=3):
            candidate = k[:]
            for i, p, s in zip(target, perm, signs):
                candidate[i] = [s*z for z in k[p]]
            hadamard(candidate)
            counts.append(distance(candidate, core))
    assert sorted(counts) == [48]*6 + [80]*18 + [112]*18 + [144]*6
    print("d=64, determinant ratio 37/4, peaks 16 and 32, 3 rows with 16 edits each")
    print("48 signed permutations checked, 6 at distance 48")


if __name__ == "__main__":
    check()
