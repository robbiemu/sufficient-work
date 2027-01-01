"""One-switch witnesses at width 256, then basis probes and full Gram replay."""

from itertools import combinations, product


def walsh(a, b):
    return (-1) ** ((a & b).bit_count() % 2)


def align(s):
    return 64 + sum(1 << j for j in range(6) if s[0] != s[j+1])


def check():
    active = [0, 1, 2, 4, 8, 16, 32]
    # ln(1024) = 10 ln(2) < 7.
    assert 14**2 == 28*7
    count = 0
    for s in product((-1, 1), repeat=14):
        y, z = align(s[:7]), align(s[7:])
        a = int(s[0] != s[7])
        swap = (y, z) if y != z else (1, 2)
        assert 0 not in swap and len(set(swap)) == 2
        assert dict(zip(swap, reversed(swap))).get(y, y) == z
        peak = sum(s[i]*walsh(y, v) + s[7+i]*walsh(a, 1)*walsh(z, v)
                   for i, v in enumerate(active))
        assert abs(peak) == 14
        count += 1
    assert count == 16384

    def entry(r, c):
        a, y = divmod(r, 128)
        b, v = divmod(c, 128)
        if b:
            y = {64: 127, 127: 64}.get(y, y)
        return walsh(a, b)*walsh(y, v)

    table = [[entry(r, c) for c in range(256)] for r in range(256)]
    assert sum(table[i][j] != walsh(i, j) for i in range(256) for j in range(256)) == 256
    assert all(table[0][i] == table[i][0] == 1 for i in range(256))
    assert all(sum(x*y for x, y in zip(r, s)) == 0 for r, s in combinations(table, 2))
    labels = [[sum(1 << j for j in range(7) if table[y][128*b+(1 << j)] < 0)
               for y in range(128)] for b in range(2)]
    for i, row in enumerate(table):
        a, y = divmod(i, 128)
        assert row == [walsh(a, b)*walsh(labels[b][y], v)
                       for b in range(2) for v in range(128)]
    print("16384 masks defeated, 256 edits in sample, 1792 basis probes recover all entries")


if __name__ == "__main__":
    check()
