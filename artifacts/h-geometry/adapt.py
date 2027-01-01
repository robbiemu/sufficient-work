"""A finite obstruction to shift discovery after reading all row units.

Run python3 -B artifacts/h-geometry/adapt.py. This checks one second batch.
Row permutations preserve all mask peaks.
"""


def dot(a, b):
    return (a & b).bit_count() & 1


def h(r):
    # Low two bits are a, high two b. T has columns 2 and 3.
    a, b = r & 3, r >> 2
    return dot(a, b) | (dot(a, (0, 2, 3, 1)[b]) << 1)


def check():
    for t in (1, 2, 3):
        spectrum = [sum((-1)**(dot(t, h(r)) ^ dot(s, r)) for r in range(16))
                    for s in range(16)]
        assert set(map(abs, spectrum)) == {4}

    columns = [(1, 0), (0, 1), (1, 1), (1, 0), (0, 2), (1, 2),
               (2, 0), (0, 1), (1, 3)]
    k = len(columns)
    d = 1 << k
    points = range(d)
    units = [1 << j for j in range(k)]
    packed = [a | (b << 2) for a, b in columns]
    forms = [sum(e * dot(r, 1 << i) for e, r in zip(units, packed)) for i in range(4)]
    w = [sum(e * dot(h(r), 1 << i) for e, r in zip(units, packed)) for i in range(2)]
    v = [7, 56]
    assert all(dot(r, s) == 0 for r in forms for s in v)
    assert [[dot(r, s) for s in v] for r in w] == [[1, 0], [0, 1]]

    space = {0}
    for r in forms + w:
        space |= {x ^ r for x in space}
    assert len(space) == 64
    z = [min(x ^ r for r in space) for x in points]
    probes = [0, 1, 2, 14, 9, 5, 11, 7]
    assert [z[x] for x in probes] == list(range(8))
    f = [dot(v[0], x) | (dot(v[1], x) << 1) for x in probes]
    assert set(f) == set(range(4))

    # Each integer encodes a whole row, with physical column x at bit x.
    def row(y):
        r = sum(dot(y, form) << i for i, form in enumerate(forms))
        correction = h(r) ^ dot(y, w[0]) ^ (dot(y, w[1]) << 1)
        return sum((dot(y, x) ^ dot(correction, f[z[x]])) << x for x in points)

    base = [row(y) for y in points]
    u = 9
    assert {u, u ^ v[0], u ^ v[1]}.isdisjoint([0] + units)
    mask = sum(1 << x for x in probes)
    for s in v:
        rows = base.copy()
        rows[u], rows[u ^ s] = rows[u ^ s], rows[u]
        assert rows[0] == 0 and all(r & 1 == 0 for r in rows)
        assert all(rows[e] == sum(dot(e, x) << x for x in points) for e in units)
        assert all((rows[y] ^ base[y]) & mask == 0 for y in points)
        assert all((rows[y] ^ rows[j]).bit_count() == d // 2
                   for y in points for j in range(y))
        shifts = [a for a in range(1, d)
                  if all(rows[y ^ a] ^ rows[y] == rows[a] for y in points)]
        assert shifts == [s]
        print("swap", (u, u ^ s), "nonzero shifts", shifts)

    # A second probe w[0] in the zero coset sees the first swap.
    assert z[w[0]] == z[0] and dot(v[0], w[0]) == 1
    assert (base[u] ^ base[u ^ v[0]]) >> w[0] & 1
    print("bits", k, "columns", probes, "F", f, "collision", w[0])


if __name__ == "__main__":
    check()
