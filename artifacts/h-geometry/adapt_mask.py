"""Run python3 -B artifacts/h-geometry/adapt_mask.py.

One fixed probe pattern with independent hidden swaps. All sums use raw signs.
This fixture does not simulate an adaptive adversary.
"""

from hashlib import sha256
from math import log, sqrt


def dot(a, b):
    return (a & b).bit_count() & 1


def check():
    B, t = 512, 64
    S = range(8)
    u, v = 9, 7
    probes = (0, 1, 11, 3)
    units = [1 << i for i in range(6)]
    assert {u, u ^ v}.isdisjoint([0] + units)

    # D has columns 1,2,3,1,2,3 and h(a,b) = ab.
    left, right, w = 45, 54, 36
    assert w == left & right and not dot(left, v) and not dot(right, v) and dot(w, v)
    E = {0}
    for r in (left, right, w):
        E |= {x ^ r for x in E}
    assert len(E) == 8 and E.intersection(S) == {0}
    z = [min(x ^ e for e in E) for x in range(t)]
    assert [z[x] for x in probes] == [0, 1, 2, 3]

    def walsh(y):
        return sum(dot(y, x) << x for x in range(t))

    def block(kind):
        f = [dot(v, x) for x in S]
        for x in probes:
            f[z[x]] = dot(v, x)
        f[5] ^= kind
        if sum(f[x] ^ dot(v, x) for x in S) % 2 == 0:
            f[7] ^= 1
        assert f[0] == 0
        flip = sum(f[z[x]] << x for x in range(t))
        rows = [walsh(y) ^ (flip if dot(y, w) ^ (dot(y, left) & dot(y, right)) else 0)
                for y in range(t)]
        diff = rows[u] ^ rows[u ^ v]
        assert diff == walsh(v) ^ flip
        assert all(diff >> x & 1 == 0 for x in probes)
        assert (diff & 255).bit_count() % 2 == 1
        swapped = rows.copy()
        swapped[u], swapped[u ^ v] = rows[u ^ v], rows[u]
        for table in (rows, swapped):
            assert table[0] == 0 and all(r & 1 == 0 for r in table)
            assert all(table[e] == walsh(e) for e in units)
            assert all((table[y] ^ table[j]).bit_count() == t // 2
                       for y in range(t) for j in range(y))
        return rows

    def score(row, mask):
        return len(S) - 2 * ((row ^ mask) & 255).bit_count()

    # At (0,u) the Walsh_B factor is +1. Independent swaps add local ranges.
    blocks = [block(kind) for kind in range(2)]
    gaps = [min(abs(score(rows[u], m) - score(rows[u ^ v], m)) for m in range(256))
            for rows in blocks]
    assert gaps == [2, 2]
    width = sum(gaps[b & 1] for b in range(B))
    bound = sqrt(2 * log(4 * B * t) * B * len(S))
    assert width == 2 * B and width > 2 * bound

    # Explicit mask constant on each copy of S. The unswapped transform
    # factors over the high eight block bits and the remaining coordinates.
    signs = [(-1)**dot(i & 15, i >> 4) for i in range(256)]
    high = max(abs(sum((-1)**dot(a, i) * s for i, s in enumerate(signs)))
               for a in range(256))
    low = max(abs(score(r, 0) + s * score(q, 0))
              for r, q in zip(*blocks) for s in (-1, 1))
    assert high * low <= bound

    totals = [0, 0]
    digest = sha256()
    for b in range(B):
        rows = blocks[b & 1]
        values = [signs[b >> 1] * score(rows[y], 0) for y in (u, u ^ v)]
        for j, extreme in enumerate((min, max)):
            totals[j] += extreme(values)
            digest.update(bytes([values.index(extreme(values))]))
    assert totals == [-B, B]
    print("B", B, "t", t, "S", list(S), "probes", probes, "swap", (u, u ^ v))
    print("minimum gaps", gaps, "range at least", width, "bound", round(bound, 6))
    print("unswapped peak", high * low, "extrema", totals)
    print("min/max swap bits interleaved, one byte each, sha256", digest.hexdigest())


if __name__ == "__main__":
    check()
