"""Run python3 -B artifacts/h-geometry/suffix.py for finite checks only.

One probe pattern and a small family of two-cut tables. The dimensions do
not test the asymptotic probe cutoff or force a violation of the peak bound.
"""

from itertools import combinations, product


def potential():
    # Numerators of the means over x. Count repeated subset sums separately.
    points = range(8)
    for subset in range(256):
        def phi(shifts):
            return sum(2 ** sum(subset >> (x ^ s) & 1 for s in shifts) for x in points)

        for shifts in [[0]] + [[0, g] for g in points]:
            assert sum(phi(shifts + [s ^ h for s in shifts]) for h in points) == phi(shifts)**2
    print("potential identity: 256 sets, 8 first generators, 8 second generators")


def dot(y, x):
    return (y & x).bit_count() & 1


def bits(xs):
    return sum(1 << x for x in xs)


def score(negative, size, active, q):
    # Weights q + 1_support, i.e. scale the perturbed input by q.
    total = size - 2 * negative.bit_count()
    restricted = active.bit_count() - 2 * (negative & active).bit_count()
    return q * total + restricted


def check():
    d, P, Z, R = 512, 4, 4, 32
    C = range(28, 32)
    points = range(d)

    # Y y = y xor (y >> 1). Physical columns use its transpose.
    def split(i):
        return i % P, i // P % Z, i // (P * Z)

    rows = [split(y ^ (y >> 1)) for y in points]
    cols = {i ^ ((i << 1) % d): split(i) for i in points}
    assert len(set(rows)) == len(cols) == d
    h = [0, 1, 2, 8]
    A = {rows.index((b, 0, h[b])) for b in range(P)}
    fiber = {y for y, (b, v, w) in enumerate(rows) if (b, v) == (3, 1)}
    u = rows.index((3, 1, 0))
    J = {x for x, (a, z, l) in cols.items() if a == 0 and l == z}
    T = {x for x, (a, z, l) in cols.items() if a == 1 and l == 31}
    assert 0 in A & J and A.isdisjoint(fiber) and len(fiber) == R
    S0 = {x for x, (a, z, l) in cols.items() if a == 0 and l % 4 == 0}
    H = {x for x, (a, z, l) in cols.items() if z % 2 == 0}
    S = H ^ S0
    assert len(S0) == d // (4 * P) and len(S) == d // 2
    assert [sum(cols[x][2] == t for x in S0) for t in C] == [4, 0, 0, 0]

    # Build inverse permutations. Move every probe tail 31 to 5, fixing z.
    inv = [list(range(R)) for _ in range(Z)]
    for perm in inv:
        perm[5], perm[31] = 31, 5
    # In the final slice, use fresh labels of the required activity parity.
    free = set(range(R)) - set(C) - {5, Z - 1}
    for t in C:
        need = 1 ^ (sum(perm[t] % 4 == 0 for perm in inv[:-1]) % 2)
        l = min(i for i in free if (i % 4 == 0) == need)
        free.remove(l)
        inv[-1][t], inv[-1][l] = inv[-1][l], inv[-1][t]
    hidden = {x: (a, z, inv[z].index(l)) for x, (a, z, l) in cols.items()}
    assert len(set(hidden.values())) == d and hidden[0] == (0, 0, 0)
    assert all(hidden[x] == cols[x] for x in J)
    assert all(hidden[x][2] not in C for x in J | T)
    groups = [bits(x for x in points if hidden[x][2] == t) for t in C]

    base = []
    for y, (b, v, w) in enumerate(rows):
        row = 0
        for x, (a, z, t) in hidden.items():
            bit = dot(y, x) ^ dot(w ^ h[b], cols[x][2] ^ t)
            cut = dot(h[b], inv[z][t] ^ t)
            assert bit == dot(b, a) ^ dot(v, z) ^ dot(w, t) ^ cut
            row |= bit << x
        base.append(row)

    # The second cut depends only on (b,v) and t.
    family = []
    for e in range(1 << len(C)):
        flip = sum(group for j, group in enumerate(groups) if e >> j & 1)
        table = [row ^ (flip if y in fiber else 0) for y, row in enumerate(base)]
        assert all((r ^ s).bit_count() == d // 2 for r, s in combinations(table, 2))
        assert all(table[y] >> x & 1 == dot(y, x)
                   for y in points for x in (points if y in A else J))
        assert all((table[y] ^ base[y]) & bits(T) == 0 for y in fiber)
        family.append(table[u])
    assert any(base[u] >> x & 1 != dot(u, x) for x in T)
    print("order", d, "Hadamard completions", len(family), "common probes", len(fiber) * len(T))

    for name, support, q in [("sparse", S0, 0), ("half", S, 0), ("perturbed", S, 4)]:
        active = bits(support)
        counts = [(g & active).bit_count() for g in groups]
        assert all(c % 2 for c in counts)
        # Relabel active positions first in each group. Enumerate every
        # local sign pattern. Each independent flip adds twice its magnitude.
        for g, count in zip(groups, counts):
            local = (1 << count) - 1
            size = g.bit_count()
            assert size == d // R
            assert min(abs(score(m, size, local, q)) for m in range(1 << size)) == 1
        widths = []
        for mask in (0, bits(range(0, d, 3)), bits(x for x in points if x.bit_count() == 4)):
            scores = [score(r ^ mask, d, active, q) for r in family]
            widths.append(max(scores) - min(scores))
            terms = [score((base[u] ^ mask) & g, g.bit_count(), active & g, q) for g in groups]
            assert widths[-1] == 2 * sum(map(abs, terms))
        assert min(widths) >= 2 * len(C)
        print(name, "counts", counts, "sample widths", widths, "divisor", q or 1)


if __name__ == "__main__":
    potential()
    check()
