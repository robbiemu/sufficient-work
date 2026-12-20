"""Check the two-axis separation family at its first three sizes."""


def rank(rows):
    pivots = {}
    for v in rows:
        while v:
            a = v.bit_length()
            if a in pivots:
                v ^= pivots[a]
            else:
                pivots[a] = v
                break
    return len(pivots)


for k, t in [(6, 0), (8, 1), (10, 2)]:
    d = 1 << k
    X = {4 + 16 + i for i in range(4)}
    F = {16 + 32 + 4 * i for i in range(4)}
    R = {i for i in range(d) if i & 12 == 12}
    D = {i for i in range(d) if i & 3 == 3}
    switches = [(X, D), (R, F)]
    for h in range(1, 1 << t):
        Xh = {
            8 + (h << (6 + t)) + (a << 6) + b for a in range(1 << t) for b in range(4)
        }
        Dh = {i for i in range(d) if i & 3 == 2 and (i >> 6) & ((1 << t) - 1) == h}
        switches.append((Xh, Dh))
    assert all(len(C) * len(S) == d for S, C in switches)
    original = [
        sum(1 << j for j in range(d) if (i & j).bit_count() % 2) for i in range(d)
    ]
    table = original[:]
    for S, C in switches:
        flip = sum(1 << j for j in C)
        for i in S:
            table[i] ^= flip
    assert all(
        (table[i] ^ table[j]).bit_count() == d // 2 for i in range(d) for j in range(i)
    )
    cols = [sum(1 << i for i in range(d) if (table[i] >> j) & 1) for j in range(d)]
    axes = [0] + [1 << i for i in range(k)]
    assert all(original[i] == table[i] == cols[i] for i in axes)
    stabilizers = []
    for side in (table, cols):
        labels = set(side)
        stabilizers.append(sum(all((w ^ v) in labels for w in labels) for v in labels))
    assert stabilizers == [4, 4]
    assert rank(table) == k + 2 + ((1 << t) - 1)
    print(
        "k,t,d",
        k,
        t,
        d,
        "rank",
        rank(table),
        "stabilizers",
        stabilizers,
        "exceptions",
        len(set.union(*(S for S, C in switches if C != F))),
        len(F),
    )
