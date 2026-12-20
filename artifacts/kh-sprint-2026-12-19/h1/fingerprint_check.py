"""Exact small checks for fingerprint.md. Run with python3 -B fingerprint_check.py.

The replay uses integer bit labels and Python dictionaries for convenience.
The charged algorithm can use deterministic binary tries for all lookups.
"""

from collections import Counter
from random import Random

from hidden_check import Layer, dot


def span(vectors):
    values = [0]
    for v in vectors:
        values += [v ^ x for x in values]
    return values


def align(a, left, right):
    # Store a decomposition into left and right pieces at each pivot.
    pivots = {}
    common = []
    for side, basis in enumerate((left, right)):
        for v in basis:
            row, part = v, v if not side else 0
            while row:
                pos = row.bit_length() - 1
                if pos not in pivots:
                    pivots[pos] = (row, part)
                    break
                c, d = pivots[pos]
                row ^= c
                part ^= d
            if not row:
                assert side == 1 and part
                common.append(part)
    remainder, contribution = a, 0
    for pos in sorted(pivots, reverse=True):
        if remainder & (1 << pos):
            c, d = pivots[pos]
            remainder ^= c
            contribution ^= d
    return common, remainder, contribution


def canonical(items, w):
    assert items
    if w == 0:
        assert set(items) == {0}
        return (0,), 0, []
    b = 1 << (w - 1)
    sub = []
    for first in (0, b):
        child = [x ^ first for x in items if x & b == first]
        if child:
            sub.append((*canonical(child, w - 1), first))
    if len(sub) == 1:
        normal, a, basis, first = sub[0]
        return normal, a ^ first, basis
    sub.sort(key=lambda v: v[0])
    (c0, a0, k0, first), (c1, a1, k1, _) = sub
    common, r, left = align(a0 ^ a1, k0, k1)
    if c0 == c1:
        common.append(b ^ a0 ^ a1)
    normal = c0 + tuple(sorted(x ^ r ^ b for x in c1))
    return normal, a0 ^ left ^ first, common


def check_stabilizers():
    count = 0
    for mask in range(1, 256):
        items = {i for i in range(8) if mask >> i & 1}
        shifts = {g for g in range(8) if {x ^ g for x in items} == items}
        normal, _, _ = canonical(items, 3)
        for h in range(8):
            moved = {x ^ h for x in items}
            name, a, basis = canonical(moved, 3)
            assert name == normal == tuple(sorted(x ^ a for x in moved))
            assert set(span(basis)) == shifts
            count += 1
    print(f"set+translation cases={count}")


def refine(basis, permute, read, i, j):
    group = span(basis)
    positive = [z for z, x in enumerate(group) if read(permute(x, i), j) == read(permute(x, 0), j)]
    assert 0 < len(positive) < len(group)
    _, _, keep = canonical(positive, len(basis))
    assert len(keep) < len(basis)
    return [group[z] for z in keep]


def witness():
    def read(i, j):
        return dot(i, j) ^ int(i & 3 == 3 and j & 12 == 12)

    assert all(read(i, j) == dot(i, j) for i in range(16) for j in (0, 1, 2, 4, 8))
    assert read(1 ^ 2, 12) != read(2, 12) ^ read(1, 12)
    group = [1, 2, 4, 8]
    for i in (2, 1):
        group = refine(group, int.__xor__, read, i, 12)
    assert set(span(group)) == {0, 4, 8, 12}
    assert all(
        read(i ^ g, j) == read(i, j) ^ read(g, j)
        for g in span(group)
        for i in range(16)
        for j in range(16)
    )
    print("forced basis-column example G=16 -> 8 -> 4")


def recover(n, source, rng, can_flip=True):
    width = 6 + 4 * (n.bit_length() - 1) + 8  # delta = 1/256
    stats = Counter()

    def seek(rows, cols, flipped):
        size = len(rows)

        def raw(i, j):
            stats["reads"] += 1
            if flipped:
                return source(cols[j], rows[i])
            return source(rows[i], cols[j])

        anchors = [raw(i, 0) for i in range(size)]
        top = [raw(0, j) ^ anchors[0] for j in range(size)]

        def read(i, j):
            return raw(i, j) ^ anchors[i] ^ top[j]

        sampled = [rng.randrange(size) for _ in range(width)]
        labels = [sum(read(i, j) << k for k, j in enumerate(sampled)) for i in range(size)]
        positions = {v: i for i, v in enumerate(labels)}
        assert labels[0] == 0 and len(positions) == size

        def permute(g, i):
            return positions[g ^ labels[i]]

        _, _, basis = canonical(labels, width)
        while basis:
            failed = False
            for g in basis:
                for _ in range(size * width):
                    i, j = rng.randrange(size), rng.randrange(size)
                    if read(permute(g, i), j) != read(i, j) ^ read(permute(g, 0), j):
                        basis = refine(basis, permute, read, i, j)
                        stats["cuts"] += 1
                        failed = True
                        break
                if failed:
                    break
            if failed:
                continue
            g = basis[0]
            pairs = [(i, permute(g, i)) for i in range(size) if i < permute(g, i)]
            vector = [read(permute(g, 0), j) for j in range(size)]
            assert len(pairs) == sum(vector) == size // 2
            return pairs, vector, anchors
        return None

    def build(rows, cols, flipped):
        size = len(rows)
        if size == 1:
            stats["reads"] += 1
            z = source(cols[0], rows[0]) if flipped else source(rows[0], cols[0])
            return lambda i, j: z
        split = seek(rows, cols, flipped)
        swap = split is None
        if swap:
            assert can_flip
            stats["transposed"] += 1
            rows, cols, flipped = cols, rows, not flipped
            split = seek(rows, cols, flipped)
            assert split
        stats["splits"] += 1
        pairs, vector, anchors = split
        rep = [rows[i] for i, _ in pairs]
        children, lookup = [], {}
        for bit in (0, 1):
            part = [j for j, z in enumerate(vector) if z == bit]
            lookup.update({j: (bit, k) for k, j in enumerate(part)})
            children.append(build(rep, [cols[j] for j in part], flipped))
        partners = {}
        for k, (i, t) in enumerate(pairs):
            partners[i] = k, 0, 0
            partners[t] = k, anchors[i] ^ anchors[t], 1

        def evaluate(i, j):
            if swap:
                i, j = j, i
            bit, local = lookup[j]
            k, sign, other = partners[i]
            return children[bit](k, local) ^ sign ^ (other & bit)

        return evaluate

    root = build(list(range(n)), list(range(n)), False)
    assert stats["splits"] == n - 1
    assert stats["reads"] <= 24 * n * width**4
    # Separate exhaustive post-test, excluded from the oracle accounting above.
    assert all(root(i, j) == source(i, j) for i in range(n) for j in range(n))
    stats["checked"] = n * n
    stats["cases"] = 1
    return stats


def random_matrix(n, rng, can_flip):
    if n == 1:
        return [[rng.randrange(2)]]
    a, b = (random_matrix(n // 2, rng, can_flip) for _ in range(2))
    matrix = []
    for i in range(n // 2):
        for e in (0, 1):
            rowbit = rng.randrange(2)
            matrix.append([v ^ rowbit for v in a[i]] + [v ^ e ^ rowbit for v in b[i]])
    columns = list(range(n))
    rng.shuffle(columns)
    rng.shuffle(matrix)
    signs = [rng.randrange(2) for _ in columns]
    matrix = [[row[j] ^ signs[j] for j in columns] for row in matrix]
    return list(zip(*matrix)) if can_flip and rng.randrange(2) else matrix


def test_hierarchy():
    rng = Random(20261219)
    total = Counter()
    for can_flip in (False, True):
        for n in (1, 2, 4, 8, 16, 32, 64):
            for _ in range(2):
                matrix = random_matrix(n, rng, can_flip)
                total.update(recover(n, lambda i, j: matrix[i][j], rng, can_flip))
    assert total["transposed"]
    print("random signed permutations and mixed axes", dict(total))

    # Hide column order in the reduced-fanout two-batch fixture of tree_check.py.
    n, h = 256, 32
    first = [(i, (17 * i + 5) % n) for i in range(128)]
    outer = Layer(4, h, first)
    seed = 1 + sum((k + 1) * outer.loc(*pair)[0] for k, pair in enumerate(first))
    second = [
        outer.lift((13 * i + seed) % h, (17 * i + seed) % h, b=(i + seed) % 4, d=i % 2)
        for i in range(16)
    ]
    inner = Layer(4, 4, [outer.loc(*addr)[1] for addr in second])
    order = list(range(n))
    rng.shuffle(order)

    def middle(i, j):
        return inner.entry(i, j, lambda u, v: dot(u, v) ^ int(v < 2))

    data = [[outer.entry(i, j, middle) for j in order] for i in range(n)]
    stats = recover(n, lambda i, j: data[i][j], rng, False)
    print("hidden order-256 fixture", dict(stats))

    # Seeded stress case in which all sampled root columns miss a switch.
    # The conditioning is deliberately adversarial and is not an error estimate.
    seed = 0
    while True:
        probe = Random(seed)
        initial = [probe.randrange(256) for _ in range(46)]
        if all(j & 240 != 240 for j in initial):
            break
        seed += 1
    stats = recover(
        256, lambda i, j: dot(i, j) ^ int(i & 15 == 15 and j & 240 == 240), Random(seed), False
    )
    assert stats["cuts"] > 0
    print(f"switched Walsh initial projection misses rectangle seed={seed}", dict(stats))


if __name__ == "__main__":
    check_stabilizers()
    witness()
    test_hierarchy()
