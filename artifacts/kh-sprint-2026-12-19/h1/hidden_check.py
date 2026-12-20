"""Exact small checks for hidden.md. Run with python3 -B hidden_check.py."""

from itertools import combinations


def dot(x, y):
    return (x & y).bit_count() & 1


def support(p, h, child):
    n = 2 * p * h
    assert len(child) == h // 2
    out = {2 * (c * h + j) for c in range(p // 2) for j in child}
    assert len(out) == n // 8
    out.update(range(n // 2, 7 * n // 8))
    return out


class Layer:
    def __init__(self, p, h, queries):
        n = 2 * p * h
        self.n, self.p, self.h = n, p, h
        counts = [0] * p
        for i, j in queries:
            counts[j // (2 * h)] += 1
        self.c = min(range(p // 2), key=counts.__getitem__)
        assert counts[self.c] <= n // 4
        seen = {0} | {i for i, j in queries if j // (2 * h) == self.c}
        self.order = sorted(seen) + sorted(set(range(n)) - seen)
        self.index = [None] * n
        for k, i in enumerate(self.order):
            self.index[i] = k
        assert self.order[0] == 0
        assert all(self.loc(i, j)[1] is None for i, j in queries)

    def loc(self, i, j):
        w, ab = divmod(self.index[i], self.h * self.p)
        a, b = divmod(ab, self.p)
        c, jd = divmod(j, 2 * self.h)
        z, d = divmod(jd, 2)
        ans = dot(b, c)
        if c != self.c:
            return ans ^ dot(w * self.h + a, jd), None
        if w == 0:
            return ans ^ dot(a, z), None
        return ans ^ d, (a, z)

    def lift(self, i, j, b=0, d=0):
        return self.order[self.n // 2 + i * self.p + b], 2 * (self.c * self.h + j) + d

    def entry(self, i, j, child):
        fixed, addr = self.loc(i, j)
        return fixed if addr is None else fixed ^ child(*addr)


def rows(n, entry):
    return [sum(entry(i, j) << j for j in range(n)) for i in range(n)]


def check_tree(matrix):
    """Recognize fixed high-bit splits, independent row permutations and signs."""
    n = len(matrix)
    if n == 1:
        assert matrix[0] in (0, 1)
        return
    m = n // 2
    mask = (1 << m) - 1
    grouped = {}
    for row in matrix:
        if row & 1:
            row ^= (1 << n) - 1
        grouped.setdefault(row & mask, []).append(row >> m)
    assert len(grouped) == m
    assert all(len(v) == 2 and (v[0] ^ v[1]) == mask for v in grouped.values())
    check_tree(list(grouped))
    check_tree([v[0] for v in grouped.values()])


def two_batches(n, p, p_child, count1, count2, full):
    h = n // (2 * p)
    assert h == 8 * p_child
    leaf = {0, 1}
    inner = support(p_child, 4, leaf)
    active = support(p, h, inner)
    assert len(active) == n // 2
    first = [(i % n, (17 * i + 5) % n) for i in range(count1)]
    parent = Layer(p, h, first)
    reply1 = [parent.loc(i, j)[0] for i, j in first]
    seed = 1 + sum((k + 1) * v for k, v in enumerate(reply1))
    # Use the first replies and the deterministic public adversary to address
    # the surviving block deliberately. Both signs of the paired columns occur.
    second = [
        parent.lift((13 * i + seed) % h, (17 * i + seed) % h, b=(i + seed) % p, d=i % 2)
        for i in range(count2)
    ]
    projected = [parent.loc(i, j)[1] for i, j in second]
    child = Layer(p_child, 4, projected)
    reply2 = [parent.loc(i, j)[0] ^ child.loc(*addr)[0] for (i, j), addr in zip(second, projected)]
    target = parent.lift(child.lift(0, 0)[0], 0)[0]
    vectors = []
    for flags in range(4):

        def terminal(i, j):
            return dot(i, j) ^ ((flags >> j) & 1)

        def middle(i, j):
            return child.entry(i, j, terminal)

        def root(i, j):
            return parent.entry(i, j, middle)

        assert [root(i, j) for i, j in first] == reply1
        assert [root(i, j) for i, j in second] == reply2
        assert all(root(0, j) == 0 for j in range(n))
        vectors.append({j for j in active if root(target, j)})
        if full:
            matrix = rows(n, root)
            assert all((x ^ y).bit_count() == n // 2 for x, y in combinations(matrix, 2))
            check_tree(matrix)
        elif flags == 3:
            # At the larger order check the local node by independent splits.
            size = 2 * h

            def special(i, j):
                z, d = divmod(j, 2)
                return dot(i, z) if i < h else d ^ middle(i - h, z)

            check_tree(rows(size, special))
    diff = [v ^ vectors[0] for v in vectors]
    assert list(map(len, diff)) == [0, 1, 1, 2] and diff[3] == diff[1] | diff[2]
    for s in range(16):
        mask = {j for j in active if dot(s, j)}
        assert max(abs(len(active) - 2 * len(v ^ mask)) for v in vectors) >= 2
    print(
        f"two batches n={n} q={count1}+{count2} full_matrix={full} "
        f"four completions target={target} active_changes={list(map(len, diff))}"
    )


def one_batch_failure():
    n, p, h = 1 << 14, 8, 1 << 10
    active = support(p, h, set(range(h // 2)))
    addresses = [(i, (73 * i + 5) % n) for i in range(n)]
    layer = Layer(p, h, addresses)
    replies = [layer.loc(i, j)[0] for i, j in addresses]
    s = 1 + sum((k + 1) * v for k, v in enumerate(replies))
    target = layer.lift(0, 0)[0]
    other = sum(
        1 - 2 * (dot(j, s) ^ layer.loc(target, j)[0])
        for j in active
        if layer.loc(target, j)[1] is None
    )
    flips = [dot(layer.lift(0, j)[1], s) ^ int(other < 0) if j < h // 2 else 0 for j in range(h)]

    def leaf(i, j):
        return dot(i, j) ^ flips[j]

    assert [layer.entry(i, j, leaf) for i, j in addresses] == replies
    assert all(layer.entry(0, j, leaf) == 0 for j in range(n))
    value = sum(1 - 2 * (dot(j, s) ^ layer.entry(target, j, leaf)) for j in active)
    assert abs(value) == abs(other) + h // 2
    assert value * value >= n * 16  # log(4n) = 16 log 2 < 16.
    print(f"one batch n={n} q={n} controlled={h // 2} abs_sum={abs(value)}")


def sizes():
    for r in range(1, 9):
        for ell in range(6):
            k = 2 * (4 + ell) * (2**r - 1) + 24
            n = 1 << k
            budget = n << ell
            order = n
            for i in range(r):
                L = budget // order
                assert order * L == budget
                order //= 16 * L
                assert order == n // ((16 << ell) ** (2 ** (i + 1) - 1))
            assert (order // 2) ** 2 > n * (k + 2)
    print("48 exact size recurrences and strict thresholds")


if __name__ == "__main__":
    two_batches(256, 4, 4, 128, 16, True)  # Small example with reduced fan-outs.
    two_batches(16384, 8, 128, 8192, 8192, False)  # Exactly L=1 and full Q.
    one_batch_failure()
    sizes()
