"""Small exact checks for tree_sparse.md and types.md, standard library only.

The representative batch and live-cell calculation use a supplied reference.
There is no efficient implementation of the exhaustive reference search here.
"""

from itertools import combinations, permutations
from random import Random


def dot(x, y):
    return (x & y).bit_count() & 1


def matrix(perm, root):
    """Encode row states by universal labels. Right-child labels can permute."""

    def row(j, s, state, sign):
        if s == 1:
            return [sign]
        h = s // 2
        e, u = divmod(state, h)
        return row(j, h, u, sign) + row(j + h, h, perm[j, s][u], sign ^ e)

    return [row(0, len(root), label, bit) for label, bit in root]


def positions(j, s):
    return [j] + [j + 2**u for u in range(s.bit_length() - 1)]


def label(read, i, j, s):
    anchor = read(i, j)
    return sum((read(i, z) ^ anchor) << u for u, z in enumerate(positions(j, s)[1:]))


def representatives(B):
    def ref(i, j):
        return B[i][j]

    n = len(B)
    todo = [(0, n, list(range(n)))]
    plan = []
    paths = [set() for i in range(n)]
    while todo:
        j, s, rows = todo.pop()
        h = s // 2
        children = [[], []]
        observed = set()
        for i in rows:
            assert s not in paths[i]
            paths[i].add(s)
            state = label(ref, i, j, s)
            observed.add(state)
            children[state // h].append(i)
            plan.append((i, j, s))
        assert len(observed) == s
        if h > 1:
            todo.extend((j + b * h, h, rows) for b, rows in enumerate(children))
    assert all(len(v) == n.bit_length() - 1 for v in paths)
    return plan


def check(A, B):
    n = len(A)
    k = n.bit_length() - 1
    plan = representatives(B)
    addresses = {
        (i, z)
        for i, j, s in plan
        for z in positions(j, s) + positions(j, s // 2) + positions(j + s // 2, s // 2)
    }
    assert len(addresses) <= 3 * (k + 1) * n * k
    answers = {(i, j): A[i][j] for i, j in addresses}

    def read(i, j):
        return answers[i, j]

    transitions = {}
    for i, j, s in plan:
        h = s // 2
        key = j, s, label(read, i, j, s)
        value = label(read, i, j, h), label(read, i, j + h, h)
        assert transitions.setdefault(key, value) == value
    missing = n * k - len(transitions)
    dist = sum(a != b for x, y in zip(A, B) for a, b in zip(x, y))
    assert missing * n <= 8 * k * k * dist
    live = 0
    for i in range(n):
        top = label(read, i, 0, n)
        for col in range(n):
            z, j, s, bit = top, 0, n, read(i, 0)
            while s > 1:
                step = transitions.get((j, s, z))
                if step is None:
                    live += 1
                    break
                s //= 2
                right = int(col >= j + s)
                bit ^= right * (z // s)
                j += right * s
                z = step[right]
            else:
                assert bit == A[i][col]
    assert live <= n * missing
    return missing, live


def samples():
    small = [
        matrix({(0, 4): b, (0, 2): [0], (2, 2): [0]}, [(z, 0) for z in order])
        for order in permutations(range(4))
        for b in ([0, 1], [1, 0])
    ]
    assert len({tuple(map(tuple, a)) for a in small}) == 48
    assert all(check(a, b)[0] <= 4 for a in small for b in small)
    print("2,304 ordered pairs of normalized order-four matrices")
    rng = Random(20261219)
    counts = []
    for k in range(3, 8):
        n = 1 << k
        for case in range(4):
            p = {}
            for d in range(k):
                s = n >> d
                for j in range(0, n, s):
                    p[j, s] = rng.sample(range(s // 2), s // 2)
            root = [(z, rng.randrange(2)) for z in rng.sample(range(n), n)]
            a = matrix(p, root)
            assert check(a, a) == (0, 0)
            # Perturb a transition, a few physical labels or several levels.
            if case == 0:
                p[0, n][0], p[0, n][1] = p[0, n][1], p[0, n][0]
            elif case == 1:
                root[0], root[-1] = root[-1], root[0]
            elif case == 2:
                for values in p.values():
                    rng.shuffle(values)
            else:
                rng.shuffle(root)
            counts.append(check(a, matrix(p, root)))
    assert max(y for x, y in counts) > 0
    print(
        "40 representative batches through order 128, max missing/live",
        max(x for x, y in counts),
        max(y for x, y in counts),
    )


def types_case(n, full):
    M, D, L = 16, 2, 1
    G = 4 * D * D
    q = n // (M * G)
    assert G * M * q == n

    def type_of(x):
        e, u = divmod(x, n // 2)
        return (u >> e) & 1

    # Ordered pair of types is (low u bit, next u bit). Group by low G bits.
    def pos(x):
        e, u = divmod(x, n // 2)
        ba, g = divmod(u, G)
        b, a = divmod(ba, q)
        return e, u, b, g, a

    visits = [{2}, {4}]
    assert all(len(v) <= L for v in visits)
    free = {
        (g, c)
        for g in range(1, G)
        for c in range(1, M // 2)
        if c not in visits[g & 1] | visits[(g >> 1) & 1]
    }

    def entry(x, col, flips):
        e, u, b, g, a = pos(x)
        if col < n // 2:
            return dot(u, col)
        c, jv = divmod(col - n // 2, q * G)
        j, v = divmod(jv, G)
        return e ^ dot(b, c) ^ dot(a, j) ^ dot(g, v) ^ flips(g, c, j)

    def base(g, c, j):
        return 0

    def far(g, c, j):
        return int((g, c) in free)

    distance = len(free) * (n // G) * (n // M)
    assert distance >= n * n // 8
    for x in range(n):
        _, _, _, g, _ = pos(x)
        assert all((g, c) not in free for c in visits[type_of(x)])
    if full:
        a, b = [[[entry(x, j, flip) for j in range(n)] for x in range(n)] for flip in (base, far)]
        assert sum(x != y for s, t in zip(a, b) for x, y in zip(s, t)) == distance
        for x in range(n):
            for c in visits[type_of(x)]:
                start = n // 2 + c * q * G
                assert a[x][start : start + q * G] == b[x][start : start + q * G]
        for table in (a, b):
            packed = [sum(bit << i for i, bit in enumerate(row)) for row in table]
            assert all((u ^ v).bit_count() == n // 2 for u, v in combinations(packed, 2))
            assert not any(table[0])
            assert all(label(lambda i, j: table[i][j], x, 0, n) == x for x in range(n))
        print(f"row types n={n} full matrices distance={distance}")
    else:
        g0, c0 = min(free)
        target = g0

        def mask(j):
            return dot(j, 65535)

        active = [n // 2 + (c * q + j) * G for c in range(1, M // 2) for j in range(q)]
        fixed = sum(
            1 - 2 * (entry(target, col, base) ^ mask(col))
            for col in active
            if (col - n // 2) // (G * q) != c0
        )

        def signed(g, c, j):
            if (g, c) != (g0, c0):
                return 0
            col = n // 2 + (c * q + j) * G
            return entry(target, col, base) ^ mask(col) ^ int(fixed < 0)

        value = sum(1 - 2 * (entry(target, col, signed) ^ mask(col)) for col in active)
        assert abs(value) == q + abs(fixed)
        assert value * value > 2 * len(active) * 18 * 3 // 4  # log(4n)=18 log 2 < 18*3/4.
        print(f"row types n={n} controlled={q} abs_sum={abs(value)} distance={distance}")


if __name__ == "__main__":
    samples()
    types_case(512, True)
    types_case(65536, False)
