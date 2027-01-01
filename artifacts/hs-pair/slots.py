"""Small exact scalar replay of hidden-slot recovery. A bit e denotes (-1)^e."""
from itertools import combinations, product
from random import Random

K, Z, X, B = range(8), range(4), range(32), range(2)
units = [1, 2, 4, 8, 16]
monomials = [r for r in X if r.bit_count() <= 3]
columns = list(product(B, X, K))


def dot(x, y):
    return (x & y).bit_count() & 1


def mul(a, j):  # GF(8) modulo t^3+t+1. phi takes low two bits, tau the high bit.
    out = 0
    while a:
        if a & 1:
            out ^= j
        a >>= 1
        j = (j << 1) ^ (11 if j & 4 else 0)
    return out


def shift(j, i):
    return i * (mul(j, mul(j, j)) & 3)


def fixture(seed):
    rng, private = Random(seed), {}
    for j in K:
        # j=0,1 reflect opposite types. j=2,3 force collisions with slope 1.
        # j=4,5 have identical switch rules, respectively visible and invisible
        # at u=0. j=6 shifts within V. j=7 has no switch.
        V = range(16) if j == 6 else Z
        if j in (2, 3):
            V = [v for v in X if not dot(v, 7) and (j != 3 or v < 8)]
        h = rng.choice(X)
        high = (2, 2, 1, 3, 4, 0, 2, 1)[j]
        support = rng.sample(Z, high) + rng.sample(range(4, 32), len(V) - high)
        freq = dict(zip(support, [h ^ v for v in V]))
        rest = [f for f in X if f not in freq.values()]
        rng.shuffle(rest)
        freq.update((w, rest.pop()) for w in X if w not in support)
        signs = [rng.choice(B) for w in X]
        if j < 2:
            for k, w in enumerate(support):
                signs[w] = k & 1
        for i, x in product(B, X):
            change = (i == j and not (x & 3), i == j and not (x & 3),
                      x in (1, 6), x & 7 in (1, 6), x & 3 == 3, x & 3 == 3,
                      dot(x, 1) ^ (x & 6 == 6), False)[j]
            private[j, i, x] = tuple(signs[w] ^ dot(freq[w], x) ^
                                     (change and w in support) for w in X)
    slots = {(b, x): rng.sample(K, len(K)) for b, x in product(B, X)}
    truth = {c: slots[c[:2]][c[2]] for c in columns}

    def entry(c, a, i, y):  # y=4u+z
        b, x, j = c[0], c[1], truth[c]
        v = mul(a, j)
        return (v >> 2) ^ (i & b) ^ private[j, i, x][y ^ (v & 3) ^ shift(j, i)]

    rows = [sum(entry(c, a, i, y) << k for k, c in enumerate(columns))
            for a, i, y in product(K, B, X)]
    assert all((u ^ v).bit_count() == 256 for u, v in combinations(rows, 2))
    return truth, private, entry


def count(equations, size):
    """Number of assignments satisfying binary equations with RHS in bit zero."""
    pivots = {}
    for row in equations:
        while row:
            p = row.bit_length() - 1
            if p == 0:
                return 0
            if p not in pivots:
                pivots[p] = row
                break
            row ^= pivots[p]
    return 1 << (size - len(pivots))


def separate(sign, hat, switch):
    rows, data = list(product(K, Z)), {}
    for j, a, z in product(K, K, Z):
        v = mul(a, j)
        w = z ^ (v & 3)
        f = hat[j, 0][w]
        nuisance = [switch[j][w]] if j in switch else [f & r == r for r in monomials]
        data[j, a, z] = ((v >> 2) ^ sign[j, 0][w],
                         f | sum(bit << (5 + k) for k, bit in enumerate(nuisance)))
    widths = [5 + (1 if j in switch else len(monomials)) for j in K]
    systems = []
    for j, k in combinations(K, 2):
        equations = {}
        for a, z in rows:
            u, p = data[j, a, z]
            v, q = data[k, a, z]
            equations[a, z] = (u ^ v) | (p << 1) | (q << (1 + widths[j]))
        systems.append((equations, widths[j] + widths[k]))

    def unseen(panel):
        return sum(count((eq[r] for r in panel), size) for eq, size in systems)

    chosen, left = [], unseen([])
    while left:
        new, row = min((unseen(chosen + [r]), r) for r in rows)
        assert new * 2 <= left
        chosen.append(row)
        left = new
    return chosen


def solve(read):
    def identify(c):
        j, = [h for h in K if len({read(c, a, 0, mul(a, h) & 3) ^
                                   (mul(a, h) >> 2) for a in K}) == 1]
        return j

    def full(c, j, i):
        return tuple(read(c, 0, i, w ^ shift(j, i)) for w in X)

    def locate(x):
        return {identify((0, x, k)): (0, x, k) for k in K}

    anchors = {x: locate(x) for x in [0] + units}
    sign, hat, switch = {}, {}, {}
    for j, i in product(K, B):
        sign[j, i] = full(anchors[0][j], j, i)
        samples = {x: full(anchors[x][j], j, i) for x in units}
        hat[j, i] = [sum(x * (sign[j, i][w] ^ samples[x][w]) for x in units) for w in X]

    def predict(j, i, w, x):
        return sign[j, i][w] ^ dot(hat[j, i][w], x)

    def residual(c, j, i):
        values = full(c, j, i)
        return [values[w] ^ predict(j, i, w, c[1]) for w in X]

    collisions = []
    for j in K:
        if sign[j, 0] != sign[j, 1]:
            switch[j] = [a ^ b for a, b in zip(sign[j, 0], sign[j, 1])]
        elif len(set(f := hat[j, 0])) != len(X):
            missing = sorted(set(X) - set(f))
            duplicate = next(v for v in f if f.count(v) == 2)
            x = next(x for x in X if dot(x, duplicate ^ missing[0]) and
                     all(not dot(x, v ^ missing[0]) for v in missing))
            switch[j] = residual(locate(x)[j], j, 0)
            collisions.append((j, x))

    panel = separate(sign, hat, switch)
    updates, found = [], {}
    for b, x in product(B, X):
        lookup = {}

        def insert(j, corrected):
            code = []
            for a, z in panel:
                v = mul(a, j)
                w = z ^ (v & 3)
                flip = switch[j][w] if corrected else 0
                code.append((v >> 2) ^ predict(j, 0, w, x) ^ flip)
            owner = lookup.setdefault(tuple(code), j)
            assert owner == j

        for j in K:
            insert(j, False)
            if j in switch:
                insert(j, True)
        for k in K:
            c = b, x, k
            seen = tuple(read(c, a, 0, z) for a, z in panel)
            if seen not in lookup:
                j = identify(c)
                assert j not in switch
                switch[j] = residual(c, j, 0)
                updates.append((j, x))
                insert(j, True)
            found[c] = lookup[seen]

    def complete():  # Optional pass even for switches invisible to the panel.
        result = {}
        slot = {(j, c[1]): c for c, j in found.items() if not c[0]}
        for j in K:
            probes = ([switch[j].index(1)] if j in switch else
                      [w for w in X if hat[j, 0][w] in monomials])
            for i, x in product(B, X):
                c = slot[j, x]
                changed = any(read(c, 0, i, w ^ shift(j, i)) != predict(j, i, w, x)
                              for w in probes)
                if changed and j not in switch:
                    switch[j] = residual(c, j, i)
                    probes = [switch[j].index(1)]
                result[j, i, x] = tuple(predict(j, i, w, x) ^ (changed and switch[j][w])
                                        for w in X)
        return result
    return found, collisions, panel, updates, complete


def replay(seed):
    (truth, private, entry), calls = fixture(seed), []

    def read(*args):
        calls.append(args)
        return entry(*args)

    found, collisions, panel, updates, complete = solve(read)
    assert found == truth
    assert [j for j, x in collisions] == [2, 3]
    assert sorted(j for j, x in updates) == [4, 6]
    print(seed, len(found), collisions, panel, updates, len(calls), len(set(calls)))
    completed = complete()
    assert completed == private
    print("including all private tables", len(calls), len(set(calls)))


for seed in range(4):
    replay(seed)
