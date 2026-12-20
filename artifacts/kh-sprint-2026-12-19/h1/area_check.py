"""Small finite replay. Deliberately small parameters, separate dense oracle."""

from random import Random
from itertools import combinations
from collections import Counter

k, d, width = 10, 1024, 16


def bits(v):
    return sum(x << i for i, x in enumerate(v))


def bit(x, i):
    return (x >> i) & 1


def parity(x):
    return x.bit_count() & 1


def hadamard(a):
    h = 1
    while h < len(a):
        for j in range(0, len(a), 2 * h):
            for i in range(j, j + h):
                a[i], a[i + h] = a[i] + a[i + h], a[i] - a[i + h]
        h *= 2
    return max(map(abs, a))


def independent(L, row, p):
    a = [0] * (1 << p)
    for j, z in enumerate(L):
        a[z] += 1 - 2 * bit(row, j)
    return 2 * hadamard(a) < d


def mul(u, v):  # F_8 via X^3+X+1
    res = 0
    while v:
        if v & 1:
            res ^= u
        v >>= 1
        u = (u << 1) ^ (11 if u & 4 else 0)
    return u


def sample(p):
    if p < 6:
        return list(range(1 << p))
    out = []
    for a in range(8):
        for b in range(8):
            z = a + (b << 3)
            c = b
            for h in range(6, p):
                c = mul(c, a)
                z |= (c & 1) << h
            out.append(z)
    return out


def panel(row, col, used):
    def fresh():
        return (i for i in range(d) if i not in used)

    def choose(pairs):
        todo = [col(j) ^ col(b) ^ (-bit(anchor, j) ^ -bit(anchor, b)) for j, b in pairs]

        def score(i):
            return sum(bit(s, i) for s in todo)

        i = max(fresh(), key=score)
        assert 3 * score(i) >= len(pairs)
        used.add(i)
        row(i)
        return i, [p for p, s in zip(pairs, todo) if not bit(s, i)]

    a = next(fresh())
    used.add(a)
    anchor = row(a)
    L = [0] * d
    selected = [a]
    steps = []
    pairs_count = []
    for p in range(k):
        buckets = [[] for _ in range(1 << p)]
        for j, z in enumerate(L):
            buckets[z].append(j)
        candidates = []
        if d >> p >= width:
            S = next(b[:width] for b in buckets if len(b) >= width)
            pairs = list(combinations(S, 2))
            while pairs:
                i, pairs = choose(pairs)
                candidates.append(i)
        else:
            pairs = [tuple(buckets[z][:2]) for z in sample(p) if len(buckets[z]) >= 2]
            pairs_count.append(len(pairs))
            if not pairs:
                return None
            i, _ = choose(pairs)
            candidates.append(i)
        steps.append(len(candidates))
        chosen = next(
            (i for i in candidates if independent(L, row(i) ^ anchor, p)), None
        )
        if chosen is None:
            return None
        selected.append(chosen)
        nxt = row(chosen) ^ anchor
        for j in range(d):
            L[j] |= bit(nxt, j) << p
    return L, [bit(anchor, j) for j in range(d)], selected, steps, pairs_count


def decode(L, sign, probe):
    rep = {}
    for j, z in enumerate(L):
        rep.setdefault(z, j)
    H = sample(k)
    shifts = {z ^ t for z in H for t in [0] + [1 << b for b in range(k)]}
    table = {}
    for z in shifts:
        j = rep.get(z)
        table[z] = (probe(j) ^ -sign[j]) if j is not None else 0
    out = []
    signs = []
    for i in range(d):
        u = bits(
            2 * sum(bit(table[z] ^ table[z ^ (1 << h)], i) for z in H) > len(H)
            for h in range(k)
        )
        b = int(2 * sum(bit(table[z], i) ^ parity(z & u) for z in H) > len(H))
        out.append(u)
        signs.append(b)
    holes = iter(sorted(set(range(d)) - set(out)))
    seen = set()
    for i, v in enumerate(out):
        if v in seen:
            out[i] = next(holes)
        seen.add(out[i])
    assert len(seen) == d
    return out, signs


def matrix(X, Y, R, C):
    basis = [bits(bit(y, b) for y in Y) for b in range(k)]
    masks = [0]
    for e in basis:
        masks += [m ^ e for m in masks]
    signs = bits(C)
    full = (1 << d) - 1
    return [masks[x] ^ signs ^ (full if r else 0) for x, r in zip(X, R)]


def fixture(heavy, seed):
    rng = Random(seed)
    X = list(range(d))
    Y = list(range(d))
    rng.shuffle(X)
    rng.shuffle(Y)
    # Intentionally put the anchor and several further physical lines in switches.
    for arr, first in [
        (X, ([992, 993, 994, 995] if heavy else []) + [0, 1, 2, 32, 33, 64, 65]),
        (Y, [0, 32, 64, 1, 33, 65, 2, 34, 66]),
    ]:
        for j, x in enumerate(first):
            i = arr.index(x)
            arr[i], arr[j] = arr[j], arr[i]
    R, C = ([rng.randrange(2) for _ in range(d)] for _ in range(2))
    W = matrix(X, Y, R, C)
    columns = [bits((y & 31) == t for y in Y) for t in range(3)]
    extra = bits((y & 3) == 3 for y in Y)
    B = [
        w ^ (columns[x >> 5] if x >> 5 < 3 else extra if heavy and x >> 2 == 248 else 0)
        for x, w in zip(X, W)
    ]
    assert all((u ^ v).bit_count() == d // 2 for u, v in combinations(B, 2))
    return X, Y, W, B


def dist(A, B):
    return sum((u ^ v).bit_count() for u, v in zip(A, B))


def rank(xs):
    piv = {}
    for v in xs:
        while v and v.bit_length() in piv:
            v ^= piv[v.bit_length()]
        if v:
            piv[v.bit_length()] = v
    return len(piv)


def compare(A, B, limit=16):
    X, R, Y, C = A
    U, S, V, T = B
    available = list(range(d))
    votes = Counter()
    for _ in range(2 * limit + 1):
        piv = {}
        basis = set()
        for i in available:
            z = X[i] | d
            target = U[i] | ((R[i] ^ S[i]) << k)
            while z and z.bit_length() in piv:
                v, w = piv[z.bit_length()]
                z ^= v
                target ^= w
            if z:
                piv[z.bit_length()] = z, target
                basis.add(i)
            if len(piv) == k + 1:
                break
        assert len(piv) == k + 1
        available = [i for i in available if i not in basis]

        def value(z):
            out = 0
            while z:
                v, w = piv[z.bit_length()]
                z ^= v
                out ^= w
            return out

        M = tuple(value(1 << i) for i in range(k + 1))
        if rank([v & (d - 1) for v in M[:k]]) == k:
            votes[M] += 1
    if not votes:
        return False
    M, count = votes.most_common(1)[0]
    if count <= limit:
        return False

    def apply(z):
        out = 0
        for i, w in enumerate(M):
            if bit(z, i):
                out ^= w
        return out

    nr = sum(apply(x | d) != (u | ((r ^ s) << k)) for x, u, r, s in zip(X, U, R, S))
    nc = sum(
        bits(parity((v | d) & w) for w in M) != (y | ((c ^ t) << k))
        for y, v, c, t in zip(Y, V, C, T)
    )
    return max(nr, nc) <= limit


def test(heavy=False, seed=801, attempts=3):
    X, Y, W, B = fixture(heavy, seed)
    used = set()
    rows, cols = {}, {}

    def row(i):
        rows[i] = B[i]
        return rows[i]

    def col(j):
        if j not in cols:
            cols[j] = bits(bit(w, j) for w in B)
        return cols[j]

    print("heavy", heavy, "seed", seed, "area", dist(B, W), "attempts", attempts)
    assert dist(B, W) == (3 + heavy) * d
    candidates = []
    distances = []
    for t in range(attempts):
        before = used.copy()
        result = panel(row, col, used)
        if result is None:
            print(t, "panel abort", "selected", len(used - before))
            continue
        L, S, P, steps, pairs = result
        U = [X[i] ^ X[P[0]] for i in P[1:]]
        # Hidden coordinates below for diagnostics only.
        wrong = sum(any(bit(W[i] ^ B[i], j) for i in P) for j in range(d))
        good = rank(U) == k
        yused = len(set(L))
        pr = len(rows) * d + len(cols) * (d - len(rows))
        xx, rs = decode(L, S, col)
        yy, cs = decode(xx, rs, row)
        A = matrix(xx, yy, rs, cs)
        print(
            t,
            "scouts",
            steps,
            "tail",
            pairs,
            "rank",
            rank(U),
            "bad panel columns",
            wrong,
            "distinct",
            yused,
            "D(A,W)",
            dist(A, W),
            "D(A,B)",
            dist(A, B),
            "panel/cumulative probes",
            pr,
            len(rows) * d + len(cols) * (d - len(rows)),
        )
        candidates.append((xx, rs, yy, cs))
        distances.append(dist(A, W))
        assert good
    compat = [sum(compare(x, y) for y in candidates) for x in candidates]
    winners = [j for j, t in enumerate(compat) if 2 * t > attempts]
    print("agreement counts", compat, "accepted", winners)
    assert len(winners) > attempts // 2
    assert all(distances[j] <= 8 * d * heavy for j in winners)
    if heavy:
        assert distances[0] > 100 * d and 0 not in winners


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    test()
    test(True, 801, 3)
