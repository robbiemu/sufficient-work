"""Small independent integer checks of nonadaptive switches and adaptive recovery."""

from fractions import Fraction as F
from itertools import product, combinations
from random import Random
from math import isqrt
from collections import Counter

rng = Random(1933)


def dot(i, j):
    return bin(i & j).count("1") % 2


def pack(bits):
    return sum(b << i for i, b in enumerate(bits))


def rank(rows):
    piv = {}
    for x in rows:
        while x:
            n = x.bit_length()
            if n not in piv:
                piv[n] = x
                break
            x ^= piv[n]
    return len(piv)


def dephase(rows):
    ones = (1 << len(rows)) - 1
    return [v ^ (ones if v & 1 else 0) for v in (x ^ rows[0] for x in rows)]


def hadamard(rows):
    return all(bin(u ^ v).count("1") * 2 == len(rows) for u, v in combinations(rows, 2))


# 693147/10^6 < ln 2 < 693148/10^6 by summing 2*atanh(1/3).
partial = sum(F(2, (2 * j + 1) * 3 ** (2 * j + 1)) for j in range(8))
assert F(693147, 10**6) < partial < partial + F(2 * 9, 8 * 17 * 3**17) < F(693148, 10**6)


def lower(K):
    d = 1 << K
    t = d // 4
    k = isqrt(2 * t * (K + 2) * 693147 // 10**6) + 1
    assert k * k * 10**6 > 2 * t * (K + 2) * 693148
    r = 1 << (2 * k - 1).bit_length()
    a = d // r
    q = d * d // (8 * r)
    assert q <= d * t // (2 * k)
    P = [(h % d, h % t) for h in range(q)]
    N = [(h % d, t + h % (d - t)) for h in range(q)]
    U = [(rng.randrange(d), rng.randrange(d)) for _ in range(q)]
    counts = Counter()
    worst = d
    for probes in [P, N, U]:
        load = Counter(j for i, j in probes)
        picked = sorted(range(t), key=load.__getitem__)[:k]
        bad = {i for i, j in probes if j in picked}
        deg = Counter(i for i, j in probes)
        R = sorted(set(range(d)) - bad, key=deg.__getitem__)[:r]
        pool = sorted(set(range(t, d)) - {j for i, j in probes if i in R})
        assert len(R) == r and sum(deg[i] for i in R) <= d // 4
        assert len(pool) >= d // 2 and len(pool) >= (k + 1) * a - k
        ymap = dict(zip(picked, range(k)))
        cells = [(j * r + c) for c in range(k + 1) for j in range(a) if c == k or j]
        ymap.update(zip(pool, cells))
        ymap.update(
            zip(sorted(set(range(d)) - ymap.keys()), sorted(set(range(d)) - set(ymap.values())))
        )
        xs = R + sorted(set(range(d)) - set(R))
        ys = [ymap[j] for j in range(d)]
        assert len(set(ys)) == d
        labels = [xs.index(i) for i in range(d)]
        base = [pack(dot(x, y) for y in ys) for x in labels]
        transcript = [base[i] >> j & 1 for i, j in probes]
        masks = [
            [0] * t,
            [int(j in picked) for j in range(t)],
            [j % 2 for j in range(t)],
            [transcript[j % q] for j in range(t)],
        ]
        for s in masks:
            residual = sum((-1) ** s[j] for j in range(t) if j not in picked)
            flip = {ymap[j] for j in picked if s[j] != (residual < 0)}
            if len(flip) in (0, r // 2):
                flip.add(k)
            switches = pack(int(y % r in flip) for y in ys)
            rows = [v ^ switches if i in R else v for i, v in enumerate(base)]
            assert transcript == [rows[i] >> j & 1 for i, j in probes]
            assert hadamard(rows)
            p = abs(sum((-1) ** (s[j] ^ (rows[R[0]] >> j & 1)) for j in range(t)))
            assert p == k + abs(residual)
            worst = min(worst, p)
            b = rank(dephase(rows))
            assert b == K + int(K >= 8)
            counts[b] += 1
    print(
        "nonadaptive d,t,k,r,a,q,smallest target magnitude,ranks",
        d,
        t,
        k,
        r,
        a,
        q,
        worst,
        dict(counts),
    )


for K in [7, 8, 9]:
    lower(K)


def span(basis):
    out = {0}
    for v in basis:
        out |= {u ^ v for u in out}
    return frozenset(out)


def affine(w, r):
    """All affine spaces of codim r, using kernels of independent forms."""
    V = range(1 << w)
    seen = set()
    for forms in combinations(range(1, 1 << w), r):
        if rank(forms) != r:
            continue
        W = span(forms)
        if W in seen:
            continue
        seen.add(W)
        fibers = {}
        for x in V:
            z = pack(dot(x, y) for y in forms)
            fibers.setdefault(z, set()).add(x)
        assert len(fibers) == 1 << r
        yield from fibers.values()


def greedy(w, r):
    todo = list(affine(w, r))
    out = []
    while todo:
        x = max(range(1 << w), key=lambda i: sum(i in A for A in todo))
        out.append(x)
        todo = [A for A in todo if x not in A]
    return out


def hitting(K, b):
    # small examples use b=2,3 to exercise nontrivial ranks
    widths = [min(b, 2 * K - h) for h in range(0, 2 * K, b)]
    words = {(w, r): greedy(w, r) for w in set(widths) for r in range(w + 1)}
    out = set()
    for R in product(*[range(w + 1) for w in widths]):
        if sum(R) == K:
            for x in product(*(words[w, r] for w, r in zip(widths, R))):
                out.add(sum(u << (j * b) for j, u in enumerate(x)))
    return out


for b in (1, 2, 3, 4):
    S = hitting(3, b)
    tested = 0
    for flat in affine(6, 3):
        assert S & flat
        tested += 1
    assert tested == 11160
    print("codim-3 flat coverage n=6, b, unique points, flats hit", b, len(S), tested)


# Exhaustive anchored rank-one switches with identity pivots in K=4:
# classify f via the span of the support of the Fourier transform of (-1)^g.
def classify():
    K = 4
    V = range(1 << K)
    mask = [x for x in V if x and x & (x - 1)]
    pairs = set()
    G = [sum(1 << v for i, v in enumerate(mask) if t >> i & 1) for t in range(1, 1 << len(mask))]
    for g in G:
        U = span(a for a in V if sum((-1) ** (dot(a, y) ^ (g >> y & 1)) for y in V))
        W = {y for y in V if all(not dot(u, y) for u in U)}
        assert len(W) * len(U) == len(V)
        free = {frozenset(x ^ u for u in U) for x in V if all(x ^ u in mask for u in U)}
        for n in range(1, len(free) + 1):
            for collection in combinations(free, n):
                F = set().union(*collection)
                G1 = {v for v in V if g >> v & 1}
                assert all(y ^ w in G1 for y in G1 for w in W)
                assert all(x ^ u in F for x in F for u in U)
                pairs.add((sum(1 << x for x in F), g))
    # independent exhaustive check by row distances. A differing f value between
    # x and x^a requires (g xor character_a) to have weight 8. Test failure
    # by excluding all f masks that aren't invariant under translation a.
    walsh = [pack(dot(x, y) for y in V) for x in V]
    inv = [set(f for f in G if all((f >> x & 1) == (f >> (x ^ a) & 1) for x in V)) for a in V]
    bydistance = set()
    for g in G:
        allowed = set(G)
        for a in range(1, 16):
            if bin(g ^ walsh[a]).count("1") != 8:
                allowed.intersection_update(inv[a])
        bydistance.update((f, g) for f in allowed)
    assert pairs == bydistance
    print("anchored d=16 nonzero f,g pairs examined, admissible", len(G) ** 2, len(pairs))
    return [walsh] + [
        [v ^ (g if f >> x & 1 else 0) for x, v in enumerate(walsh)] for f, g in sorted(pairs)
    ]


cases = classify()


def adaptive(raw, H):
    d = len(raw)
    K = d.bit_length() - 1
    V = range(d)
    seen = set()

    def qry(i, j):
        seen.add((i, j))
        return raw[i] >> j & 1

    front = [qry(0, j) for j in V]
    left = [qry(i, 0) ^ front[0] for i in V]

    def entry(i, j):
        return qry(i, j) ^ left[i] ^ front[j]

    rows, columns = [], []
    while True:
        L = [pack(entry(i, j) for j in columns) for i in V]
        Y = [pack(entry(i, j) for i in rows) for j in V]
        n = len(rows)
        coords = {pack(dot(z, Y[j]) for j in columns): z for z in range(1 << n)}
        assert len(coords) == 1 << n
        X = [coords[key] for key in L]

        def diff(i, j):
            return entry(i, j) ^ dot(X[i], Y[j])

        if n == K + 1:
            break
        if len(set(X)) < d:
            i, h = next((i, h) for i, h in combinations(V, 2) if X[i] == X[h])
            j = next(j for j in V if entry(i, j) != entry(h, j))
            if not diff(i, j):
                i = h
            how = "row"
        elif len(set(Y)) < d:
            j, h = next((j, h) for j, h in combinations(V, 2) if Y[j] == Y[h])
            i = next(i for i in V if entry(i, j) != entry(i, h))
            if not diff(i, j):
                j = h
            how = "column"
        else:
            assert n == K
            hit = next(
                (
                    (X.index(z >> K), Y.index(z % (1 << K)))
                    for z in H
                    if diff(X.index(z >> K), Y.index(z % (1 << K)))
                ),
                None,
            )
            if not hit:
                how = "zero"
                break
            i, j = hit
            how = "flat"
        assert diff(i, j)
        rows.append(i)
        columns.append(j)
    assert len(set(X)) == len(set(Y)) == d
    assert n == rank(dephase(raw))
    assert raw == [pack(dot(X[i], Y[j]) ^ front[j] ^ left[i] for j in V) for i in V]
    # unnormalized Walsh embedding identity at all queried output locations.
    bank = [(j * j % 11) - 5 for j in V]
    signs = [(-1) ** int(j % 3 == 0) for j in V]
    padded = [0] * (2 * d)
    for j in V:
        padded[Y[j]] = bank[j] * signs[j]
    for i in V:
        out = sum(bank[j] * signs[j] * (-1) ** (front[j] ^ (raw[i] >> j & 1)) for j in V)
        assert out == ((-1) ** left[i]) * sum(
            v * (-1) ** dot(X[i], j) for j, v in enumerate(padded)
        )
    return how


for b in [1, 3]:
    H = sorted(hitting(4, b))
    outcomes = Counter()
    for base in cases:
        assert hadamard(base)
        for t in range(16):
            P, Q = list(range(16)), list(range(16))
            if t:
                rng.shuffle(P)
                rng.shuffle(Q)
            flips = rng.getrandbits(16)
            raw = [
                pack(base[x] >> y & 1 for y in Q) ^ flips ^ (65535 * rng.getrandbits(1)) for x in P
            ]
            outcomes[adaptive(raw, H)] += 1
    print("d=16 adaptive b, points, final branch counts", b, len(H), dict(outcomes))
