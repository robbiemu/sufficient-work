"""Exact small replays for two-groups.md and two-walsh.md.

A bit is 1 for a negative entry. Count repeated raw reads, not validation.
Use exhaustive periods on tiny label supports and a weight-bounded list
instead of the uniform algorithms in the proofs. No timing claims.
"""

from collections import Counter, defaultdict
from itertools import combinations
from math import ceil, log, prod
from random import Random

from crt_check import setup
from tensor_check import basis, dot, labels, product, walsh


def packed(bits):
    return sum(b << i for i, b in enumerate(bits))


def generators(G):
    return [G[i] for i in basis(G)[0]]


def span(gens):
    values = [0]
    for g in gens:
        values.extend([x ^ g for x in values])
    return values


def fibers(values):
    groups = defaultdict(list)
    for i, x in enumerate(values):
        groups[x].append(i)
    return groups


def periods(z):
    counts = Counter(z)
    return sorted(
        x ^ z[0]
        for x in counts
        if all(counts[y ^ x ^ z[0]] == n for y, n in counts.items())
    )


def isolate(n, bit):
    z = [0] * n
    selected = list(range(n))
    step = 0
    while len(selected) > 1:
        a, b = selected[:2]
        j = next(j for j in range(n) if bit(a, j) != bit(b, j))
        z = [x + (bit(i, j) << step) for i, x in enumerate(z)]
        selected = min(
            ([i for i in selected if z[i] == lab] for lab in (z[a], z[b])), key=len
        )
        step += 1
    assert 1 << step <= n and z.count(z[selected[0]]) == 1
    return z, periods(z), z[selected[0]]


def cover(t, p):
    # Any consistent rank-r linear system has a solution of weight <= r.
    assert 0 <= p <= t
    return [x for x in range(1 << t) if x.bit_count() <= t - p + 1]


def sample(z, G, p):
    vals = span(generators(G))
    take = cover(len(vals).bit_length() - 1, p)
    f = fibers(z)
    seen, out = set(), []
    for x in z:
        if x not in seen:
            seen.update(x ^ g for g in vals)
            for i in take:
                out.extend(f[x ^ vals[i]])
    assert len(out) * len(vals) == len(z) * len(take)
    return out


def greedy(R, S, bit, lower):
    """Return a panel or None if the capped greedy search fails."""
    rect = {j: [bit(i, j) for i in R] for j in S}
    active = [list(range(len(R)))]
    chosen = []

    def gain(col):
        total = 0
        for cell in active:
            n = sum(col[i] for i in cell)
            total += n * (len(cell) - n)
        return total

    cap = ceil(2 * len(S) * (1 + 2 * log(len(R))) / lower)
    while active and len(R) > 1:
        j = max(S, key=lambda j: gain(rect[j]))
        if len(chosen) >= cap or not gain(rect[j]):
            return None
        chosen.append(j)
        active = [
            part
            for cell in active
            for b in (0, 1)
            if len(part := [i for i in cell if rect[j][i] == b]) > 1
        ]
    return chosen


def recover_axis(info, bit, samples, panels, stats):
    z, _, _ = info
    width = max(z).bit_length()
    w = [
        x ^ (packed(bit(i, j) for j in sorted(panels)) << width)
        for i, x in enumerate(z)
    ]
    loc = {x: i for i, x in enumerate(w)}
    assert len(loc) == len(z)

    def act(x, i):
        return loc[w[i] ^ x]

    G = periods(w)
    while True:
        for g in generators(G):
            fail = next(
                (
                    (i, j)
                    for R, S in samples
                    for i in R
                    for j in S
                    if bit(act(g, i), j) ^ bit(i, j) ^ bit(act(g, 0), j)
                ),
                None,
            )
            if fail:
                i, j = fail
                h = {x: bit(act(x, i), j) ^ bit(act(x, 0), j) for x in G}
                G = [v for v in G if all(h[x ^ v] == h[x] for x in G)]
                stats["global cuts"] += 1
                assert g not in G
                break
        else:
            break

    space = span(generators(G))
    out, seen = [], set()
    for i in range(len(z)):
        if i not in seen:
            orbit = [act(x, i) for x in space]
            seen.update(orbit)
            out.append(orbit)
    return out


def learn_groups(n, bit, U, stats):
    def transpose(i, j):
        return bit(j, i)

    ri, ci = isolate(n, bit), isolate(n, transpose)
    samples, pc, pr = [], set(), set()
    for p in range(len(ri[1]).bit_length()):
        for q in range(len(ci[1]).bit_length()):
            if U << (p + q) < n * n:
                continue
            R, S = sample(*ri[:2], p), sample(*ci[:2], q)
            samples.append((R, S))
            pc.update(greedy(R, S, bit, n >> q) or [])
            pr.update(greedy(S, R, transpose, n >> p) or [])
    rows = recover_axis(ri, bit, samples, pc, stats)
    cols = recover_axis(ci, transpose, [(s, r) for r, s in samples], pr, stats)
    assert len(rows) * len(cols) <= U
    return rows, cols


def check_encoding(rows, cols, bit, left, top, A):
    # Recover B, x, y and T by differences of representative entries.
    n = len(A)
    r, s = [len(index[0]).bit_length() - 1 for index in (rows, cols)]
    B = [[bit(orbit[0], J[0]) for J in cols] for orbit in rows]
    X = [
        packed(bit(orbit[0], cols[0][1 << b]) ^ B[i][0] for b in range(s))
        for i, orbit in enumerate(rows)
    ]
    Y = [
        packed(bit(rows[0][1 << a], J[0]) ^ B[0][j] for a in range(r))
        for j, J in enumerate(cols)
    ]
    T = [
        packed(
            bit(rows[0][1 << a], cols[0][1 << b])
            ^ B[0][0]
            ^ dot(1 << a, Y[0])
            ^ dot(1 << b, X[0])
            for b in range(s)
        )
        for a in range(r)
    ]

    moduli, E, _ = setup(n, n + 2)
    block = [sum((1 - 2 * left[i]) * E[i] for i in orbit) for orbit in rows]
    D = [sum((1 - 2 * b) * x for b, x in zip(col, block)) for col in zip(*B)]
    U = [
        sum(
            E[orbit[a]]
            for i, orbit in enumerate(rows)
            for a in range(1 << r)
            if (a | X[i] << r) >> j & 1
        )
        for j in range(r + s)
    ]
    for j, J in enumerate(cols):
        for b, y in enumerate(J):
            t = Y[j] ^ packed(dot(row, b) for row in T)
            z = t | b << r
            code = (
                (1 - 2 * top[y])
                * D[j]
                * prod(1 - 2 * x for h, x in enumerate(U) if z >> h & 1)
            )
            # Independent validation outside the access count.
            for i, orbit in enumerate(rows):
                for a, x in enumerate(orbit):
                    assert (
                        B[i][j] ^ dot(a, t) ^ dot(X[i], b) ^ left[x] ^ top[y] == A[x][y]
                    )
                    assert (code - (1 - 2 * A[x][y])) % moduli[x] == 0
    return len(basis(T)[0])


def linearize(info, bit, p, stats):
    z, G, key = info
    loc = {x: i for i, x in enumerate(z)}
    n = len(z)
    while len(G) >= 1 << p:
        gens = generators(G)
        t = len(gens)
        V = span(gens)

        def h(x, y):
            return bit(loc[key ^ V[x]], y) ^ bit(loc[key], y)

        lam = [packed(h(1 << a, y) for a in range(t)) for y in range(n)]
        count = Counter(lam)
        spectrum = walsh([count[x] for x in range(len(G))])
        bad = next((x for x in range(1, len(G)) if spectrum[x]), None)
        if bad is not None:
            witness = next(y for y in range(n) if h(bad, y) != dot(bad, lam[y]))
            stats["nonuniform"] += 1
        else:
            R0 = cover(t, p)
            J = set(cover(t, t - p))
            witness = next(
                (
                    y
                    for y in range(n)
                    if lam[y] in J and any(h(x, y) != dot(x, lam[y]) for x in R0)
                ),
                None,
            )
            if witness is None:
                return G, lam, J
            stats["uniform cut"] += 1
        coeff = walsh([1 - 2 * h(x, witness) for x in range(len(G))])
        supp = [x for x, v in enumerate(coeff) if v]
        G = [v for i, v in enumerate(V) if all(dot(i, x ^ supp[0]) == 0 for x in supp)]
        assert len(G) < len(V)
    return None


def column_basis(R, group, bit):
    w = [0] * len(group)
    width = 0
    while 1 << width <= len(group):
        f = fibers(w)
        pair = next((ind for ind in f.values() if len(ind) > 1), None)
        if pair is None:
            if set(w) != set(range(len(group))) or 1 << width != len(group):
                return None
            return [group[f[v][0]] for v in [0] + [1 << j for j in range(width)]]
        if 1 << width == len(group):
            return None
        a, b = pair[:2]
        i = next((i for i in R if bit(i, group[a]) != bit(i, group[b])), None)
        if i is None:
            return None
        w = [x | bit(i, y) << width for x, y in zip(w, group)]
        width += 1
    return None


def learn_walsh(n, bit, stats):
    info = isolate(n, bit)
    samples, panels = [], set()
    for p in range(len(info[1]).bit_length()):
        result = linearize(info, bit, p, stats)
        if result is None:
            continue
        G, lam, J = result
        R = sample(info[0], G, p)
        groups = fibers(lam)
        S = []
        for j in sorted(J):
            chosen = column_basis(R, groups[j], bit)
            if chosen is None:
                break
            S += chosen
        else:
            chosen = greedy(R, S, bit, 1 << p)
            if chosen is not None:
                samples.append((R, S))
                panels.update(chosen)
                stats["completed guesses"] += 1
    rows = recover_axis(info, bit, samples, panels, stats)
    p = len(rows[0]).bit_length() - 1
    rep = rows[0]
    classes = fibers(
        [
            packed(bit(rep[1 << j], y) ^ bit(rep[0], y) for j in range(p))
            for y in range(n)
        ]
    )
    children = []
    for c in range(1 << p):
        grp = classes[c]
        assert len(grp) == len(rows)
        left = [bit(orbit[0], grp[0]) for orbit in rows]
        top = [bit(rows[0][0], j) ^ left[0] for j in grp]

        def child(i, j):
            return bit(rows[i][0], grp[j]) ^ left[i] ^ top[j]

        X, Y, r = labels(len(rows), child, 1, stats)
        assert len(set(X)) == len(set(Y)) == len(rows) == 1 << r
        children.append((X, Y, left, top))
    return rows, classes, children


def check_children(rows, classes, children, A, left, top):
    for c, (X, Y, rowbits, t) in enumerate(children):
        for u, orbit in enumerate(rows):
            for a, i in enumerate(orbit):
                for v, j in enumerate(classes[c]):
                    assert (
                        dot(a, c)
                        ^ dot(X[u], Y[v])
                        ^ rowbits[u]
                        ^ t[v]
                        ^ left[i]
                        ^ top[j]
                        == A[i][j]
                    )


def grid(p, q, rng, permutations):
    P, Q = 1 << p, 1 << q
    sigma = [
        rng.sample(range(Q), Q) if permutations else list(range(Q)) for _ in range(P)
    ]
    f = [[rng.randrange(2) for _ in range(Q)] for _ in range(P)]
    return [
        [dot(a, c) ^ dot(sigma[c][u], v) ^ f[c][u] for c in range(P) for v in range(Q)]
        for a in range(P)
        for u in range(Q)
    ]


def trial(M, rng, U=None):
    n = len(M)
    rows, cols = [rng.sample(range(n), n) for _ in range(2)]
    rowbits, t = [[rng.randrange(2) for _ in range(n)] for _ in range(2)]
    A = [[M[x][y] ^ rowbits[x] ^ t[y] for y in cols] for x in rows]
    stats = Counter()

    def read(i, j):
        stats["reads"] += 1
        return A[i][j]

    left = [read(i, 0) for i in range(n)]
    top = [read(0, j) ^ left[0] for j in range(n)]

    def bit(i, j):
        return read(i, j) ^ left[i] ^ top[j]

    if U is None:
        rows, classes, children = learn_walsh(n, bit, stats)
        check_children(rows, classes, children, A, left, top)
    else:
        rows, cols = learn_groups(n, bit, U, stats)
        stats["pairing rank"] = check_encoding(rows, cols, bit, left, top, A)
    # Compute the genuine periods independently from full entries.
    B = [[b ^ left[i] ^ top[j] for j, b in enumerate(row)] for i, row in enumerate(A)]
    lines = list(map(packed, B))
    assert all((x ^ y).bit_count() * 2 == n for x, y in combinations(lines, 2))
    P, Q = len(periods(lines)), len(periods(list(map(packed, zip(*B)))))
    assert len(rows[0]) == P
    if U is not None:
        assert len(cols[0]) == Q
    return P, Q, stats


def asymmetric_regression():
    """When P=4 and Q=128, the row panel cap uses d/Q, not Q."""
    n = 512
    rng = Random(0)
    f = [rng.randrange(2) for _ in range(128)]
    r, c = rng.sample(range(n), n), rng.sample(range(n), n)

    def raw(i, j):
        return dot(r[i], c[j]) ^ (f[r[i] >> 2] & (c[j] & 3 == 3))

    def bit(i, j):
        return raw(i, j) ^ raw(i, 0) ^ raw(0, j) ^ raw(0, 0)

    ri, ci = isolate(n, bit), isolate(n, lambda i, j: bit(j, i))
    R, S = sample(*ri[:2], 2), sample(*ci[:2], 7)
    assert len(set(ri[0])) == 244 and (len(R), len(S)) == (384, 32)
    small_cap = ceil(2 * len(S) * (1 + 2 * log(len(R))) / 128)
    assert small_cap == 7 and 1 << small_cap < len(R)
    assert len(greedy(R, S, bit, n >> 7)) == 9
    for op, expected in ((bit, (4, 128)), (lambda i, j: bit(j, i), (128, 4))):
        rows, cols = learn_groups(n, op, n, Counter())
        assert (len(rows[0]), len(cols[0])) == expected
    print("asymmetric order-512 regression passed in both orientations")


def main():
    asymmetric_regression()

    # A false group leaves labels 0,3,2,2 at its dimension cap.
    # No third pivot may be read to try to split the last collision.
    def false_group(i, j):
        assert i < 2
        return ([0, 3, 2, 6][j] >> i) & 1

    assert column_basis(range(3), list(range(4)), false_group) is None
    stats = Counter()

    def boundary(i, j):
        return dot(i, j) ^ int(i & 3 == 3 and j >> 2 == 3)

    labels0 = list(range(16))
    G, lam, _ = linearize((labels0, labels0, 0), boundary, 2, stats)
    assert G == [0, 4, 8, 12] and stats["uniform cut"] == 1
    assert len(set(lam)) == 4
    print("uniform four-bit labels required a cut to", G)

    rng = Random(70518)
    counts = Counter()
    cases = 0
    for k in range(7):
        for p in range(k + 1):
            for perm in (False, True):
                M = grid(p, k - p, rng, perm)
                for U in [None] if perm else [None, 1 << k]:
                    P, Q, s = trial(M, rng, U)
                    counts.update(s)
                    cases += 1
                    assert P >= 1 << p
                    if not perm:
                        assert Q >= 1 << (k - p)
    print(
        "scrambled grids",
        cases,
        "reads",
        counts["reads"],
        "cuts",
        [counts[x] for x in ("nonuniform", "uniform cut", "global cuts")],
    )
    assert counts["nonuniform"] and counts["uniform cut"] and counts["global cuts"]
    residues = {x * x % 11 for x in range(1, 11)}
    paley = [
        [int(i * j != 0 and (j - i) % 11 not in residues) for j in range(12)]
        for i in range(12)
    ]
    for n in (1, 2, 4, 8):
        W = [[dot(i, j) for j in range(n)] for i in range(n)]
        P, Q, s = trial(product(paley, W), rng, 144)
        assert P == Q == n and 1 << s["pairing rank"] == n
        print("Paley times Walsh", 12 * n, "periods", P, Q, "reads", s["reads"])


if __name__ == "__main__":
    main()
