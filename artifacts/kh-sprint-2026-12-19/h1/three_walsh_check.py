"""Small raw-access replays for three-walsh.md.

As in group_recovery_check use exhaustive period tests and low-weight
lists. The coordinate complements and weight lists are finite
substitutes for the charged constructions in the proof.
"""

from collections import Counter
from itertools import combinations
from random import Random

from group_recovery_check import (
    check_children,
    column_basis,
    cover,
    dot,
    fibers,
    generators,
    greedy,
    grid,
    isolate,
    learn_walsh,
    packed,
    periods,
    sample,
    span,
    walsh,
)


def width(n):
    return n.bit_length() - 1


def unit(n):
    return [1 << i for i in range(width(n))]


def complements(H, p):
    for basis in combinations(unit(H), width(H) - p):
        yield span(basis)


def constant_derivatives(a):
    return [
        g
        for g in range(len(a))
        if all(a[x ^ g] ^ a[x] == a[0] ^ a[g] for x in range(len(a)))
    ]


def stabilize(G, f):
    return [g for g in G if all(f[x ^ g] == f[x] for x in G)]


def isolate_tall(q, n, bit):
    z, cell, panel = [0] * q, list(range(q)), []
    while True:
        rep = cell[0]
        y = next(
            (
                y
                for i in cell[1 : 1 + q // n]
                for y in range(n)
                if bit(rep, y) != bit(i, y)
            ),
            None,
        )
        if y is None:
            return z, z[rep], panel
        z = [x | bit(i, y) << len(panel) for i, x in enumerate(z)]
        panel.append(y)
        labels = set(z[i] for i in cell)
        cell = min(([i for i in cell if z[i] == lab] for lab in labels), key=len)


def check_orbit(n, V, z, key, bit):
    H = len(V)
    cells = fibers(z)
    rows = [cells[key ^ g] for g in V]
    base = rows[0][0]

    def val(i, y):
        return bit(i, y) ^ bit(base, y)

    lam = [packed(val(rows[x][0], y) for x in unit(H)) for y in range(n)]
    count = Counter(lam)
    co = walsh([count[x] for x in range(H)])
    x = next((x for x in range(1, H) if co[x]), None)
    if x is not None:
        bad = next((y for y in range(n) if val(rows[x][0], y) != dot(x, lam[y])), None)
        if bad is None:  # An unsupported rectangular input
            return None, None, None
    else:
        bad = None
        for p in range(width(H) + 1):
            for S in complements(H, p):
                mask = S[-1]
                bad = next(
                    (
                        y
                        for y in range(n)
                        if (lam[y] & mask).bit_count() <= 1
                        for x in S
                        for i in rows[x]
                        if val(i, y) != dot(x, lam[y])
                    ),
                    None,
                )
                if bad is not None:
                    break
            if bad is not None:
                break
    if bad is None:
        return lam, None, None
    if any(len({val(i, bad) for i in row}) > 1 for row in rows):
        return None, None, bad
    vals = [val(row[0], bad) for row in rows]
    return None, [V[x] for x in constant_derivatives(vals)], None


def one_tall(q, n, bit, z, F, ell, p, stats):
    m, t = 1 << p, q // n
    R = sample(z, F, p)
    S = []
    groups = fibers(ell)
    for x in cover(width(len(F)), width(len(F)) - p):
        cols = column_basis(R, groups[x], bit)
        if cols is None:
            return None
        S.extend(cols)

    signatures = Counter((z[i], packed(bit(i, y) for y in S)) for i in R)
    for x, a in signatures:
        if signatures[x, a] % t:
            keys = [w for u, w in signatures if u == x and signatures[u, w] % t]
            out = []
            while len(keys) > 1:
                j = width(keys[0] ^ keys[1])
                keys = min(
                    ([w for w in keys if (w >> j) & 1 == b] for b in (0, 1)), key=len
                )
                out.append(S[j])
            stats["modulo"] += 1
            return out
    loc = {(z[i], packed(bit(i, y) for y in S)): i for i in R}
    # Greedy on all distinct sampled types is also valid by orthogonality.
    return greedy(list(loc.values()), S, bit, m)


def tall(q, n, read, stats):
    left = [read(i, 0) for i in range(q)]
    top = [read(0, y) ^ left[0] for y in range(n)]

    def bit(i, y):
        return read(i, y) ^ left[i] ^ top[y]

    z, key, cols = isolate_tall(q, n, bit)
    if any(a % (q // n) for a in Counter(z).values()):
        stats["small"] += 1
        return [0] + cols
    F = periods(z)
    while True:
        ell, smaller, mixed = check_orbit(n, span(generators(F)), z, key, bit)
        if mixed is not None:
            stats["mixed"] += 1
            return [0, mixed] + cols
        if smaller is None:
            if ell is None:
                return [0]
            break
        stats["local cuts"] += 1
        assert len(smaller) < len(F)
        F = smaller
    selected = {0, *cols}
    for p in range(width(len(F)) + 1):
        selected.update(one_tall(q, n, bit, z, F, ell, p, stats) or [])
    return sorted(selected)


def panel_for(R, Y, bit, stats):
    J = tall(len(R), len(Y), lambda i, y: bit(R[i], Y[y]), stats)
    return [Y[j] for j in J]


def find_bad(n, H, act, lam, bit, stats, scales):
    grp = fibers(lam)
    seen, origins = set(), []
    for i in range(n):
        if i not in seen:
            origins.append(i)
            seen.update(act(g, i) for g in range(H))
    for p in scales:
        for S in complements(H, p):
            R = [act(g, i) for i in origins for g in S]
            for x in cover(width(H), width(H) - p):
                J = panel_for(R, grp[x], bit, stats)
                for g in unit(H):
                    for i in R:
                        for y in J:
                            if bit(act(g, i), y) ^ bit(i, y) != dot(g, x):
                                f = [bit(act(a, i), y) ^ dot(a, x) for a in range(H)]
                                return stabilize(range(H), f)
    return None


def discover(n, bit, stats):
    z, G, key = isolate(n, bit)
    while True:
        V = span(generators(G))
        H = len(V)
        lam, smaller, mixed = check_orbit(n, V, z, key, bit)
        assert mixed is None and (lam is not None or smaller is not None)
        if smaller is not None:
            stats["orbit cuts"] += 1
            assert len(smaller) < H
            G = smaller
            continue
        # F_0 has lambda = 0, so the new entries are invariant.
        J = panel_for(range(n), fibers(lam)[0], bit, stats)
        w = [(z[i], packed(bit(i, y) for y in J)) for i in range(n)]
        cnt = Counter(w)
        smaller = [g for g in V if all(cnt[x ^ g, t] == a for (x, t), a in cnt.items())]
        if len(smaller) < H:
            G = smaller
            stats["anchor cuts"] += 1
            continue
        loc = {lab: i for i, lab in enumerate(w)}
        assert len(loc) == n

        def act(g, i):
            return loc[w[i][0] ^ V[g], w[i][1]]

        smaller = find_bad(n, H, act, lam, bit, stats, range(width(H) + 1))
        if smaller is not None:
            stats["scale cuts"] += 1
            assert len(smaller) < H
            G = [V[x] for x in smaller]
            continue
        return H, lam, [[act(g, i) for g in range(H)] for i in range(n)]


def shuffled(A, rng):
    n = len(A)
    r, c = [rng.sample(range(n), n) for _ in range(2)]
    w, z = [[rng.randrange(2) for _ in range(n)] for _ in range(2)]
    return [[A[i][j] ^ w[i] ^ z[j] for j in c] for i in r]


def example(k, p, rng):
    q = k - p
    blocks = []
    for _ in range(1 << p):
        b = rng.randrange(q + 1)
        blocks.append(shuffled(grid(b, q - b, rng, True), rng))
    return shuffled(
        [
            [dot(a, c) ^ val for c, B in enumerate(blocks) for val in B[u]]
            for a in range(1 << p)
            for u in range(1 << q)
        ],
        rng,
    )


def trial(A, stats):
    n = len(A)

    def read(i, y):
        stats["reads"] += 1
        return A[i][y]

    left = [read(i, 0) for i in range(n)]
    top = [read(0, y) ^ left[0] for y in range(n)]

    def bit(i, y):
        return read(i, y) ^ left[i] ^ top[y]

    H, lam, actions = discover(n, bit, stats)
    # Independent dense checks of the resulting group and all child signs.
    B = [
        [val ^ left[i] ^ top[y] for y, val in enumerate(row)] for i, row in enumerate(A)
    ]
    assert H == len(periods([packed(row) for row in B]))
    assert all(
        B[i][y] ^ B[actions[i][x]][y] == dot(x, lam[y])
        for i in range(n)
        for y in range(n)
        for x in range(H)
    )
    R = [i for i in range(n) if min(actions[i]) == i]
    for grp in fibers(lam).values():
        N = len(R)
        a = [bit(i, grp[0]) for i in R]
        b = [bit(R[0], y) ^ a[0] for y in grp]
        raw = [[B[i][y] for y in grp] for i in R]
        inner = learn_walsh(N, lambda i, j: bit(R[i], grp[j]) ^ a[i] ^ b[j], stats)
        check_children(*inner, raw, a, b)


def boundary():
    # Bits of each axis are a, b_1, b_2, w, z_1, z_2 from low to high.
    def f(i, y):
        return dot(i, y) ^ int(i >> 3 == 7 and y & 7 == 7)

    n, H = 64, 16
    lam = [y & 15 for y in range(n)]

    def act(g, i):
        return i ^ g

    assert all(f(g, y) == dot(g, lam[y]) for g in range(H) for y in range(n))
    assert find_bad(n, H, act, lam, f, Counter(), [1]) is None
    bad = find_bad(n, H, act, lam, f, Counter(), [3])
    assert bad == list(range(8))
    print("order 64, first scale passed, second retained", bad)


def frames():
    rng = Random(33)
    counts = Counter()
    tests = 0
    for c in range(4):
        for v in range(4):
            for t in [1, 2, 4]:
                C, V = 1 << c, 1 << v
                q, n = t * C * V, C * V
                perm = [rng.sample(range(t * V), t * V) for _ in range(C)]
                A = [
                    [
                        dot(a, j) ^ dot(perm[j][u] % V, x)
                        for j in range(C)
                        for x in range(V)
                    ]
                    for a in range(C)
                    for u in range(t * V)
                ]
                J = tall(q, n, lambda i, y: A[i][y], counts)
                sig = [packed(r[y] ^ r[J[0]] for y in J) for r in A]
                full = [packed(e ^ r[0] for e in r) for r in A]
                if not any(a % t for a in Counter(sig).values()):
                    assert len(set(sig)) == len(set(full))
                    counts["separated"] += 1
                tests += 1
    print(tests, "tall frames,", counts["separated"], "saturated")


def modulo_boundary():
    # The anchor, a, low bit of u and low bit of w leave cells of
    # sizes 2, 2, 6, 6 per a. Some large cells split into odd counts.
    cols = [0, 8, 1, 9] + [i for i in range(16) if i % 8 > 1]

    def bit(i, y):
        a, u, z = i % 2, (i // 2) % 8, i // 16
        j, v = divmod(cols[y], 8)
        w = u
        if j:
            if z and u in (2, 4):
                w ^= 6
            if u < 2:
                w ^= 1
        return (a & j) ^ dot(w, v)

    stats = Counter()
    J = tall(32, 16, bit, stats)
    signatures = Counter(packed(bit(i, y) for y in J) for i in range(32))
    assert stats["modulo"] and any(m % 2 for m in signatures.values())
    print("32 by 16 multiplicity witness", J)


def deep_orbits():
    rng = Random(4851)

    def hidden(n):
        if n == 1:
            return [[0]]
        q = n // 2
        X, Y = hidden(q), hidden(q)
        return shuffled(
            [X[i] + [v ^ b for v in Y[i]] for i in range(q) for b in (0, 1)], rng
        )

    q, H = 16, 8
    B = [hidden(q) for _ in range(H)]
    tests = 0
    for t in (1, 2, 4):
        z = [a for a in range(H) for _ in range(t)]
        for u in range(q):
            for damaged in (False, True):

                def bit(i, y):
                    a, c = i // t, y // q
                    w = u ^ int(damaged and i == 3 * t)
                    return dot(a, c) ^ B[c][w][y % q]

                lam, cut, mixed = check_orbit(q * H, list(range(H)), z, 0, bit)
                assert (lam is None) == damaged
                if damaged:
                    assert mixed is not None or len(cut) < H
                else:
                    assert all(
                        bit(i, y) ^ bit(0, y) == dot(z[i], lam[y])
                        for i in range(H * t)
                        for y in range(q * H)
                    )
                tests += 1
    print(tests, "orbit tests on a seven-level tree")


def separation():
    from tensor_check import basis

    rng = Random(0)
    blocks = [shuffled(grid(1, 3, rng, True), rng) for _ in range(2)]
    A = [
        [dot(a, c) ^ val for c, B in enumerate(blocks) for val in B[u]]
        for a in range(2)
        for u in range(16)
    ]
    M = [[A[i][j] ^ A[i][0] ^ A[0][j] ^ A[0][0] for j in range(32)] for i in range(32)]

    def group_stats(table):
        rows = list(map(packed, table))
        assert all((a ^ b).bit_count() == 16 for a, b in combinations(rows, 2))
        shifts = periods(rows)
        cols = list(map(packed, zip(*table)))
        groups = fibers([packed((s >> y) & 1 for s in shifts) for y in range(32)])
        ranks = [
            len(basis([cols[i] ^ cols[J[0]] for i in J])[0]) for J in groups.values()
        ]
        return len(shifts), max(ranks), width(32 // len(shifts))

    result = group_stats(M), group_stats(list(zip(*M)))
    assert result == ((2, 7, 4), (1, 12, 5))
    trial(A, Counter())
    print("order 32, shift count, maximum affine rank, target dimension", result)


def main():
    separation()
    boundary()
    modulo_boundary()
    deep_orbits()
    frames()
    rng = Random(33305)
    stats, cases = Counter(), 0
    for k in range(7):
        for p in range(k + 1):
            for _ in range(2):
                trial(example(k, p, rng), stats)
                cases += 1
    print(cases, "hidden three-stage examples", dict(stats))


if __name__ == "__main__":
    main()
