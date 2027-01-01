"""python3.15 -B artifacts/hs-heavy/switches.py

Finite checks for cones, cone-more, cross and paircost. All tables and
sign words are raw. These small orders test identities and switches,
not the large-order hypotheses, lower bounds or running times.
"""
from collections import Counter
from itertools import combinations, product
from math import sumprod


def bit(x, y):
    return (x & y).bit_count() % 2


def chi(x, y):
    return 1 - 2*bit(x, y)


def walsh(n):
    return [tuple(chi(i, x) for x in range(n)) for i in range(n)]


def times(u, v):
    return tuple(a*b for a, b in zip(u, v, strict=True))


def switched(W, C, sigma):
    return [times(row, sigma) if i in C else row for i, row in enumerate(W)]


def orthogonal(F):
    return all(sumprod(a, b) == 0 for a, b in combinations(F, 2))


def peak(F, z):
    return max(abs(sumprod(row, z)) for row in F)


def cones():
    # Toy panels of two rows each, below the requested four per panel.
    W, I = walsh(16), range(16)
    R, T = (1, 2), (4, 8)
    D = W[15]

    def energy(F, z):
        return (sum(sumprod(F[i], z)**2 for i in R)
                + sum(sumprod(F[i], times(D, z))**2 for i in T))

    # Check the projection energy in the two bases and recover the
    # zero-energy answer from row 15 and at most one site per selected row.
    z = tuple(chi(x % 4, x // 4) for x in I)
    count = 0
    for i in R + T:
        C = {j for j in I if j & i}
        v = times(D, z) if i in T else z
        fibers = [x for x in I if not x & i]
        a = [v[x]-v[x+i] for x in fibers]
        assert sum(sumprod(W[j], v)**2 for j in C) == 8*sumprod(a, a)
        assert sumprod(a, a) <= 2*sum(map(abs, a))
        for signs in product((1, -1), repeat=8):
            s = dict(zip(fibers, signs))
            F = switched(W, C, tuple(s[x & ~i] for x in I))
            assert orthogonal(F) and sumprod(F[i], v) == sumprod(signs, a)
            x = next((x for x in I if F[15][x] != W[15][x]), None)
            hits = [] if x is None else [j for j in R + T if F[j][x] != W[j][x]]
            assert hits == ([] if all(t == 1 for t in signs) else [i])
            assert energy(F, D if hits and hits[0] in T else W[0]) == 0
            count += 1

    # A further linear constraint shields auxiliary row 3 (cone-more).
    C = {j for j in I if j & 1 and chi(j, 6) == 1}
    F = switched(W, C, W[8])
    assert orthogonal(F) and W[3] == F[3] and W[15] != F[15]
    assert all(row[:8] == other[:8] for row, other in zip(W, F))
    assert (energy(W, W[9]), energy(F, W[9])) == (0, 256)
    print(f"cones n=16 toy panels=2+2 zero-energy cases={count} hidden energy=0->256")


def doubled():
    # One common nonlinear multiplier. Only row 3 and columns outside 8..11
    # are observed on Walsh. Exactly one selected row must change.
    W, I = walsh(16), range(16)
    sigma = tuple(-1 if 8 <= x < 12 else 1 for x in I)
    assert peak(W, sigma) == 8  # not a signed character
    selected = (1, 2, 4, 8)
    q = tuple(int(i in selected) for i in I)

    def observe(A):
        return [sumprod(q, col) for col in zip(*A)]

    baseline = observe(W)
    completions = {}
    for flags in product((0, 1), repeat=16):
        if flags[3] or sumprod(q, flags) != 1:
            continue
        C = tuple(i for i in I if flags[i])
        F = switched(W, C, sigma)
        if orthogonal(F):
            assert F[3] == W[3] and all(F[i][x] == W[i][x] for i in I for x in I
                                        if x < 8 or x > 11)
            # One physical transpose on the indicator. The known Walsh
            # term is subtracted before taking absolute values.
            delta = [a-b for a, b in zip(observe(F), baseline)]
            assert tuple(1-abs(d) for d in delta) == sigma
            completions[C] = F
    assert set(completions) == {(1, 5, 9, 13), (2, 6, 10, 14)}
    # Two affected selected rows can cancel on every changed column.
    hidden = switched(W, (0, 4, 8, 12), sigma)
    assert hidden != W and orthogonal(hidden) and observe(hidden) == baseline

    # One flat input. Since 2/3 < ln 2 < 7/10 and peaks are even,
    # the original cutoff sqrt(192 ln 2) allows 10. Treating the bank
    # as two inputs would allow 12 and can silently fail.
    F = completions[1, 5, 9, 13]
    bad = times(W[1], sigma)
    bad = tuple(-s if x in (0, 4) else s for x, s in enumerate(bad))
    assert (peak(W, bad), peak(W, times(sigma, bad)), peak(F, bad)) == (8, 12, 12)
    good = tuple(chi(x % 4, x // 4) for x in I)
    assert max(peak(W, good), peak(W, times(sigma, good))) == 4
    safe = failures = 0
    for z in product((1, -1), repeat=16):
        p = peak(W, z)
        bound = max(p, peak(W, times(sigma, z)))
        actual = max(peak(A, z) for A in completions.values())
        assert actual <= bound
        safe += bound <= 10
        failures += p <= 10 < actual
    assert (safe, failures) == (57536, 1808)
    print(f"doubled n=16 completions=2 masks=65536 safe={safe} Walsh-only failures={failures}")


def moments():
    # All binary planes at order 16. Compute cross (2) independently
    # from restrictions of Walsh rows and from parallelogram products.
    W, I = walsh(16), range(16)
    z = tuple(chi(x % 4, x // 4) for x in I)
    planes = {frozenset((0, v, w, v ^ w)) for v, w in combinations(range(1, 16), 2)}
    hist = Counter()
    for U in planes:
        cosets = {frozenset(x ^ v for v in U) for x in I}
        reps = {tuple(row[v] for v in U): row for row in W}
        a = [sum(row[x]*z[x] for x in P) for P in cosets for row in reps.values()]
        assert len(a) == 16 and sumprod(a, a) == 4*16
        fourth = sum(t**4 for t in a)  # a = 2u
        assert fourth == 4*sum(z[x]*z[x^v]*z[x^w]*z[x^v^w] for x in I for v in U for w in U)
        hist[fourth//16] += 1
    assert hist == {16: 20, 64: 15}
    print("cross n=16 fourth moments 16:20 64:15")


def predictor():
    # One read per site, so the monomials are 1 and the six bits.
    # Pack binary matrices row by row. The trace pairs M_x with M_y^T
    # by entrywise multiplication and parity.
    I, p = range(64), 7
    q = [2 if x == 1 else 1 for x in I]
    phi = [1 + 2*x for x in I]
    a = [1 - bit(r, x) + 2*r for x, r in enumerate(q)]

    def outer(u, v):
        return sum(v << (j*p) for j in range(p) if u & (1 << j))

    M = [outer(phi[x], a[x]) for x in I]
    Mt = [outer(a[x], phi[x]) for x in I]

    def mutual(x, y):
        return bit(q[x], x ^ y) == bit(q[y], x ^ y) == 0

    for x, y in product(I, repeat=2):
        assert bit(M[x], Mt[y]) == mutual(x, y)
    edges = sum(mutual(x, y) for x, y in combinations(I, 2))
    assert edges == 976 and 64**2 <= p**2*(64 + 2*edges)

    # A balanced split with a false positive. Only neighbors of the
    # chosen basis can be mistaken for positives.
    positive = set(range(0, 62, 2)) | {1}
    V, basis = {0}, []
    for x in sorted(positive):
        if M[x] not in V:
            basis.append(x)
            V |= {u ^ M[x] for u in V}
    predicted = {x for x in I if any(bit(b, phi[x]) and outer(phi[x], b) in V
                                    for b in range(1 << p))}
    excluded = {x for x in I if not any(mutual(x, y) for y in basis)}
    assert predicted == positive | {62} and not predicted & excluded
    assert len(basis) == 7 and len(excluded) == 16
    print(f"paircost n=64 mutual edges={edges} basis=7 excluded=16 false positive=62")

    # Same probes and split, levels 1 and 2. For d=6, only pair {1,7}
    # is fixed. Its contribution on row 2 is positive. Align the rest.
    W = walsh(64)
    v = tuple((1 + (x in positive))*chi(x % 8, x // 8) for x in I)
    pairs = [(x, x ^ 6) for x in I if x < (x ^ 6)]
    assert [(x, y) for x, y in pairs if not mutual(x, y)] == [(1, 7)]
    sigma = tuple(-1 if W[2][x]*(v[x]-v[x^6]) < 0 else 1 for x in I)
    F = switched(W, {i for i in I if bit(i, 6)}, sigma)
    assert orthogonal(F) and all(F[q[x]][x] == W[q[x]][x] for x in I)
    assert sumprod(F[2], v) == sum(abs(v[x]-v[y]) for x, y in pairs) == 50
    # The squared cutoff is 2*160*ln(256), between 18^2 and 50^2.
    assert sumprod(v, v) == 160 and peak(W, v) == 18 and peak(F, v) == 50
    print("paircost n=64 two levels fixed pair={1,7} peak=18->50")


def flat():
    W, I = walsh(64), range(64)
    # The sixteen read rows in cross span the proposed word.
    word = tuple(chi(x % 4, (x // 4) % 4) for x in I)
    assert [abs(sumprod(row, word)) for row in W] == [16]*16 + [0]*48

    # Three reads per site in paircost. Flipping any free pair leaves
    # every output unchanged because both contributions cancel.
    Q = [{0, x // 8, 8*(x % 8)} for x in I]
    z = tuple(chi(x % 8, x // 8) for x in I)
    free = 0
    for x, y in combinations(I, 2):
        if all(W[i][x] == W[i][y] for i in Q[x] | Q[y]):
            assert z[x] == z[y]
            assert all(row[x]*z[x]+row[y]*z[y] == 0 for row in W if row[x] != row[y])
            free += 1
    assert free == 392

    # The same transcript misses the rows with BOTH low bits set.
    # A switch constant on four-site cosets erases all but the low
    # bit product in z. Row 9 now exceeds sqrt(128 ln 256) < 32.
    C = {i for i in I if i & 9 == 9}
    sigma = tuple(chi((x % 8) >> 1, x >> 4) for x in I)
    F = switched(W, C, sigma)
    assert orthogonal(F) and all(F[i][x] == W[i][x] for x in I for i in Q[x])
    assert (peak(W, z), sumprod(F[9], z), peak(F, z)) == (8, -32, 32)
    print(f"flat n=64 span peak=16 free pairs={free} four-site switch peak=8->32")


if __name__ == "__main__":
    cones()
    doubled()
    moments()
    predictor()
    flat()
