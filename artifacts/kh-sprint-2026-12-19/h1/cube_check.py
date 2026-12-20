"""Exact cube counts, conditional projection averages and an anchored Walsh example."""

from collections import Counter, defaultdict
from math import log

from cube_switch import rank
from partition_check import chi, walsh


def fibers(T, columns):
    groups = defaultdict(list)
    for z in T:
        groups[tuple(chi(z, y) for y in columns)].append(z)
    return groups.values()


def basis_of(columns):
    basis = []
    for y in sorted(columns):
        if rank([*basis, y]) > len(basis):
            basis.append(y)
    return basis


def sampling(mask, threshold):
    """Two directions sampled with replacement. Scores use unnormalized Wf."""
    d = len(mask)
    G = range(d)
    b = walsh(mask)
    S = {x for x in G if b[x] >= threshold}
    assert S and sum(x * x for x in b) == d * sum(x * x for x in mask)
    B = {0, 1, 2, 3, 4, 5, 8, 12}
    cubes = independent = tests = strict = equality = 0
    all_pairs = set()
    for h in G:
        U = {0, h}
        T = S & {x ^ h for x in S}
        restricted = {y for y in B if chi(h, y) == 1}
        basis = basis_of(restricted)
        # For fixed U first tabulate the possible column sets, before
        # testing each resulting fixed fiber against every last direction.
        patterns = {}
        counts = []
        for v in G:
            labels = tuple(chi(v, y) for y in basis)
            cols = frozenset(y for y in restricted if chi(v, y) == -1)
            assert patterns.setdefault(labels, cols) == cols
            assert labels.count(-1) <= len(cols)
            if len(cols) <= 1:
                all_pairs.add((h, v))
            count = sum(x ^ v in T for x in T)
            counts.append(count)
            if h and v not in U:
                independent += count
        assert sum(counts) == len(T) ** 2
        cubes += sum(counts)
        assert len({a for a in patterns.values() if len(a) <= 1}) <= 1 + len(basis)
        for C in [B, *sorted(set(patterns.values()), key=lambda a: sorted(a))]:
            for L in fibers(T, C):
                tests += 1
                weights = Counter(z ^ w for z in L for w in U)
                sums = [sum(b[z ^ v] * n for z, n in weights.items()) for v in G]
                # Direct enumeration equals the Fourier second-moment formula.
                fourier = [sum(n * chi(z, y) for z, n in weights.items()) for y in G]
                lhs = sum(q * q for q in sums)
                exact = d * sum((mask[y] * fourier[y]) ** 2 for y in G)
                limit = d**2 * max(a * a for a in mask) * len(L) * len(U) ** 2
                assert lhs == exact <= limit
                strict += lhs < limit
                equality += lhs == limit
                bad = sum(q > threshold * len(L) * len(U) for q in sums)
                assert bad * len(L) * threshold**2 <= d**2 * max(a * a for a in mask)
    assert cubes * d >= len(S) ** 4 and independent and tests and all_pairs
    print(
        "density",
        len(S),
        "/",
        d,
        "cubes",
        cubes,
        "independent",
        independent,
        "second moments",
        tests,
        "strict",
        strict,
        "equal",
        equality,
        "eligible direction pairs",
        len(all_pairs),
    )


def anchored():
    # A full positive cube, seven nontrivial tags, and witnesses chosen
    # to agree on all 32 protected columns, including four in each tag.
    d, t = 256, 8
    G, V = range(d), set(range(t))
    X = 128
    f = [chi(y >> 4, y & 15) for y in G]
    b = walsh(f)
    A = {x for x in G if x < 128 or x & 8}
    B = {y for y in G if y & 112 == 0}
    assert len(A) == 192 and len(B) == 32 and rank(B) == 5
    assert all(b[X ^ v] == 16 for v in V)
    W = [sum((chi(x, y) < 0) << y for y in G) for x in G]
    base = sum((s < 0) << y for y, s in enumerate(f))
    M = W.copy()
    for eta in range(1, t):
        U = {v for v in V if chi(eta, v) == 1}
        C = {y for y in G if y % t == eta}
        z = X ^ (eta << 4)
        assert all(b[z ^ v] == (16 if v in U else -16) for v in V)
        assert all(chi(z ^ X, y) == 1 for y in B)
        assert sum(chi(X, y) * f[y] for y in C) == 0
        assert sum(chi(z, y) * f[y] for y in C) == 16
        if eta <= 3:
            rows = {x ^ v for x in (X, z) for v in V}
            bits = sum(1 << y for y in C if chi(z ^ X, y) < 0)
            assert bits.bit_count() * len(rows) == d and not rows & A
            for x in rows:
                M[x] ^= bits
            assert d - 2 * (M[X] ^ base).bit_count() == 16 * (1 + eta)
    assert all(M[x] == W[x] for x in A)
    protected = sum(1 << y for y in B)
    assert all((M[x] ^ W[x]) & protected == 0 for x in G)
    assert all((a ^ b).bit_count() == d // 2 for i, a in enumerate(M) for b in M[:i])
    assert sum((x ^ y).bit_count() for x, y in zip(M, W)) == 3 * d
    assert 48**2 < 2 * d * log(4 * d) < 64**2 and rank(M) <= 11
    print("anchored", len(A), "rows", len(B), "columns, target 16 -> 64, rank", rank(M))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    mask = [chi(y >> 2, y & 3) for y in range(16)]
    sampling(mask, 2)
    sampling([(-1 if y in (4, 9) else 1) * mask[y] for y in range(16)], 2)
    sampling([(3 + y % 2) * mask[y] for y in range(16)], 6)
    anchored()
