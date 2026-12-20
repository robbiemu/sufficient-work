"""Exact finite H1 replay. Dense validation is separate from sampled access."""

from fractions import Fraction as F


def tr(A):
    return list(zip(*A))


def mul(A, B):
    cols = tr(B)
    return [tuple(sum(x * y for x, y in zip(a, b)) for b in cols) for a in A]


def eye(n):
    return [tuple(int(i == j) for j in range(n)) for i in range(n)]


def inv(A):
    n = len(A)
    rows = [list(map(F, a + e)) for a, e in zip(A, eye(n))]
    for j in range(n):
        i = next(i for i in range(j, n) if rows[i][j])
        rows[i], rows[j] = rows[j], rows[i]
        rows[j] = [z / rows[j][j] for z in rows[j]]
        for i in range(n):
            if i != j:
                rows[i] = [z - rows[i][j] * y for z, y in zip(rows[i], rows[j])]
    return [tuple(a[n:]) for a in rows]


def table(f):
    return [tuple(f(i, j) for j in G) for i in G]


def skeleton(read, sample):
    rows, cols = [], []
    while True:
        U = [tuple(read(i, j) for j in cols) for i in G]
        Vt = [tuple(read(i, j) for j in G) for i in rows]
        M = [U[i] for i in rows]
        X = mul(U, inv(M))
        V = tr(Vt) if rows else [()] * d
        for i, j in sample:
            if read(i, j) != sum(x * y for x, y in zip(X[i], V[j])):
                assert i not in rows and j not in cols
                rows.append(i)
                cols.append(j)
                break
        else:
            return U, M, Vt


def binary_rank(B):
    basis = {}
    for row in B:
        a = sum(
            (x * y * row[0] * B[0][0] < 0) << j
            for j, (x, y) in enumerate(zip(row, B[0]))
        )
        while a and a.bit_length() in basis:
            a ^= basis[a.bit_length()]
        if a:
            basis[a.bit_length()] = a
    return len(basis)


def verify(B, U, M, Vt, expected_error):
    D = table(lambda i, j: (W[i][j] - B[i][j]) // 2)
    assert mul(B, tr(B)) == table(lambda i, j: d * (i == j))
    Z = mul(mul(U, inv(M)), Vt) if M else table(lambda i, j: 0)
    error = sum(abs(Z[i][j] - D[i][j]) for i in G for j in G)
    assert error == expected_error and 6 * error <= d
    C = table(lambda i, j: W[i][j] - 2 * Z[i][j])
    X = mul(W, tr(Vt)) if M else [()] * d
    Y = mul(tr(U), W)
    T = mul(tr(U), X)
    A = inv([tuple(x - F(2 * y, d) for x, y in zip(m, t)) for m, t in zip(tr(M), T)])
    cols = tr(Y) if M else [()] * d
    types = {}
    for x in set(X):
        a = mul([x], A)[0]
        for y in set(cols):
            types[x, y] = -sum(z * w for z, w in zip(a, y)) / F(d)
    P = table(lambda i, j: types[X[i], cols[j]])
    direct = inv(tr(C))
    assert P == table(lambda i, j: (W[i][j] - d * direct[i][j]) / 2)
    gap = max(abs(P[i][j] - D[i][j]) for i in G for j in G)
    assert gap <= F(1, 4)
    assert table(lambda i, j: round(P[i][j])) == D
    return len(types), gap


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    k = 4
    d = 1 << k
    G = range(d)
    W = table(lambda i, j: (-1) ** ((i & j).bit_count()))
    cross = table(lambda i, j: W[i][j] * (-1) ** ((i == 0) + (j == 0)))
    sample = [(i, i ^ t) for t in (0, 1, 5, 10, 15) for i in G]
    ranks, counts = set(), []
    # Each bit switches one 4 x 4 Walsh rectangle. The diagonal meets all 16.
    for mask in [0, 1, 3, 0x8421, 0x1248, 0x7316, 0xCE7B, 0xFFFF, None]:
        B = (
            cross
            if mask is None
            else table(
                lambda i, j: W[i][j] * (-1) ** ((mask >> (4 * (i // 4) + j % 4)) & 1)
            )
        )
        seen = set()

        def read(i, j):
            seen.add((i, j))
            return (W[i][j] - B[i][j]) // 2

        U, M, Vt = skeleton(read, sample)
        verify(B, U, M, Vt, 0)
        # Invertibility and zero residual prove rank_R D = len(M).
        r = binary_rank(B)
        assert k <= r <= k + len(M)
        ranks.add(r)
        counts.append((len(M), len(seen)))
        if mask == 0x7316:
            # Hitting every original rectangle need not hit later residuals.
            U, M, Vt = skeleton(read, sample[: 2 * d])
            Z = mul(mul(U, inv(M)), Vt)
            err = {(i, j): abs(read(i, j) - Z[i][j]) for i in G for j in G}
            assert len(M) == 7
            assert {p: e for p, e in err.items() if e} == {
                (i, j): 4 for i in (0, 3) for j in (6, 10)
            }
    print("exact (rank, distinct probes)", counts, "binary ranks", sorted(ranks))

    # A partial skeleton can agree on both pivot lines yet fail a mixed product.
    U, M, Vt = skeleton(lambda i, j: (W[i][j] - cross[i][j]) // 2, [(0, 1)])
    Z = mul(mul(U, inv(M)), Vt)
    C = table(lambda i, j: W[i][j] - 2 * Z[i][j])
    assert C[0] == cross[0] and tr(C)[1] == tr(cross)[1]
    assert mul(tr(C), cross)[0][1] == -2

    # Separate approximation, not a pivot output. Only (0,0) errs, by 2.
    U = [(int(i == 0), 1) for i in G]
    Vt = [tuple(1 for j in G), tuple(int(j == 0) for j in G)]
    n, gap = verify(cross, U, eye(2), Vt, 2)
    print(
        "mixed product",
        -2,
        "separate approximation error",
        2,
        "types",
        n,
        "max gap",
        gap,
    )
