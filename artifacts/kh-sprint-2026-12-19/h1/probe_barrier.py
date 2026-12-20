"""Binary paired-coset obstructions. Deterministic small checks only."""

from random import Random


def dot(x, y):
    return (x & y).bit_count() & 1


def span(B):
    ans = [0]
    for x in B:
        ans += [a ^ x for a in ans]
    return ans


def pivots(B):
    P = {}
    for v in B:
        while v:
            i = v.bit_length() - 1
            if i not in P:
                P[i] = v
                break
            v ^= P[i]
    return P


def orth(B, n):
    P = pivots(B)
    out = []
    for i in range(n):
        if i in P:
            continue
        v = 1 << i
        for j in sorted(P):
            if dot(v, P[j]):
                v ^= 1 << j
        out.append(v)
    return out


def apply(M, x):
    return sum(dot(t, x) << i for i, t in enumerate(M))


def matrix_test(n, maps, offsets, L):
    # n=K here. The tests choose common isotropic vectors by direct checking.
    D = [(A, B) for A, _ in maps for _, B in maps]
    prod = [
        sum(
            dot(apply(A, 1 << i), apply(B, 1 << j)) << (n * i + j)
            for i in range(n)
            for j in range(n)
        )
        for A, B in D
    ]
    p = len(pivots(prod))
    assert (2 * p + 1) * L <= n
    Z = []
    while len(Z) < L:
        forbidden = set(span(Z))
        for v in range(1, 1 << n):
            if v in forbidden:
                continue
            T = Z + [v]
            if all(not dot(apply(A, x), apply(B, y)) for A, B in D for x in T for y in T):
                Z = T
                break
        else:
            raise AssertionError
    P = [apply(A, x) for A, _ in maps for x in Z]
    Q = [apply(B, x) for _, B in maps for x in Z]
    U = list(pivots(P).values())
    for v in orth(Q, n):
        if len(U) == n // 2:
            break
        if len(pivots(U + [v])) > len(U):
            U.append(v)
    V = orth(U, n)
    assert len(U) == n // 2
    assert all(not dot(u, v) for u in U for v in V)

    def quotient(x, y):
        return apply(V, x) | (apply(U, y) << len(V))

    hit = set()
    for (A, B), cc in zip(maps, offsets):
        image = pivots(quotient(apply(A, 1 << j), apply(B, 1 << j)) for j in range(n))
        assert len(image) <= n - L
        H = span(image.values())
        for x, y in cc:
            hit.update(t ^ quotient(x, y) for t in H)
    bound = sum(map(len, offsets)) << (n - L)
    assert len(hit) <= bound < (1 << n)
    print(f"linear K={n} p={p} L={L} Z={Z} hit={len(hit)} bound={bound} total={1 << n}")
    if len(hit) + (n + 1) * ((1 << len(U)) + (1 << len(V))) < 1 << n:
        mask = (1 << len(V)) - 1
        blocked_rows = {apply(V, x) for x in [0] + [1 << j for j in range(n)]}
        blocked_cols = {apply(U, y) for y in [0] + [1 << j for j in range(n)]}
        miss = next(
            t
            for t in range(1 << n)
            if t not in hit and t & mask not in blocked_rows and t >> len(V) not in blocked_cols
        )
        print(f"  anchor- and pivot-avoiding missing quotient label={miss}")


def polynomial_test():
    n = 12
    rng = Random(1219)
    terms = [
        (rng.randrange(1 << n), rng.randrange(1 << n), rng.randrange(1 << n)) for _ in range(25)
    ]

    def F(x):
        result = 0
        for a, b, c in terms:
            if dot(x, a) and dot(x, b):
                result ^= c
        return result

    x0 = 3
    U = []
    for _ in range(2):
        old = set(span(U))
        for v in range(4, 1 << n, 4):
            if v in old:
                continue
            T = U + [v]
            if all(not dot(u, F(x ^ x0) ^ F(x0)) for u in T for x in span(T)):
                U = T
                break
        else:
            raise AssertionError
    images = {apply(U, F(x ^ x0) ^ c) for c in (0, 4, 11) for x in span(U)}
    assert len(images) <= 3 < 4
    print(f"quadratic K={n} U={U} hit={len(images)} bound=3 total=4")


if __name__ == "__main__":
    rng = Random(719)
    for n in [6, 10, 15]:
        identity = [1 << i for i in range(n)]
        A = [rng.randrange(1 << n) for _ in range(n)]
        B = [rng.randrange(1 << n) for _ in range(n)]
        maps = [(identity, A)] if n == 6 else [(identity, A), (identity, B)]
        offsets = [[(0, 0), (0, 7)]] if n == 6 else [[(0, 0)], [(5, 9)]]
        matrix_test(n, maps, offsets, 2 if n < 15 else 3)
    n = 18
    identity = [1 << i for i in range(n)]
    A = [rng.randrange(1 << n) for _ in range(n)]
    B = [rng.randrange(1 << n) for _ in range(n)]
    matrix_test(n, [(identity, A), (B, identity)], [[(11, 53)], [(0, 6)]], 2)
    polynomial_test()
