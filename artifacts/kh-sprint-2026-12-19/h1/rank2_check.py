"""Small exact checks of the pivot reductions. No numerical libraries or seed."""

from itertools import combinations, product
from functools import cache
from collections import Counter


def dot(x, y):
    return (x & y).bit_count() & 1


def phase(x):
    return 1 - 2 * x


def transform(f):
    a = list(f)
    h = 1
    while h < len(a):
        for x in range(len(a)):
            if not x & h:
                a[x], a[x + h] = a[x] + a[x + h], a[x] - a[x + h]
        h *= 2
    return a


def frequencies(f):
    return frozenset(i for i, t in enumerate(transform(f)) if t)


def fourier_components(F):
    return [frequencies([dot(x, u) for x in F]) for u in range(4)]


def span(S):
    out = {0}
    for s in S:
        out |= {s ^ t for t in out}
    return frozenset(out)


def period_free(F):
    return len(span(set().union(*fourier_components(F)))) == len(F)


def affine_component(F):
    return any(len(s - {0}) <= 1 for s in fourier_components(F)[1:])


def hadamard(F, G):
    n = len(F)
    H = [[phase(dot(x, y) ^ dot(F[x], G[y])) for y in range(n)] for x in range(n)]
    return all(
        sum(a * b for a, b in zip(H[i], H[j])) == 0
        for i, j in combinations(range(n), 2)
    )


def det(x, y):
    return dot(x, ((y & 1) << 1) | (y >> 1))


def slices(F, G):
    n = len(F)
    # F,G use determinant coordinates here.
    for i in (1, 2, 3):
        j, other = sorted({1, 2, 3} - {i})
        f = [det(x, i) for x in F]
        V = [t for t in range(n) if all(f[x] == f[x ^ t] for x in range(n))]

        def supp(i):
            return frequencies([det(x, i) for x in G])

        assert not (supp(i) & (set(V) - {0}))
        assert supp(j) & supp(other) <= set(V)
        classes = {}
        for y, v in enumerate(G):
            classes.setdefault(tuple(dot(y, t) for t in V), Counter())[v] += 1
        c = n // len(V)
        assert len(classes) == len(V)
        m = max(W[i] for W in classes.values())
        assert all(
            (W[j] + W[other]) * n == (G.count(j) + G.count(other)) * c
            for W in classes.values()
        )
        assert sum(
            (W[i] + W[j]) * (W[i] + W[other]) for W in classes.values()
        ) == c * G.count(i)
        assert G.count(i) * n <= G.count(i) * (
            m * len(V) + G.count(j) + G.count(other)
        ) + G.count(j) * G.count(other)
        if G.count(i) == max(G.count(u) for u in (1, 2, 3)):
            assert 2 * m * n >= c * (2 * n - 3 * (G.count(j) + G.count(other)))


def layer_examples():
    # An explicit sequence of switches with no common periods.
    # W(x,y) changed by f(x)g(y)+A(x)B(y). For the second switch, the
    # first is a nonlinear relabeling of the columns.
    for k in (3, 5, 8):
        n = 1 << k
        mask = n // 2 - 1
        F = []
        G = []
        for x in range(n):
            f = x >> (k - 1)
            A = int((x & mask) == mask)
            g = int((x & mask) == mask)
            B = (x >> (k - 1)) ^ g
            F.append(f + 2 * A)
            G.append(g + 2 * B)
        assert period_free(F) and period_free(G)
        assert hadamard(F, G)
        G = [(y >> 1) + 2 * (y & 1) for y in G]
        slices(F, G)
        slices(G, F)
        print(
            "two switches, order",
            n,
            "label counts",
            sorted(Counter(F).items()),
            sorted(Counter(G).items()),
        )


def terminal():
    """Exhaust every F,G with F(0)=G(0)=0 and no periods at order 8.
    Cutting branches by the forbidden Fourier differences is exact.
    """
    n = 8
    count = 0
    for symbols in product(range(4), repeat=n - 1):
        G = (0,) + symbols
        if len(set(G)) < 3 or not period_free(G):
            continue
        support = fourier_components(G)
        forbidden = [{u for u in (1, 2, 3) if h in support[u]} for h in range(n)]
        F = [0] * n

        def extend(x):
            if x == n:
                if len(set(F)) >= 3 and period_free(F):
                    yield tuple(F)
                return
            bad = {F[z] ^ u for z in range(x) for u in forbidden[z ^ x]}
            for v in range(4):
                if v not in bad:
                    F[x] = v
                    yield from extend(x + 1)

        for F0 in extend(1):
            assert hadamard(F0, G)
            assert len(set(F0)) == len(set(G)) == 4
            assert affine_component(F0) and affine_component(G)
            G1 = [(y >> 1) + 2 * (y & 1) for y in G]
            slices(F0, G1)
            slices(G1, F0)
            count += 1
    assert count == 2688
    print(
        "order-eight terminal rank-two, zero at origins",
        count,
        "checked slices both ways",
    )


def vector(mask, n):
    return tuple((mask >> i) & 1 for i in range(n))


@cache
def flats(k):
    n = 1 << k
    subs = {frozenset([0])}
    for h in range(1, n):
        subs |= {span(V | {h}) for V in subs}
    return {frozenset(x ^ t for x in V) for V in subs for t in range(n)}


@cache
def hits(k, r):
    # A particular deterministic greedy list, only for these small tests.
    left = {A for A in flats(k) if len(A) >= 1 << (k - r)}
    out = []
    while left:
        x = max(range(1 << k), key=lambda x: sum(x in A for A in left))
        out.append(x)
        left = {A for A in left if x not in A}
    return tuple(out)


def valid_products(U):
    n = len(U)
    for mask in range(1, 1 << n):
        B = vector(mask, n)
        parents = list(range(n))

        def root(x):
            while parents[x] != x:
                x = parents[x]
            return x

        for x, z in combinations(range(n), 2):
            if sum(a * b * s for a, b, s in zip(U[x], U[z], B)):
                parents[root(x)] = root(z)
        groups = sorted(set(map(root, range(n))))
        for row_mask in range(1, 1 << len(groups)):
            A = tuple((row_mask >> groups.index(root(x))) & 1 for x in range(n))
            yield A, B


def switches():
    # Exhaust 2+1 bit coordinate splits. Weight-0 first switches allowed.
    p, q = 2, 1
    k = p + q
    n = 1 << k
    sizes = Counter()
    for fmask, gmask in product(range(1 << (1 << p)), range(1 << (1 << q))):
        f, g = vector(fmask, 1 << p), vector(gmask, 1 << q)

        def a(x):
            return x & ((1 << p) - 1)

        def d(y):
            return y >> p

        U = [
            [phase(dot(x, y) ^ (f[a(x)] & g[d(y)])) for y in range(n)] for x in range(n)
        ]
        for A, B in valid_products(U):
            sizes["valid"] += 1
            As = [tuple(A[u + (b << p)] for b in range(1 << q)) for u in range(1 << p)]
            Bs = [tuple(B[c + (v << p)] for c in range(1 << p)) for v in range(1 << q)]
            H = span(set().union(*map(frequencies, Bs)))
            K = span(set().union(*map(frequencies, As)))
            h, j = len(H).bit_length() - 1, len(K).bit_length() - 1
            assert any(
                A[u + (b << p)] and B[c + (v << p)]
                for u, v, b, c in product(
                    hits(p, p - h), hits(q, q - j), hits(q, j), hits(p, h)
                )
            )
    assert sizes["valid"] == 52288
    print("four-list switch detections", sizes["valid"])


def shifts():
    # h=12, use F_128 with modulus X^7+X+1.
    def mul(a, b):
        c = 0
        while b:
            if b & 1:
                c ^= a
            b >>= 1
            a <<= 1
            if a & 128:
                a ^= 131
        return c

    h = 12
    q = 128
    T = [0] * (1 << h)
    for a in range(q):
        if a:
            z = 1
            for _ in range(q - 1):
                z = mul(z, a)
            assert z == 1
        for b in range(q):
            z = 0
            for i in range(h):
                z |= (b & 1) << i
                b = mul(a, b)
            T[z] += 1
    maxbias = max(map(abs, transform(T)[1:]))
    assert 10 * maxbias <= sum(T)
    print(
        "shifts", sum(T), "support", sum(bool(x) for x in T), "bias numerator", maxbias
    )


def sampler():
    # One explicit, independently scrambled pair of parameter spaces.
    # Enumerate a good choice of the four rank maps for r=2,s=2,h=3.
    n = 7

    def lin(rows, x):
        return sum(dot(t, x) << i for i, t in enumerate(rows))

    def S(u):
        return lin([1, 2, 4, 8, 16, 7, 29], u)

    def T(v):
        return lin([16, 3, 28, 4, 2, 1, 8], v)

    def X(x):
        return lin([35, 66, 8, 16, 1], x)

    def Y(y):
        return lin([3, 8, 32, 64, 16], y)

    def find_map(phi):
        assert len({phi(u) for u in range(32)}) == 32
        kernel = {u for u in range(32) if phi(u) & 3 == 0}
        R = next(
            M
            for M in combinations(range(1, 32), 3)
            if len({lin(M, u) for u in kernel}) == 8
        )
        return lambda u: lin(R, u)

    R = find_map(lambda u: X(S(u)))
    Q = find_map(lambda v: Y(T(v)))
    C = Counter()
    for t in range(8):
        A = [
            (X(S(u)), Y(T(v)))
            for u, v in product(range(32), repeat=2)
            if R(u) ^ Q(v) == t
        ]
        assert len(A) == 1 << n
        C.update(A)
        for a, b in product(range(4), repeat=2):
            B = [(x >> 2, y >> 2) for x, y in A if (x & 3, y & 3) == (a, b)]
            assert len(B) == len({x for x, y in B}) == len({y for x, y in B}) == 8
    assert len(C) == 1024 and max(C.values()) == 1
    print(
        "sampler good maps, addresses per shift", 1 << n, "permutations checked", 8 * 16
    )


if __name__ == "__main__":
    sampler()
    shifts()
    terminal()
    layer_examples()
    switches()
