"""Run python3 -B artifacts/hs-structure/algebra_check.py.

Finite integer checks for kernel.md and two-stage.md. Use dense tables and
disclosed splits. No discovery, real selector or running-time test.
"""

from fractions import Fraction
from itertools import product
from math import comb, prod


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def apply(A, x):
    return [dot(row, x) for row in A]


def check_table(A):
    for i, row in enumerate(A):
        assert len(row) == len(A) and set(row) <= {-1, 1}
        assert all(dot(row, r) == 0 for r in A[:i])


def walsh(n):
    return [[(-1)**((i & j).bit_count()) for j in range(n)] for i in range(n)]


def tensor(A, B):
    return [[a*b for a in r for b in s] for r in A for s in B]


def packed(A, signs):
    # A diag(signs) A^T by the radix construction. Round from the top.
    n = len(A)
    radix = 8*n
    code = sum(s * sum(x*radix**(i*n) for i, x in enumerate(col))
                 * sum(x*radix**i for i, x in enumerate(col))
               for s, col in zip(signs, zip(*A)))
    result = []
    for j in reversed(range(n*n)):
        base = radix**j
        digit = (code + base//2)//base
        code -= digit*base
        result.append(digit)
    assert code == 0
    return result[::-1]


def kernel(U, S, Q, peaks):
    check_table(U)
    n = len(U)
    d = 2*n*n
    A = tensor(walsh(2), tensor(U, U))
    E, D = ([h*a*b for h in (1, -1) for a in f for b in f] for f in (S, Q))
    # Reconstruct from two fibers and one slice, up to overall signs.
    s, q = E[:n], D[:n]
    raw = [row[:n] for row in A[:n]]
    T = packed(list(zip(*raw)), q)
    L = packed(raw, s)
    assert (max(map(abs, T)), max(map(abs, L))) == peaks
    # The transpose gives nT. Form w = nx and check the full table action.
    diag = [q[i] if i == j else 0 for i in range(n) for j in range(n)]
    assert apply(zip(*A), diag + [0]*(n*n)) == T + T
    w = [s[i//n]*T[i] if e == 1 else 0
         for half in (E[:n*n], E[n*n:]) for i, e in enumerate(half)]
    z = apply(A, w)
    assert z == [n*l*q[i % n] for i, l in enumerate(L)] + [
        n*l*q[i//n] for i, l in enumerate(L)]
    c = apply(zip(*A), [a*b for a, b in zip(D, z)])
    assert c == [-d*t for t in w[n*n:]] + [d*t for t in w[:n*n]]
    assert all((u == 0 if e == 1 else t == 0) for t, u, e in zip(w, c, E))
    # v = w/M, K^2 = M^2/n. Check both boxes and the length numerator.
    M = max(peaks)
    assert max(map(abs, w)) <= M and max(map(abs, z)) <= n*M
    assert dot(w, w) == n**3
    counts = sum(abs(t) == M for t in w), sum(abs(t) == n*M for t in z)
    if M*M == n:
        assert counts == (n*n, d)
    if S == Q == [1]*n:
        assert counts == (n, 2*n)
    print("kernel n", n, "peaks nT nL", *peaks, "tight in out", *counts)


def kernels():
    f = [1, 1, 1, -1]
    kernel(walsh(4), f, f, (2, 2))
    Q, S = ([r[j] for r in walsh(4) for j in perm]
            for perm in (range(4), (0, 2, 3, 1)))
    kernel(walsh(16), S, Q, (4, 4))
    # Two nonsymmetric factors. The two different peaks can each dominate.
    U8 = [[(-1 if j == 1 else 1)*r[(j+1) % 8] for j in range(8)] for r in walsh(8)]
    U12 = [[1]*12] + [[1] + [1 if (i-j) % 11 in (1, 3, 4, 5, 9) else -1
                             for j in range(11)] for i in range(11)]
    for U, peaks in ((U8, (6, 4)), (U12, (6, 8))):
        assert U != [list(r) for r in zip(*U)]
        S, Q = ([-1 if i in neg else 1 for i in range(len(U))]
                for neg in ({0, 2}, {0, 1, 3}))
        kernel(U, S, Q, peaks)
    kernel(U12, [1]*12, [1]*12, (12, 12))


class Split:
    """Logical index i maps to physical rows[i] or cols[i], with signs."""

    def __init__(self, outer, children, swap=0):
        self.outer, self.children = outer, children
        K, L = len(children), len(children[0].A)
        d = K*L
        self.rows = list(range(d))
        self.rows[0], self.rows[swap] = swap, 0
        self.cols = [(j+swap) % d for j in range(d)]
        self.row_sign = [-1 if swap and i == swap else 1 for i in range(d)]
        self.sign = [-1 if swap and j % 3 == 0 else 1 for j in range(d)]
        self.A = [[0]*d for _ in range(d)]
        for i, r in enumerate(self.rows):
            y, a = divmod(i, K)
            for j, c in enumerate(self.cols):
                b, v = divmod(j, L)
                h = outer.A[a][b] * children[b].A[y][v]
                self.A[r][c] = self.row_sign[i]*h*self.sign[j]
        check_table(self.A)


class Leaf:
    def __init__(self, n):
        self.A = walsh(n)


def moments(x, p):
    u = [1] + [0]*p
    for t in x:
        u = [sum(comb(2*j, 2*k)*u[j-k]*t**(2*k) for k in range(j+1))
             for j in range(p+1)]
    return u


def select(node, X, weights, p):
    # weights[i][t] contains the p+1 coefficients of the cell functional.
    m, d = len(X), len(node.A)

    def outputs(mask):
        return [apply(node.A, [a*b for a, b in zip(x, mask)]) for x in X]

    def cost(Z):
        return sum(c*t**(2*j) for row, w in zip(Z, weights)
                   for t, f in zip(row, w) for j, c in enumerate(f))

    mean = sum(dot(moments(x, p), map(sum, zip(*w))) for x, w in zip(X, weights))
    if d <= 2:
        choices = [[1]] if d == 1 else [[1, 1], [1, -1]]
        assert sum(cost(outputs(s)) for s in choices) == len(choices)*mean
        mask = min(choices, key=lambda s: cost(outputs(s)))
    else:
        K, L = len(node.children), len(node.children[0].A)
        bank = [[x[j]*s for j, s in zip(node.cols, node.sign)] for x in X]
        pairs = list(product(range(m), range(L)))
        W = [[weights[i][r] for r in node.rows[y*K:(y+1)*K]] for i, y in pairs]
        U = [[] for _ in pairs]
        inner = []
        for b, child in enumerate(node.children):
            local = [[] for _ in X]
            end = (b+1)*L
            for (i, y), prefix, slot in zip(pairs, U, W):
                # Recompute product on the chosen prefix and all future inputs.
                rest = moments(prefix + bank[i][end:], p)
                f = list(map(sum, zip(*slot)))
                local[i].append([sum(f[j]*comb(2*j, 2*k)*rest[j-k]
                                     for j in range(k, p+1)) for k in range(p+1)])
            s, z = select(child, [x[b*L:end] for x in bank], local, p)
            inner.append(s)
            for (i, y), prefix in zip(pairs, U):
                prefix.append(z[i][y])
        outer, z = select(node.outer, U, W, p)
        mask = [0]*d
        for j, c in enumerate(node.cols):
            mask[c] = outer[j//L]*inner[j//L][j % L]
    Z = outputs(mask)
    assert set(mask) <= {-1, 1} and cost(Z) <= mean
    if d > 2:
        assert all(node.row_sign[y*K+a]*row[a] == Z[i][node.rows[y*K+a]]
                   for (i, y), row in zip(pairs, z) for a in range(K))
    return mask, Z


def recursive(node):
    d = len(node.A)
    X = [[(j*j + 3*i*j + i) % (5+i) - 2 for j in range(d)] for i in range(4)]
    W = [[(j ^ (i+1)) % 5 for j in range(d)] for i in range(4)]
    N = len(X)*d
    norms = [dot(x, x) for x in X]
    V = dot(norms, list(map(sum, W)))
    p = (4*N*(1+V)-1).bit_length()
    if d == 8:
        for x in X:
            values = [dot(x, s) for s in product((-1, 1), repeat=d)]
            assert [u*2**d for u in moments(x, p)] == [
                sum(v**(2*j) for v in values) for j in range(p+1)]
    B = [1 << (n-1).bit_length() for n in norms]
    D = 2*N*(2*p*max(B))**p
    coeffs = [[[0, D*w] + [0]*(p-2) + [(max(B)//b)**p] for w in row]
              for row, b in zip(W, B)]
    _, Z = select(node, X, coeffs, p)
    energy = sum(dot(w, [t*t for t in z]) for z, w in zip(Z, W))
    assert energy <= V
    assert all(max(map(abs, z))**2 <= 4*p*b <= 8*p*n for z, b, n in zip(Z, B, norms))

    # Separate sharp run. N is a power of two here, and ln 2 > 2/3.
    def numerator(k):
        return 3*N*prod(range(1, 2*k, 2))//2

    q = 1
    for k in range(2, (4*N-1).bit_length()+1):
        if numerator(k)**q < numerator(q)**k:
            q = k
    assert N & (N-1) == 0
    assert numerator(q)*3**q < (4*((4*N).bit_length()-1))**q
    U = 2*max(norms)**q
    coeffs = [[[0]*q + [(U+n**q-1)//n**q]]*d for n in norms]
    _, Z = select(node, X, coeffs, q)
    peak2 = max(Fraction(max(map(abs, z))**2, n) for z, n in zip(Z, norms))
    assert peak2**q <= numerator(q)
    print("recursive d", d, "p", p, "energy", energy, "fair", V,
          "sharp p", q, "max squared ratio", peak2)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    kernels()
    assert select(Leaf(1), [[-3]], [[[1, 2, 3]]], 2) == ([1], [[-3]])
    two = Leaf(2)
    four = Split(two, [two, two])
    eight = [Split(two, [four, four], swap=k) for k in range(4)]
    recursive(Split(two, [four, Split(two, [two, two], 1)], 3))
    recursive(Split(Split(two, [two, two], 2), eight, 5))
