"""Exact independent checks for the positive-vector uniform cap review."""

from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
from math import lcm


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def mul(P, w):
    return tuple(dot(row, w) for row in P)


def error(P, w, target):
    return sum((a-b)**2 for a, b in zip(mul(P, w), target, strict=True))


def det(P):
    (a, b), (c, d) = P
    return a*d - b*c


def shear(h, q, A, th):
    # One low and two high rows. Form actual books by solving D w = v.
    L = 10*h*h
    a = [1+Q(j, L) for j in range(h-1)] + [Q(2)]
    b = [(1+x)/2 for x in a[:-1]] + [Q(3)]
    s = dot(a, b)/dot(a, a)
    S = [1+Q(j, q-1) for j in range(1, q)]
    lam = 3*th/(A*A-18)
    D = ((A/2, -A/2), (A/12, A/4))
    assert det(D) == A*A/6

    def private(x, y):
        r, t = D
        w = ((t[1]*x-r[1]*y)/det(D), (r[0]*y-t[0]*x)/det(D))
        assert mul(D, w) == (x, y) and max(map(abs, w)) <= A
        return w

    def shared(M):
        U = tuple(tuple(dot(row, col) for col in zip(*D)) for row in M)
        assert max(abs(x) for row in U for x in row) <= A
        return U

    V = [private(x, y) for x, y in zip(a, b)]
    W = [private(3*t/2, 3*s*t/2 + (min(th, t)/lam if th else 0)) for t in S]
    U = shared(((1+s*lam/2, -lam/2), (1-s*lam/2, lam/2)))
    assert (det(U) == 0) == (th == 0)
    for t in (0, (1+Q(2, 300*L))/(10**5*L**3)):
        T = shared(((1+t, 3), (1, 6)))
        assert T[1] == (A, A) and mul(T, private(0, 1)) == (3, 6)
        for x, y, w in zip(a, b, V):
            assert mul(T, w) == ((1+t)*x+3*y, x+6*y)
    d1 = sum(error(U, w, (x, x)) for x, w in zip(a, V))
    d2 = sum(error(U, w, (t, 2*t)) for t, w in zip(S, W))
    assert 2*d1 == lam**2 * sum((y-s*x)**2 for x, y in zip(a, b))
    assert 2*d2 == sum(max(0, t-th)**2 for t in S)


def partitions(n, limit):
    # Insert the next item into an existing group or create the last group.
    if not n:
        yield ()
        return
    for blocks in partitions(n-1, limit):
        for i, block in enumerate(blocks):
            yield blocks[:i] + (block+(n-1,),) + blocks[i+1:]
        if len(blocks) < limit:
            yield blocks + ((n-1,),)


def scalar(m):
    # Units of 1/m after translation. Include nonconsecutive groups.
    unit = lcm(*range(1, m+2))

    def costs(points):
        @cache
        def sse(group):
            y = [points[i] for i in group]
            return sum(a*a for a in y)*unit - sum(y)**2*(unit//len(y))

        best = {}
        for groups in partitions(len(points), len(points)):
            value = sum(map(sse, groups))
            j = len(groups)
            best[j] = min(best.get(j, value), value)
        return best

    pts = list(range(1, m+1)) + [2*m]
    V, minus, low = map(costs, (pts, pts[1:], pts[:-1]))
    for i in range(1, (m+1)//2+1):
        assert V[i] > minus[i] + unit
    for j in range((m+1)//2, m+1):
        assert V[j] == low[j-1]
    for size in (m, m+1):
        for i in range(1, size//2+1):
            j = size-i
            old = Q(5*(V[i]+V[j]), m*m*unit)
            new = Q(5*(minus[i]+unit+low[j-1]), m*m*unit)
            assert new < old
            if (m, i, j) == (3, 2, 2):
                assert (old, new) == (Q(20, 9), Q(35, 18))
                print(f"q=4, p=2, split 2+2, disjoint {old}, shared {new}")


def mixed(q):
    # p=h=2. Fix L1 by row and column symmetry. The two row targets
    # each run through the full set of q distinct second multipliers.
    labels = ((1, 1), (2, 2), (4, 7), (11, 20))
    S = [1+Q(j, q-1) for j in range(1, q)] + [Q(3)]
    Y = [(c, 2*c) for c in S]*2
    N = len(Y)
    parts = list(partitions(N, q))
    best, winners = None, []
    for rest in permutations((1, 2, 3)):
        if rest[0] == 1:
            continue
        order = (0,) + rest
        rows = [tuple(zip(labels[i], labels[j])) for i, j in (order[:2], order[2:])]
        weights = [q-1 if j < 2 else 1 for j in order]

        @cache
        def fit(group):
            # Orthogonalize the design columns and project onto each one.
            x, v = zip(*(r for k in group for r in rows[k//q]))
            y = tuple(a for k in group for a in Y[k])
            alpha = Q(dot(x, v), dot(x, x))
            u = [b-alpha*a for a, b in zip(x, v)]
            assert dot(u, x) == 0 and dot(u, u) > 0
            t = dot(y, u)/dot(u, u)
            w = (dot(x, y)/dot(x, x) - alpha*t, t)
            return sum(error(rows[k//q], w, Y[k]) for k in group), w

        for blocks in parts:
            loss = sum(fit(g)[0] for g in blocks)/N
            if best is None or loss < best:
                best, winners = loss, []
            if loss == best:
                words = {k: fit(g)[1] for g in blocks for k in g}
                winners.append((rows, weights, words))

    values = []
    for rows, weights, words in winners:
        indices = tuple(product(range(2), repeat=3))

        def shift(direction, step):
            return [[[rows[i][a][j]+step*direction.get((i, a, j), 0)
                      for j in range(2)] for a in range(2)] for i in range(2)]

        def loss(P):
            return sum(error(P[k//q], words[k], y) for k, y in enumerate(Y))/N

        # With the fitted words held fixed the objective is quadratic.
        g = {u: (loss(shift({u: 1}, 1))-loss(shift({u: 1}, -1)))/2 for u in indices}
        mass = {(i, a, j): weights[2*i+j] for i, a, j in indices}
        h2 = N*sum(g[u]**2/mass[u] for u in indices)
        values.append(h2)
        assert h2 > 0
        if q > 2:
            assert h2 < N*dot(g.values(), g.values())
            print(f"q={q} unweighted value {N*dot(g.values(), g.values())}")
        E = {u: -N*g[u]/(h2*mass[u]) for u in indices}
        R = loss(shift(E, 1))-best+1
        assert R > 0
        for t in (Q(1, 2**16), Q(1, 2**220)):
            P = shift(E, t)
            first = sum(mass[i, a, j]*(P[i][a][j]-rows[i][a][j])**2
                        for i, a, j in indices)/N
            gap = best-loss(P)
            assert first == t*t/h2 and 0 < gap == t-R*t*t
            assert (1-2*R*t)**2 == 1-4*R*gap and 1-2*R*t > 0
    H2 = max(values)
    assert 0 < best < dot(S[:-1], S[:-1])/N
    print(f"p=h=2, q={q}, {4*len(parts)} choices, minimizers={len(winners)}, C={best}, H^2={H2}")
    return best, H2


eps = Q(1, 2**180)
cases = list(product((2, 4, 9), (2, 5), (Q(8), Q(83, 10), Q(10**6)),
                     (Q(0), eps, Q(3, 2), 2-eps, Q(2))))
for args in cases:
    shear(*args)
print(f"{len(cases)} shear checks, including a singular row and tiny positive spacings")
for size in range(3, 10):
    scalar(size)
print("Both scalar claims and all permitted count splits, m=3..9, unrestricted partitions")
assert mixed(2) == (Q(1565, 7252), Q(4455805000, 5959274797))
assert mixed(3) == (Q(7085, 43512), Q(26969723434375, 55564278207228))
mixed(4)
print("Exact fixed-word changes and small quadratic roots at steps 2^-16 and 2^-220")
