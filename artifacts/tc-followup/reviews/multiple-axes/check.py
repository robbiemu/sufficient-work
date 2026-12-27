"""Independent rational controls for conditional shared ternary rounding."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, floor, isqrt

if not __debug__:
    raise RuntimeError("these checks require assertions")


def tr(A):
    return list(zip(*A, strict=True))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def mul(A, B):
    return [tuple(dot(row, column) for column in tr(B)) for row in A]


def rotation(n, i, j, c=Q(3, 5), s=Q(4, 5)):
    assert c*c + s*s == 1
    A = [[int(a == b) for b in range(n)] for a in range(n)]
    A[i][i] = A[j][j] = c
    A[i][j], A[j][i] = s, -s
    return A


def partition(*cuts):
    points = sorted({0, 1, *cuts})
    assert points[0] == 0 and points[-1] == 1
    return zip(points, points[1:])


def price(T):
    return sum(abs(x) - x*x for row in T for x in row)


def witness(p, q):
    # Two overlapping extra rows and a duplicate of the third pivot.
    assert 2*p + q == 1
    tail = [(1, 1, 0), (1, -1, 0), (0, 0, 1)]
    F = [(1, 0, 0), (0, 1, 0), (0, 0, 1)] + tail
    alpha = (p, p, q)
    X = [(i*p, j*p, k*q, 0) for i, j, k in F]
    a, b = 1/(9*p), 1/(18*q)
    Y = [(a, 0, a, a, 0), (0, a, a, -a, 0), (b, b, 2*b, 0, 0),
         tuple(Q(x, 2) for x in (-1, -1, 1, 0, 1))]
    T = mul(X, Y)
    assert all(dot(row, Y[3]) == 0 for row in Y[:3])
    assert all(dot(y[:3], y[:3]) + dot(row, y[:3])**2 <= 1
               for y in tr(Y) for row in tail)
    # Both probability triples use the same supplied pair and three outer turns.
    L = rotation(6, 0, 5)
    R = mul(rotation(5, 0, 1), rotation(5, 2, 4))
    H = [(1, 0, 1, 2), (0, 1, 0, 1), (0, 0, 1, 0), (0, 0, 0, 1)]
    Hi = [(1, 0, -1, -2), (0, 1, 0, -1), (0, 0, 1, 0), (0, 0, 0, 1)]
    X0 = [row + (0,) for row in F]
    Y0 = [tuple(Q(x,18) for x in row) for row in
          [(2, 0, 2, 2, 0), (0, 2, 2, -2, 0), (1, 1, 2, 0, 0)]] + [Y[3]]
    A, B = mul(tr(L), mul(X0, Hi)), mul(H, mul(Y0, R))
    scale = (p, p, q, Q(1))
    G = [tuple(x*y for x, y in zip(row, scale)) for row in H]
    Gi = [tuple(x/y for x in row) for row, y in zip(Hi, scale)]
    assert mul(G, Gi) == [tuple(int(i == j) for j in range(4)) for i in range(4)]
    assert mul(mul(L, A), G) == X and mul(Gi, mul(B, tr(R))) == Y
    assert mul(mul(L, mul(A, B)), tr(R)) == T
    assert mul(tr(T)[:2], tr(tr(T)[:2])) == [(Q(7,162), Q(1,162)), (Q(1,162), Q(7,162))]
    assert mul(tr(T)[2:], tr(tr(T)[2:])) == [(Q(8,81), 0, 0), (0, Q(6,81), 0), (0, 0, 0)]

    target = [x for row in X + Y + T for x in row]
    prices = [0]*4
    moment = [0]*len(target)
    total = count = 0
    for j, prob in enumerate(alpha):
        # The two active intervals must be disjoint for sums, equal for differences.
        for t, end in partition(a, 2*a, b, 2*b, Q(1, 2)):
            i, h = int(t < a), int(a <= t < 2*a)
            V = [(i, 0, i, i, 0), (0, i, i if j == 1 else h, -h if j == 1 else -i, 0),
                 (int(t < b), int(t < b), int(t < 2*b), 0, 0),
                 tuple(x*int(t < Q(1, 2)) for x in (-1, -1, 1, 0, 1))]
            for u, stop in partition(p, q):
                U = [tuple(x*int(u < alpha[l]) for x in F[l]) + (0,) for l in range(3)]
                U.extend(row + (0,) if l == j else (0,)*4 for l, row in enumerate(tail))
                Z = mul(U, V)
                assert mul(tr(V), tr(U)) == tr(Z)
                w = prob*(end - t)*(stop - u)
                total += w
                count += 1
                values = [x for row in U + V + Z for x in row]
                for l, (x, y) in enumerate(zip(target, values, strict=True)):
                    assert type(y) is int and floor(x) <= y <= ceil(x)
                    moment[l] += w*y
                for l, row in enumerate(T):
                    for k, x in enumerate(row):
                        loss = w*(Z[l][k] - x)**2
                        prices[int(k >= 2)] += loss
                        prices[2 + int(l >= 2)] += loss
    assert moment == target and total == 1
    assert prices == [price(W) for W in (tr(T)[:2], tr(T)[2:], T[:2], T[2:])]
    assert prices == [Q(65, 81), Q(76, 81), Q(16, 27), Q(31, 27)]
    assert [(x, y) for x, y in product(range(2), repeat=2)
            if x == y and x+y <= 1] == [(0, 0)]
    print("p", p, p, q, "atoms", count, "bits", 2*4*(6+5), "losses and transpose", *prices)


def edges(row):
    return sum(abs(x-y) for x, y in combinations(row, 2))


def frame():
    return [tuple(int(i == j) - Q(1,5) for i in range(5)) for j in range(5)]


def four_rows():
    # One-sided bounds for the row-cost interpolation and nuclear deficits.
    eps = Q(1, 10**9)

    def lo(x):
        return isqrt(x // (eps*eps))*eps

    knots = [Q(0), Q(3,200), Q(1,25), Q(1,20)]
    values = [Q(447,100), Q(5), Q(526,100), Q(532,100)]
    for i, (x, g) in enumerate(zip(knots, values), 1):
        assert lo(20)*(1-x) + lo(12*x*(2-x)) >= g
        cap = i - sum(knots[:i])
        if i > 1:
            assert (i-1)*(lo(Q(5,4)) + eps) + lo(Q(5-i,4)) + eps <= cap
            assert i*(i-1) <= cap**2
    slopes = [(v-u)/(b-a) for a,b,u,v in zip(knots, knots[1:], values, values[1:])]
    assert slopes[0] > slopes[1] > slopes[2] > 0 and (5 + lo(33))/2 > values[-1]
    assert sum(values) == Q(401,20) < Q(9,2)*lo(20)
    assert Q(4,5) - 1/(20*lo(20)) > lo(Q(1,2)) + eps
    print("four-row certificate", sum(values))


def deletion():
    J = frame()
    # Turn two orthogonal centered directions into two empty coordinates.
    for N, signs in [(500, (1, 1, -1, -1, 0)), (600, (1, -1, 1, -1, 0))]:
        c, s = Q(N*N-1, N*N+1), Q(2*N, N*N+1)
        v = tuple(Q(x, 2) for x in signs)
        J = [tuple(x + (c-1)*dot(row, v)*y for x, y in zip(row, v)) for row in J]
        J.append(tuple(s*y for y in v))
    assert sum(map(edges, J)) < Q(401, 20)
    for N in (600, 500):
        c, s = Q(N*N-1, N*N+1), Q(2*N, N*N+1)
        z = J[-1]
        assert mul(tr(J), J) == frame() and min(dot(row, row) for row in J) == s*s
        assert s < 1 / Q(2*len(J)-9)
        factors = [dot(row, z)/(c*(1+c)) for row in J[:-1]]
        assert sum(map(abs, factors)) == Q(2, N) < Q(1, 2)
        K = [tuple(x + a*y for x, y in zip(row, z)) for row, a in zip(J, factors)]
        assert sum(map(edges, J)) - sum(map(edges, K)) >= edges(z)/Q(2)
        J = K
    assert J == frame()
    print("seven rows reduced to inclusion, cost", sum(map(edges, J)))


def copies():
    P = [row + (0,)*5 for row in frame()] + [(0,)*5 + row for row in frame()]
    J = mul(rotation(10, 0, 5, Q(39999,40001), Q(400,40001)), P)
    assert mul(tr(J), J) == P
    H = [tuple(block[i] - block[j] for block in (row[:5], row[5:])
               for i, j in combinations(range(5), 2)) for row in J]
    large = []
    for k in (0, 5):
        V = [row[k:k+5] for row in J]
        assert 20 < sum(map(edges, V)) < Q(401,20)
        large.append({i for i, row in enumerate(V) if dot(row, row) > Q(1,2)})
    assert len(large[0]) == len(large[1]) == 5 and large[0].isdisjoint(large[1])
    R = rotation(20, 0, 10)
    def l1(M):
        return sum(abs(x) for row in M for x in row)
    assert 128*(l1(R)-20) + l1(mul(H, R)) > l1(H)
    print("mixed copies, large rows", *[sorted(group) for group in large])
    for d in (1, 2, 3):
        u, v = Q(1, 2*d), Q(1, 128*d*d)
        assert 25*d*v*v < u*u and u*u + 5*v*v < Q(1,d*d)
        first = price([[u]*10*d, [v]*20*d])
        second = price([[Q(i,10*d*d) for i in range(1,10*d+1)]])
        assert first == 5 - Q(75,32*d) - Q(5,4096*d**3)
        assert second == Q(10*d+1,2*d) - Q((10*d+1)*(20*d+1),60*d**3)
        if d == 2:
            assert (first, second, v/20) == (Q(125435,32768), Q(553,160), Q(1,10240))
        print("copies", d, "bits", 2*(14*d)*(35*d), "endpoint", first, second, "gap >=", v/20)


if __name__ == "__main__":
    witness(Q(1,3), Q(1,3))
    witness(Q(2,5), Q(1,5))
    four_rows()
    deletion()
    copies()
