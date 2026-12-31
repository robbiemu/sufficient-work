"""Run with python3 -B. Exact finite geometry for avoidance.md and cutoff.md."""

from fractions import Fraction as F
from itertools import combinations


def two_sites():
    # A point (x,-x). At x=0 only site 0 is live, at x=2 only site 1.
    centers = 0, -2
    live, ends = {}, {}
    for x in (-2, 0, 2, 4):
        sites = [i for i, v in enumerate((x, -x)) if abs(v-centers[i]) <= 1]
        if sites:
            live[x] = x-2, x+2
        else:
            ends[x] = 0
    assert live == {0: (-2, 2), 2: (0, 4)} and set(ends) == {-2, 4}
    visits = 1/(1-F(1, 4))
    ends[-2], ends[4] = visits/2, visits/4
    assert sum(ends.values()) == 1 and sum(x*p for x, p in ends.items()) == 0
    quadratic = (visits+visits/2)*4
    assert quadratic == sum(x*x*p for x, p in ends.items()) == 8
    print("visits, endpoint probabilities, expected squared variation",
          visits, visits/2, *ends.values(), quadratic)


def walsh(i, j):
    return 1-2*((i & j).bit_count() & 1)


def dot(u, v):
    return sum(a*b for a, b in zip(u, v, strict=True))


def changed(n, m, q, s):
    # Work with raw columns on all n selected rows.
    t = 1 << ((m.bit_length()-1)//2)
    assert t*t == m
    k = (n-q*(m+1)-s)//2
    assert k >= 0 and q*(m+1)+2*k+s == n
    assert q*m+k+s <= n
    a = [[walsh(i, j) for i in range(n)] for j in range(n)]
    b = [[walsh(i % t, (i//t) % t)*a[j][i] if j < q*m else a[j][i]
          for i in range(n)] for j in range(n)]
    for j in range(n):
        for z in range(n):
            assert dot(b[j], b[z]) == n*(j == z)
            size = n//t if z//m == j//m < q else n*(z == j)
            assert abs(dot(a[j], b[z])) == size
    columns, coeff = [], []
    for j in range(0, q*m, m):
        columns += [a[j], *b[j:j+m]]
        coeff += [1, *[-F(dot(a[j], col), n) for col in b[j:j+m]]]
    for j in range(q*m, q*m+k):
        columns += [a[j], b[j]]
        coeff += [1, -1]
    columns += a[q*m+k:q*m+k+s]
    coeff += [0]*s
    assert len(columns) == len(coeff) == n
    assert dot(coeff, coeff) == 2*(q+k)
    assert all(dot(row, coeff) == 0 for row in zip(*columns, strict=True))
    assert sum(abs(v) <= F(1, t) for v in coeff) == q*m+s
    # Every changed block contains a complete scaled orthogonal basis.
    basis = b[:q*m]+a[q*m:q*m+k+s]
    assert len(basis) == n-(q+k)
    assert all(dot(col, col) == n for col in basis)
    assert not any(dot(x, y) for x, y in combinations(basis, 2))
    print("side, block, nullity, compulsory clears", n, m, q+k, q*m+s)


def pairings(mask):
    if mask == 0:
        yield ()
        return
    low = mask & -mask
    rest = mask ^ low
    while rest:
        nxt = rest & -rest
        pair = low | nxt
        for tail in pairings(mask ^ pair):
            yield (pair, *tail)
        rest ^= nxt


def fixed_strings():
    # Side 8, K=3. Take a required squared length between 4N*tau^2 and 2.
    # At least one pair must be forced set, any further pairs may be gray.
    n = 8
    tau = F(1, 16384)
    assert 4*n*tau**2 < F(1, 100) < 2
    worst = [0]*(1 << n)
    layouts = 0
    for i, j in combinations(range(n), 2):
        single = (1 << i) | (1 << j)
        for pairs in pairings(255 ^ single):
            layouts += 1
            for word in range(256):
                # Cost to clear the singletons and complete the cheapest pair.
                cost = (single & word).bit_count()+min((p & ~word).bit_count()
                                                        for p in pairs)
                worst[word] = max(worst[word], cost)
    counts = [sum(c <= e for c in worst) for e in range(3)]
    assert layouts == 420 and counts == [0, 0, 38]
    print("layouts, fixed strings at 0,1,2 errors", layouts, *counts)


def boundary():
    cases = 0
    for p in range(4, 17, 2):
        n, e = 2**p, int(2.0**(3*p/4))
        assert e**4 <= n**3 < (e+1)**4
        for k in range(n//4, n//2+1):
            d = n-2*k
            for m in (4**a for a in range(1, p//2+1)):
                if d*m < (e+1)*(m-1):
                    continue
                q = max(0, e+1-d)
                s = d-q*(m-1)
                assert q <= k and q*m <= e+1 and s >= 0
                assert q*(m+1)+2*(k-q)+s == n and q*m+s >= e+1
                cases += 1
    print("integer layouts through 65536", cases)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    two_sites()
    fixed_strings()
    for data in ((8, 4, 1, 1), (16, 4, 2, 2), (32, 16, 1, 1), (64, 4, 3, 1)):
        changed(*data)
    boundary()
