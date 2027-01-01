"""python3 -B artifacts/hs-flags/profile_check.py

Exact finite checks for spencer.md, profile.md and panel.md. The small
filters and mixed scores test identities with illustrative parameters.
They do not implement the capped signing algorithm, the asymptotic walk
or its work bound. At order 4096 the signs and switches are explicit.
"""

from fractions import Fraction as F
from itertools import product


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def walsh(i, j):
    return 1 - 2*((i & j).bit_count() % 2)


def transform(values):
    a = list(values)
    h = 1
    while h < len(a):
        for start in range(0, len(a), 2*h):
            for j in range(start, start+h):
                a[j], a[j+h] = a[j]+a[j+h], a[j]-a[j+h]
        h *= 2
    return a


def correction():
    n = 16
    A = [[walsh(i, j) for j in range(n)] for i in range(n)]
    B = [row[:] for row in A]
    B[0][:8] = [-1]*8
    cols = list(zip(*B))
    R = [[(dot(x, y) - n*(i == j))//2 for j, y in enumerate(cols)]
         for i, x in enumerate(cols)]
    for a in A:
        ab = [dot(a, b) for b in B]
        assert sum(map(abs, ab)) <= n + 2*8
        assert [dot(ab, b)-2*dot(a, r) for b, r in zip(cols, zip(*R))] == [n*v for v in a]
    assert list(map(sum, B)) == [0]*n
    assert list(map(sum, R)) == [-8]*n
    peak = max(abs(sum(a)) for a in A)//4
    assert peak == 4 and peak**2*n**2 == 4*sum(sum(r)**2 for r in R)
    return peak


def signed_score(v, live, bound):
    # One marked row of C diag(v), degree three. Work on U, zero elsewhere.
    n = len(v)
    indices = range(n)
    r = [v[j] if j < live else 0 for j in indices]
    scale = (1 - (1-dot(r, r)/bound)**3)/dot(r, r)
    P = [[(i == j < live) - scale*r[i]*r[j] for j in indices] for i in indices]
    trace = sum(dot(p, p) for p in P)
    marked = sum(dot(p, r)**2 for p in P)
    assert trace >= live-1 and 7*marked <= bound
    if n == 4:
        assert (trace, marked) == (F(65, 64), F(1, 128))

    # A scalar Taylor score with tau=1, b=16, plus the negative motion cost.
    w = [a*a for a in v]
    x = [F(walsh(1, j), 64) for j in indices]
    h = [a*walsh(1, j) for j, a in enumerate(v)]
    z = [a*b for a, b in zip(w, x)]
    # Profile's fourth moment bound and the three mean estimates
    # before weighting, with the actual largest weight on U and |J|=1.
    mass, largest = sum(w[:live]), max(w[:live])
    R = 1 if n == 4 else 2
    assert n*dot(w, w) <= R and n*mass**2 <= R*live
    assert sum(dot(h, p)**2 for p in P) <= mass
    assert sum(a*dot(p, p) for a, p in zip(w, P)) >= mass - largest
    assert sum(dot(z, p)**2 for p in P) <= largest*mass

    def score(signs):
        g = [dot(p, signs) for p in P]
        t = sum(a*b*b for a, b in zip(w, g))
        return 4*dot(h, g)**2 - 8*t + 12*16**2*dot(z, g)**2 - dot(g, g)/n

    # Quadratic singleton expansion vs exhaustive fair-sign mean.
    blocks = [[int(i == j) for j in indices] for i in indices]
    mean = sum(map(score, blocks))
    assert sum(map(score, product((-1, 1), repeat=n))) == 2**n*mean
    while len(blocks) > 1:
        # Fix alternating sibling orientations, try both global reversals.
        pairs = list(zip(blocks[::2], blocks[1::2]))
        trials = [[[a + s*(-1)**j*b for a, b in zip(left, right)]
                   for j, (left, right) in enumerate(pairs)]
                  for s in (-1, 1)]
        costs = [sum(map(score, trial)) for trial in trials]
        assert sum(costs) == 2*sum(map(score, blocks))
        blocks = trials[costs.index(min(costs))]
    xi, = blocks
    assert set(map(abs, xi)) == {1} and score(xi) < mean
    return n


def check_switch(n, columns, rows, target):
    # A pair's product changes only when exactly one row is switched.
    # Its XOR difference then lies outside the subgroup below, where the
    # column sum vanishes. This checks the Gram matrix without storing it.
    sums = transform(int(j in columns) for j in range(n))
    subgroup = {i ^ target for i in rows}
    assert all((i ^ j) in subgroup for i in subgroup for j in subgroup)
    assert all(abs(a) == len(columns)*(i in subgroup) for i, a in enumerate(sums))
    assert len(rows)*len(columns) == n
    return sums


def mixtures():
    n = 4096
    # High bit b, then z_1 through z_11 in increasing low-bit order.
    T = {b | z for b in (0, 2048) for z in [0] + [1 << j for j in range(10)]}
    g = 1024 | 31
    odd = sum(1 << i for i in range(0, 10, 2))  # z_1, z_3, ..., z_9
    s = [walsh(j, g if j & 2048 else 0)*walsh(j & odd, j >> 1) for j in range(n)]
    full = transform(s)
    part = transform(s[j] if j in T else 0 for j in range(n))
    tail = transform(0 if j in T else s[j] for j in range(n))
    assert all(a == b+c for a, b, c in zip(full, part, tail))
    peaks = tuple(max(map(abs, y)) for y in (full, part, tail))
    assert peaks == (64, 12, 76) and len(T) == 22
    assert F(n, n-len(T)) <= 2  # normalized tail fourth moment parameter

    # Agreement fixes the first term. For sign Hadamards within n edits,
    # majority.md (1) costs a factor 3 on the tail. Cauchy covers every
    # unit mixture. Bound 2 ln(4n) = 28 ln 2 using the atanh(1/3) series.
    bound = F(peaks[1]**2, len(T)) + F((3*peaks[2])**2, n-len(T))
    assert bound < 56*(F(1, 3)+F(1, 81)) < 56*F(1, 3)/(1-F(1, 9)) < len(T)

    # Drop agreement. One majority.md switch aligns this mask on T.
    target = 31
    columns = {j for j in range(2048) if walsh(j, g) == -1}
    rows = {target ^ a ^ b for a in (0, 2048) for b in (0, g)}
    check_switch(n, columns, rows, target)
    assert columns & T
    assert sum(s[j]*walsh(target, j)*(1-2*(j in columns)) for j in T) == len(T)
    return peaks, bound


def multiply(a, b):
    # GF(8) in the polynomial basis modulo z^3 + z + 1.
    result = 0
    while b:
        if b & 1:
            result ^= a
        a <<= 1
        if a & 8:
            a ^= 0b1011
        b >>= 1
    return result


def panel():
    b = 64
    n = b*b
    s = [walsh(j % b, j // b) for j in range(n)]
    output = transform(s)
    assert output == [b*v for v in s]
    edits = [0]*n
    used = set()
    for slope in range(6):
        def M(x):
            # Blocks B, B^T for multiplication by slope.
            transpose = sum(1 << k for k in range(3) if walsh(x, multiply(slope, 1 << k)) < 0)
            return multiply(slope, x >> 3) | (transpose << 3)

        columns = {x | (M(x) << 6) for x in range(1, b, 2)}
        rows = {(M(d) ^ a) | (d << 6) for d in range(b) for a in (0, 1)}
        assert len(columns) == 32 and used.isdisjoint(columns)
        used.update(columns)
        assert all(s[j] == 1 for j in columns)
        sums = check_switch(n, columns, rows, 0)
        for i in rows:
            output[i] -= 2*sums[i]
            edits[i] += len(columns)
    assert sum(edits) == 6*n and F(max(edits), n) == F(3, 64)
    assert output[0] == -5*b and output[1] == max(map(abs, output)) == 7*b
    return output[0]//b, output[1]//b


if __name__ == "__main__":
    print("normalized correction", correction())
    print("signed score orders", signed_score([F(1, 2)]*4, 2, 1),
          signed_score([F(j, 8) for j in (4, 3, 2, 1)]*2, 7, 8))
    print("full, observed, tail peaks and squared mixture bound", *mixtures())
    print("six switches, normalized target and peak", panel())
