"""python3.15 -B artifacts/hs-heavy/regions.py

Finite checks for intrinsic.md and its visible targets from charts.md.
Bit one is the low bit. Use planted coordinates, full spectra and dense scans.
No cover search, sampler, signing procedure or cost bound is tested.
"""
from fractions import Fraction
from itertools import combinations


def reduce_bit(x, pivots):
    while x and (k := x.bit_length()) in pivots:
        x ^= pivots[k]
    return x


def basis(words):
    pivots = {}
    for x in words:
        if y := reduce_bit(x, pivots):
            pivots[y.bit_length()] = y
    return pivots


def check_degree(points, missing, rank, degree):
    # Pack evaluations with missing points in the low bits. A reduced
    # monomial supported there is a polynomial vanishing on the data.
    span = basis(points)
    assert len(span) == rank and set(points).isdisjoint(missing)
    assert all(reduce_bit(x, span) == 0 for x in missing)
    labels = missing + points
    coordinates = [sum(1 << j for j, x in enumerate(labels) if x >> i & 1)
                   for i in range(rank)]
    ones = (1 << len(labels)) - 1
    pivots, hit = {}, 0
    for d in range(degree + 1):
        for factors in combinations(coordinates, d):
            word = ones
            for factor in factors:
                word &= factor
            if y := reduce_bit(word, pivots):
                pivots[y.bit_length()] = y
                if y < 1 << len(missing):
                    hit |= y
        # Distinct high pivots cannot cancel. The low pivots span all
        # vanishing evaluations, so hit records every separable point.
        assert hit == ((1 << len(missing))-1 if d == degree else 0)


def walsh(size, labels, weights):
    w = [0]*size
    for x, value in zip(labels, weights, strict=True):
        w[x] += value
    h = 1
    while h < size:
        for start in range(0, size, 2*h):
            for i in range(start, start + h):
                w[i], w[i+h] = w[i]+w[i+h], w[i]-w[i+h]
        h *= 2
    return w


def norm(size, labels, weights=None):
    w = walsh(size, labels, [1]*len(labels) if weights is None else weights)
    return Fraction(sum(map(abs, w)), size)


def sign(row, j):
    return 1 - 2*(row >> j & 1)


def table(rows, cols):
    n = len(rows)
    A = [sum(1 << j for j, x in enumerate(cols) if (y & x).bit_count() & 1)
         for y in rows]
    assert A[0] == 0 and all(not row & 1 for row in A)
    assert all((u ^ v).bit_count() == n//2 for u, v in combinations(A, 2))
    return A


def projection(A, B, a, local, freq):
    n, m = len(A), len(A)//2
    # Physical pivot. Retain all low-triple parities and interpolate
    # the higher triples linearly on 1,2,6. The swap misses this panel.
    J = [m, *range(1, 7)] + [v << (3*k) for k in range(1, a) for v in (1, 2, 6)]
    R = [1 << k for k in range(3*a)] + [m, m+1, m+2, m+4]
    S = [sum((row >> j & 1) << k for k, j in enumerate(J)) for row in A]
    assert len(set(S)) == n and len(basis(S[i] for i in R)) == len(J) == len(R)
    assert all(A[i] == B[i] for i in R) and len(basis(B)) == len(J)
    mask = sum(1 << j for j in J)
    assert all((u ^ v) & mask == 0 for u, v in zip(A, B, strict=True))
    # Two disjoint target hulls, each containing m physical rows.
    assert all(t & 1 == (i >= m) for i, t in enumerate(S))
    assert len(basis(S[:m])) == 3*a
    assert len(basis(t ^ S[m] for t in S[m:])) == 3*a+1
    assert norm(1 << len(J), S[m:]) == norm(n, local) <= 3
    j0 = m+28
    extension = norm(1 << len(J), S, [sign(row, j0) for row in A])

    # Equation (3) in the second region. Scale v by 2d and c,h by 2dn.
    # Each frequency has two physical representatives with opposite signs.
    Z = [i for i in range(m, n) if sign(A[i], j0) != sign(B[i], j0)]
    w = [sum(sign(A[i], j0)*(sign(A[i], j)-sign(B[i], j)) for i in Z)
         for j in range(n)]
    assert w[j0] == 2*len(Z) > 0
    c = [sum(sign(row, j)*t for j, t in enumerate(w)) for row in B]
    assert sum(c[i]*sign(B[i], j0) for i in Z)*2 == sum(t*t for t in w)
    h = walsh(n, local, c[m:])
    kernel = walsh(n, local, [1]*m)
    terms = [(freq[j % m], sign(B[m], j)*t) for j, t in enumerate(w) if t]
    assert h == [sum(kernel[x ^ p]*t for p, t in terms) for x in range(n)]
    holes = set(range(n)).difference(freq)
    assert len(holes) == m and any(h[x] for x in holes)
    return extension, sum(h[x] != 0 for x in holes)


def replay(a, swap):
    m = 1 << (3*a)
    n, r = 2*m, 6*a+1
    triple = (0, 1, 2, 4, 3, 6, 7, 5)
    linear = (0, 1, 2, 3, 5, 4, 7, 6)
    pi = [sum(triple[v >> k & 7] << k for k in range(0, 3*a, 3)) for v in range(m)]
    pred = [triple[v & 7] + sum(linear[v >> k & 7] << k for k in range(3, 3*a, 3))
            for v in range(m)]

    def columns(p):
        assert sorted(p) == list(range(m))
        assert all((x & 3 == 3) == (((v & 2) ^ (x & 6)).bit_count() & 1)
                   for v, x in enumerate(p))
        return [v + m*x + b*m*m for b in range(2) for v, x in enumerate(p)]

    original = columns(pi)
    if swap:
        pi[24], pi[40] = pi[40], pi[24]
    cols = columns(pi)
    T = range(3 << a, 4 << a)
    local = [y + m*(y in T) for y in range(m)]
    # Dual coordinates (v, pi(v), b). The switch bit is v_2 + pi_2 + pi_3.
    rows = list(range(m)) + [(m*m + m*y) ^ ((6*m+2) if y in T else 0) for y in range(m)]
    missing = [m*m + m*y for y in T]
    A, B = table(rows, cols), table(rows, columns(pred))
    # Full rank on both sides makes the two coordinate maps linear
    # isomorphisms onto the actual row and column spans.
    assert len(basis(A)) == len(basis(cols)) == r
    check_degree(rows, missing, r, 2*a)
    if swap:
        absent = [original[v + b*m] for b in range(2) for v in (24, 40)]
        check_degree(cols, absent, r, 2*a-1)
    row_norm = norm(1 << r, rows)
    col_norm = norm(1 << r, cols)
    assert row_norm <= 4
    freq = [x + m*(x & 3 == 3) for x in pred]
    extension, active = projection(A, B, a, local, freq)
    assert extension == row_norm + Fraction(1, m) <= row_norm**2
    extra = f"missing_cols=4 degree={2*a-1} " if swap else ""
    print(f"n={n} swap={swap} rank={r} norms={row_norm},{col_norm} "
          f"missing_rows={len(T)} degree={2*a} {extra}"
          f"panel={3*a+4} extension={extension} active_holes={active}/{m}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without Python optimization to enable assertions.")
    for a in (2, 3):
        for swap in (False, True):
            replay(a, swap)
