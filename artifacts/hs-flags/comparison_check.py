"""python3 -B artifacts/hs-flags/comparison_check.py

Check the raw block equations of comparison.md, with no solver or rounding.
Use modular rank only as a lower bound, and exhibit a full null basis over Q.
Only selected blocks are materialized. Parameters f=1,2 exercise padding at
orders too small for the asymptotic choice of f to be positive.
"""

from fractions import Fraction
from itertools import product
from math import sumprod


def walsh(i, j):
    return (-1)**((i & j).bit_count() % 2)


def skew(d):
    if d == 1:
        return [[1]]
    h = skew(d // 2)
    return [r + r for r in h] + [[-v for v in r] + list(r) for r in zip(*h)]


def transposed(matrix):
    return list(zip(*matrix))


def check_table(matrix):
    d = len(matrix)
    assert {abs(x) for r in matrix for x in r} == {1}
    assert all(sumprod(x, y) == d * (i == j)
               for i, x in enumerate(matrix) for j, y in enumerate(matrix))


def rank_lower(matrix):
    # A nonzero minor modulo 65537 is nonzero over the rationals.
    rows = {}
    for row in matrix:
        for j in range(len(row)):
            x = row[j] % 65537
            if not x:
                continue
            if j not in rows:
                inv = pow(x, -1, 65537)
                rows[j] = [v * inv % 65537 for v in row]
                break
            row = [(v - x * y) % 65537 for v, y in zip(row, rows[j])]
    return len(rows)


def check(A, B, f):
    d = len(A)
    W = [[walsh(i, j) for j in range(d)] for i in range(d)]
    S = skew(d)
    for table in (A, B, W, S):
        check_table(table)
    assert all(S[i][j] + S[j][i] == 2 * (i == j) for i, j in product(range(d), repeat=2))
    x, z, h, u, p, q, s, g = 0, 1, 2, 3, 4, 5, 6, 10
    slots = [(r, c, b) for r, c, b in product(range(11), range(2), range(2))]
    columns = [(i, j) for i, (r, _, _) in enumerate(slots)
               for j in range(1 if r == u else f if r == g else d)]
    eqs = []

    def equation(terms, indices=range(d)):
        # Map register, copy -> signed raw Hadamard. Unused slots cancel.
        coeffs = {(r, c): (sign, H) for r, c, sign, H in terms}
        assert len(coeffs) == len(terms)
        eqs.append(([coeffs.get((r, c), ((-1)**b, W)) for r, c, b in slots], indices))

    for k in range(-1, 22):
        eqs.append(([((-1)**(b + (2*r+c == k)), W) for r, c, b in slots], range(d)))
    for r in range(11):
        equation([(r, 0, 1, W), (r, 1, -1, W)])
    equation([(x, 0, 1, W)], range(1, d))
    for src, dst, H, G in [(x, z, A, B), (z, h, transposed(A), transposed(B))]:
        equation([(dst, 0, 1, S), (dst, 1, 1, transposed(S)),
                  (src, 0, -1, H), (src, 1, 1, G)])
    equation([(u, 0, 1, W), (h, 0, -1, W)], [0])
    for src, dst in [(u, p), (p, q), (q, s)]:
        equation([(dst, 0, 1, S), (dst, 1, 1, transposed(S)),
                  (src, 0, -1, W), (src, 1, -1, W)])
    for r in (s+1, s+2, s+3):
        equation([(r, 0, 1, W), (s, 0, -1, W)])
    assert len(slots) == len(eqs) == 44
    # Outer Walsh factors on the selected inner input and output both equal 1.
    matrix = [[blocks[i][0] * blocks[i][1][k][j] for i, j in columns]
              for blocks, indices in eqs for k in indices]
    assert {abs(x) for row in matrix for x in row} == {1}
    assert rank_lower(matrix) == len(columns) - f - 1
# Work before dividing by d * delta. Separate directions are integral.
    D = [[(v-w)//2 for v, w in zip(a, b)] for a, b in zip(A, B)]
    delta = sum(sum(row)**2 for row in D)
    dz = [sum(row) for row in D]
    dh = [sumprod(row, dz) for row in transposed(D)]
    assert sum(dh) == delta
    main = [[1]*d, dz, dh, [delta], [delta]*d, [d*delta] + [0]*(d-1)]
    main += [[d*delta]*d for _ in range(4)] + [[0]*f]
    vec = [main[slots[i][0]][j] for i, j in columns]
    assert all(sumprod(r, vec) == 0 for r in matrix)
    for k in range(f):
        payload = [int(slots[i][0] == g and j == k) for i, j in columns]
        assert sum(payload) == 4
        assert all(sumprod(r, payload) == 0 for r in matrix)
    # Doubling adds one unchanged copy of every selected slot.
    scale = max(1, d*delta)
    assert max(map(abs, vec)) == scale
    norm2 = Fraction(2*sumprod(vec, vec), scale**2)
    assert 8*d <= norm2 <= 48*d
    full = 2*sum(abs(v) == scale for v in vec)
    if delta:
        assert full >= 32*d
    else:
        assert full == 8*d == 2*sum(v != 0 for v in vec)
    return delta, len(columns), full


if __name__ == "__main__":
    R = [[1 - 2*(i == j) for j in range(4)] for i in range(4)]
    swapped = [R[1], R[0], *R[2:]]
    flipped = [[-v for v in R[0]], *R[1:]]
    W8 = [[walsh(i, j) for j in range(8)] for i in range(8)]
    S8 = skew(8)
    H8 = [[v*(-1)**(j == 2) for j, v in enumerate(row)] for row in S8]
    cases = [(R, R, 0), (swapped, R, 1), (flipped, R, 1), (S8, W8, 2), (H8, W8, 2)]
    result = [check(*case) for case in cases]
    assert [t[0] for t in result] == [0, 0, 4, 0, 8]
    print("delta, selected columns, peak copies", result)
