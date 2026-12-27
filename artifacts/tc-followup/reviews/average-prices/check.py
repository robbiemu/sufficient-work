"""Small exact checks for the averaged price review. Python 3.11."""

from fractions import Fraction as F
from itertools import product
from math import isqrt


def sign(a, b):
    """Sign of a + b sqrt(2) with rational coefficients."""
    if b < 0:
        return -sign(-a, -b)
    if a >= 0:
        return int(a > 0 or b > 0)
    return int(2*b*b > a*a) - int(2*b*b < a*a)


rows = list(product(range(-2, 3), repeat=2))
table = {(0, 0, 0)}
for _ in range(2):
    table = {(a+x*x, b+x*y, d+y*y)
             for a, b, d in table for x, y in rows}
direct = {(x*x+y*y, x*r+y*s, r*r+s*s)
          for (x, y), (r, s) in product(rows, repeat=2)}
assert table == direct and len(table) == 90
assert sum(a*d == b*b for a, b, d in table) == 29
print("625 integer pairs, 90 distinct Grams, 29 singular")


def block_ok(pi, gram, columns):
    if not pi:
        return not any(x for col in columns for x in col)
    a, b, d = gram
    (x, y), (r, s) = columns
    A, B, D = pi*pi*a-x*x-y*y, pi*pi*b-x*r-y*s, pi*pi*d-r*r-s*s
    return A >= 0 and D >= 0 and A*D >= B*B


K = (1, 1, 1)
M = ((F(1, 5), 0), (F(1, 5), 0))
assert block_ok(F(3, 5), K, M)
assert not block_ok(F(3, 5), K, (M[0], (F(1, 6), 0)))
assert not block_ok(0, K, M) and block_ok(0, K, ((0, 0), (0, 0)))
print("Singular block accepts a contraction and rejects kernel mismatch and zero-mass leakage")


def check_support(t):
    c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    ell = 1-c+s
    P, q = s/(2*ell), (c-s)/(2*ell)  # p = sqrt(2) P
    assert c*c+s*s == 1 and c > s > 0
    assert sign(2*c-2, (c+s)/2) > 0 and sign(c-2, c+s) > 0  # x/z, y/z
    assert sign(-1, 2*P) > 0 and sign(2*q+1, -2*P-q) > 0
    active = set()
    for a, b, d in table:
        det = isqrt(a*d-b*b)
        assert det*det == a*d-b*b
        # Max over both orientations, squared. Compare to (A+B sqrt(2))^2.
        linear_sq = 4*(2*P*P*a + q*q*d + 2*P*q*(b+det))
        A, B = a+(2*q+1)*d-1, 2*P*(1-d)
        assert sign(A, B) >= 0
        gap = sign(A*A + 2*B*B - linear_sq, 2*A*B)
        assert gap >= 0
        if not gap:
            active.add((a, b, d))
    assert active == {(1, 0, 0), (0, 0, 1), (1, 1, 1), (1, 0, 1)}
    print(f"tan(theta/2) = {t}, c = {c}, s = {s}, all 90 bounds, four tight")


for tangent in (F(1, 100), F(1, 10), F(1, 5), F(2, 5)):
    check_support(tangent)


def mm(A, B):
    assert len(A[0]) == len(B)
    return [[sum(x*y for x, y in zip(row, col, strict=True))
             for col in zip(*B, strict=True)] for row in A]


def invertible(A):
    rows = [list(map(F, row)) for row in A]
    for j in range(len(rows)):
        pivot = next(i for i in range(j, len(rows)) if rows[i][j])
        rows[pivot], rows[j] = rows[j], rows[pivot]
        for i in range(j+1, len(rows)):
            scale = rows[i][j]/rows[j][j]
            if scale:
                rows[i] = [x-scale*y for x, y in zip(rows[i], rows[j], strict=True)]


# k = 26. Orthogonal restoration O, rank-one target C, full-rank A and B.
O = [[F(3, 5), F(-4, 5)], [F(4, 5), F(3, 5)]]
L = list(zip(*O))
Z = [[2, -2], [-1, 1]]
T = [[F(x, 4) for x in row] for row in Z]
C = mm(O, T)
I = [[int(i == j) for j in range(26)] for i in range(26)]
A = I[:2]
B = C + [[1, 0], [0, 1]] + [[0, 0]]*22
X = [[F(a == j//12, 2) for j in range(26)] for a in range(2)]
Y = []
for row in T:
    Y.extend([[x/2 for x in row]]*4)
    Y.extend([[F(s, 2)]*2 for s in (1, 1, -1, -1)*2])
Y.extend([[1, 0], [0, 1]])
G = mm(O, X) + I[-2:]
for j in range(24):
    if j not in (0, 12):
        G.append(I[j][:24] + [-x for x in Y[j]])
invertible(G)
assert mm(mm(L, A), G) == X and mm(G, Y) == B and mm(X, Y) == T


def check_mode(active):
    samples = []
    target = [[x*active for x in row] for row in Z]
    for on, hot, threshold in product(range(2), range(2), range(4)):
        U, V = [[0]*26 for _ in range(2)], []
        for a in range(2):
            U[a][12*a:12*a+4] = [on]*4
            V.extend([[(1-on)*int(threshold < abs(x))*((x > 0)-(x < 0))
                       for x in Z[a]]]*4)
            for level, direction, slot in product((1, 2), (1, -1), (0, 1)):
                hit = slot == hot
                U[a][len(V)] = int(hit)
                V.append([direction*int(hit == (direction*x >= level)) for x in target[a]])
        V.extend([[1, 0], [0, 1]])
        assert mm(U, V) == target
        samples.append(U + V)
    for i, row in enumerate(X + Y):
        for j, mu in enumerate(row):
            values = [draw[i][j] for draw in samples]
            assert -1 <= mu <= 1
            assert all(mu//1 <= x <= -((-mu)//1) for x in values)
            assert F(sum(values), len(samples)) == mu
    return mm(O, target)


W, zero = check_mode(1), check_mode(0)
assert all(F(W[a][i] + 3*zero[a][i], 4) == C[a][i] for a, i in product(range(2), repeat=2))
for i in range(2):
    loss = sum((W[a][i]-C[a][i])**2 + 3*(zero[a][i]-C[a][i])**2 for a in range(2))/4
    assert loss == F(15, 16)
print("26 by 26 invertible lift, two modes of 16 draws, 104 scalar means per mode, losses 15/16")
