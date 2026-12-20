"""Exact small near-Hadamard completion with all diagonal probes restored."""

from math import log, sqrt

d, g = 256, 64
t = g


def walsh(i, j):
    return (-1) ** ((i & j).bit_count())


def bent(z):
    return (-1) ** ((z & (z >> 1) & 85).bit_count())


s = [bent(j) for j in range(d)]
A = [[walsh(i, j) for j in range(d)] for i in range(d)]
B = [[A[i][j] * (bent(j % g) if t <= i < t + g else 1) for j in range(d)] for i in range(d)]
C = [row[:] for row in B]
for i in range(d):
    C[i][i] = A[i][i]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def defect(M):
    # Each sign row has squared norm d. Exact Gram errors off the diagonal.
    diffs = [dot(u, v) for i, u in enumerate(M) for v in M[:i]]
    return max(map(abs, diffs)), 2 * sum(z * z for z in diffs)


assert defect(A) == defect(B) == (0, 0)
assert max(abs(dot(x, s)) for x in A) == 16
assert all(C[i][0] == C[0][i] == 1 for i in range(d))
assert all(A[i][i] == C[i][i] for i in range(d))
n = sum(B[i][i] != C[i][i] for i in range(d))
assert n == 28
assert dot(C[t], s) == dot(B[t], s) == 128 > sqrt(2 * d * log(4 * d))
rd, cd = defect(C), defect(list(zip(*C)))
assert rd == cd and rd[0] == 4
print(f"d={d} g={g} restored={n} peak(A)=16 peak_t(B)=peak_t(C)=128")
print(f"unnormalized row/column Gram max error={rd[0]}, squared Frobenius error={rd[1]}")
