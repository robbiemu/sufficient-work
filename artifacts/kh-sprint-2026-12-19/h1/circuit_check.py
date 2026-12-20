"""Exact checks for circuit.md. Run from the repository root with python3 -B."""

from fractions import Fraction
from itertools import product
from random import Random

import powers_check as pc


def transpose_fft(z, tw, V):
    """Algebraic transpose of pc.fft on integer numerators."""
    n = len(z)
    if n == 1:
        return z
    half = n // 2
    left, right = [], []
    for j, (a, b) in enumerate(zip(z[:half], z[half:])):
        u, v = tw[n][j]
        left.append(pc.times(pc.add(a, b), V))
        right.append(pc.cmul(pc.add(a, pc.times(b, -1)), (u, -v)))
    even = transpose_fft(left, tw, V)
    odd = transpose_fft(right, tw, V)
    return [z for pair in zip(even, odd) for z in pair]


class Circuit:
    def __init__(self, d):
        self.d = d
        self.gates = []
        self.outputs = []

    def linear(self, terms):
        self.gates.append(terms)
        return self.d + len(self.gates) - 1

    def forward(self, x):
        a = list(x)
        for terms in self.gates:
            a.append(sum(a[j] * w for j, w in terms))
        return [a[j] for j in self.outputs]

    def transpose(self, x):
        a = [0] * (self.d + len(self.gates))
        for j, y in zip(self.outputs, x):
            a[j] += y
        for t in range(len(self.gates) - 1, -1, -1):
            for j, w in self.gates[t]:
                a[j] += a[self.d + t] * w
        return a[: self.d]


def example(d):
    if d & (d - 1):
        # Paley order 12 and a nonsquare-padded arbitrary sign example at 5.
        if d == 12:
            sq = {x * x % 11 for x in range(1, 11)}
            A = [[1] * d] + [
                [1] + [1 if (j - i) % 11 in sq else -1 for j in range(11)] for i in range(11)
            ]
        else:
            A = [[1 if (i * j + 3 * i + j) % 5 < 2 else -1 for j in range(d)] for i in range(d)]
        C = Circuit(d)
        C.outputs = [C.linear(list(enumerate(row))) for row in A]
    else:
        # Signed output permutation of Walsh. Deliberately nonsymmetric.
        C = Circuit(d)
        indices = list(range(d))
        s = 1
        while s < d:
            for i in range(0, d, 2 * s):
                for j in range(i, i + s):
                    left, right = indices[j], indices[j + s]
                    indices[j] = C.linear([(left, 1), (right, 1)])
                    indices[j + s] = C.linear([(left, 1), (right, -1)])
            s *= 2
        C.outputs = [C.linear([(indices[(i + 1) % d], (-1) ** i)]) for i in range(d)]
        A = [[(-1) ** (i + bin(((i + 1) % d) & j).count("1")) for j in range(d)] for i in range(d)]
    if d != 5:
        assert all(
            sum(x * y for x, y in zip(u, v)) == d * (i == j)
            for i, u in enumerate(A)
            for j, v in enumerate(A)
        )
    return C, A


def check_codes(d, m, k, rng):
    C, A = example(d)
    X = [[[rng.randrange(-4, 5) for j in range(d)] for i in range(2 * m)] for term in (0, 1)]
    entries = [[(j, rng.choice((-1, 1))) for j in range(d) if j % 2 == s] for s in (0, 1)]
    a, b = pc.power2(2 * m), pc.power2(d)
    M = a * b
    n, J, r = 2, 4, pc.level(M)
    U = 8 * (d + 1) * (J + 1) * M * M
    T = 16 * M * M * n * (k + 1) * (M * U) ** k
    V = 64 * M**3 * T
    R = k * (b - 1) + 1
    D = (k * (a - 1) + 1) * R
    H = n * (M * U * V**r) ** k
    Z = 8 * H
    zs = [1]
    for _ in range(D - 1):
        zs.append(zs[-1] * Z)
    tw = pc.phases(max(a, b), V)
    g = transpose_fft([(z, 0) for z in zs[:b]], tw, V)[:d]
    ones = pc.csum(g)
    actual = list(zip(*(C.transpose(axis) for axis in zip(*g))))

    def direct_column(col, size, stride):
        f = pc.fft([(x, 0) for x in col] + [(0, 0)] * (size - len(col)), tw, V)
        return pc.csum(pc.times(v, zs[h * stride]) for h, v in enumerate(f))

    assert ones == direct_column([1] * d, b, 1)
    assert actual == [direct_column(col, b, 1) for col in zip(*A)]
    xcode = [[direct_column(col, a, R) for col in zip(*block)] for block in X]
    code = [pc.add(pc.cmul(xcode[0][j], ones), pc.cmul(xcode[1][j], actual[j])) for j in range(d)]
    packed = pc.csum(
        pc.cmulall([pc.csum(pc.times(code[j], e) for j, e in sub)] * k) for sub in entries
    )
    coeff = list(zip(*(pc.decode(v, zs, H) for v in packed)))
    folded = [[(0, 0)] * b for _ in range(a)]
    for i, j in product(range(k * (a - 1) + 1), range(R)):
        folded[i % a][j % b] = pc.add(folded[i % a][j % b], coeff[i * R + j])
    out = pc.inverse2(folded, tw, V)
    den = (V ** (r * (k + 1))) * (M**k)
    for i, p in product(range(2 * m), range(d)):
        exact = sum(
            sum(e * (X[0][i][j] + A[p][j] * X[1][i][j]) for j, e in sub) ** k for sub in entries
        )
        assert exact == pc.round_ratio(out[i][p][0], den, n * (2 * d * J) ** k)
    for i in range(2 * m):
        u = [Fraction(v, 7) for v in X[1][i]]
        assert C.forward(u) == [sum(v * x for v, x in zip(row, u)) for row in A]
    return d + 1, 2 * m * d


def main():
    rng = Random(141018)
    cases = [(1, 1, 1), (4, 1, 3), (5, 1, 2), (8, 1, 2), (12, 1, 1), (8, 2, 1)]
    checks = [check_codes(d, m, k, rng) for d, m, k in cases]
    print(
        "cases",
        len(cases),
        "column code checks",
        sum(c for c, n in checks),
        "packed outputs and forward coordinates each",
        sum(n for c, n in checks),
    )
    # At small denominator, the rounded FFT can fail to be symmetric.
    V = 100003
    tw = pc.phases(8, V)
    x = [(int(j == 1), 0) for j in range(8)]
    assert pc.fft(x, tw, V)[2] == (-30001800027, -1000090002700027)
    assert transpose_fft(x, tw, V)[2] == (0, -1000090002700027)
    print("rounded forward FFT differs from algebraic transpose at input 1, output 2")


if __name__ == "__main__":
    main()
