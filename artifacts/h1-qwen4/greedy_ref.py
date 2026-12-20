"""Slow exact reference for tiny valid instances of greedy.cpp."""

from fractions import Fraction


def greedy(A, r, Q, beta_num, beta_den):
    """Try each orientation separately, then round the winning weights up."""
    m, d = len(r), len(A)
    B = 1 << (16 * d - 1).bit_length()
    scale = Fraction(int(beta_num), int(beta_den) * int(Q))
    constraints = [(i, p, sigma) for i in range(m) for p in range(d) for sigma in (1, -1)]
    weights = [B] * len(constraints)
    signs = []
    for j in range(d):
        z = [scale * int(row[j]) for row in r]
        k = [int(3 * B * v / (3 + v * v)) for v in z]

        def proposal(s):
            return [
                w * (B + s * sigma * int(A[p][j]) * k[i])
                for w, (i, p, sigma) in zip(weights, constraints)
            ]

        positive, negative = proposal(1), proposal(-1)
        s = 1 if sum(positive) <= sum(negative) else -1
        signs.append(s)
        weights = [-(-n // B) for n in (positive if s == 1 else negative)]
    assert sum(weights) <= len(constraints) * (B + d)
    return signs


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    assert greedy([[1, 1], [-1, -1]], [[137, 137]], 195, 65, 32) == [1, -1]
    assert greedy([[1, 1], [1, -1]], [[137, 137]], 195, 65, 32) == [1, 1]
    assert greedy([[-1]], [[0]], 86, 53, 32) == [1]
    A = [[(-1) ** (p & j).bit_count() for j in range(8)] for p in range(8)]
    r = [260] * 7 + [624]
    signs = greedy(A, [r], 930, 673, 256)
    assert signs == [1, 1, 1, -1, 1, 1, -1, 1]
    peak = max(abs(sum(a * b * c for a, b, c in zip(row, r, signs))) for row in A)
    assert peak == 1404 and (peak + 8) * 256 < 930 * 673
