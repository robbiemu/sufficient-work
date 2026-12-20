"""Exact small replay for moments.md, plus a dyadic-scale check for moments_load.md.

This is an illustrative construction outside the asymptotic strip constants.
The diagonal example has a closed covariance formula, avoiding the infinite
correction series. Python 3.10+, standard library only.
"""

from fractions import Fraction as F


def toy():
    d = 256
    # Coordinates have first and last four bits. This mask is flat on Walsh.
    s = [(-1) ** ((y & (y >> 4) & 15).bit_count()) for y in range(d)]
    assert all(
        abs(sum(s[y] * (-1) ** ((x & y).bit_count()) for y in range(d))) == 16 for x in range(d)
    )
    # All diagonal entries of the actual Walsh center are observed.
    # M is scaled by four. The planted direction is row zero.
    M = [[0] * d for _ in range(d)]
    M[0] = s[:]
    for i in range(d):
        M[i][i] = 4 * (-1) ** i.bit_count()
    assert s[0] == 1
    peak = F(sum(a * b for a, b in zip(M[0], s)), 4)
    # 2 log(4d) < 14 by log(2)<0.7.
    assert peak == F(259, 4) and peak**2 > 14 * d

    # Integer residual marginals in units 1/16.
    def marginal(columns):
        rows = [[(j, x) for j, x in enumerate(row) if x] for row in columns]
        return [
            [16 * d * (i == k) - sum(x * columns[k][j] for j, x in row) for k in range(d)]
            for i, row in enumerate(rows)
        ]

    R = marginal(M)
    C = marginal(list(zip(*M)))
    variance = [[16 - x * x for x in row] for row in M]
    assert all(sum(variance[i]) == R[i][i] for i in range(d))
    assert all(sum(row) == C[j][j] for j, row in enumerate(zip(*variance)))

    # At each free cell the variance is variance[i][j]/16. For a row
    # pair i!=k put covariance R[i][k]/(16*(d-2)) on every shared free
    # column. Use C symmetrically on every shared free row of a column
    # pair. Other entries are zero. This gives the exact two marginals.
    for i in range(d):
        for k in range(i):
            assert R[i][k] == R[k][i] and C[i][k] == C[k][i]
            assert F(R[i][k], d - 2) * (d - 2) == R[i][k]
            assert F(C[i][k], d - 2) * (d - 2) == C[i][k]
    # Each off-diagonal absolute row sum is smaller than the diagonal.
    # Strict diagonal dominance and symmetry imply positive definiteness
    # on free coordinates. Observed coordinates have zero covariance.
    rsum = [sum(map(abs, row)) - row[i] for i, row in enumerate(R)]
    csum = [sum(map(abs, row)) - row[i] for i, row in enumerate(C)]
    gap = min(
        variance[i][j] * (d - 2) - (rsum[i] - abs(R[i][j]) + csum[j] - abs(C[j][i]))
        for i in range(d)
        for j in range(d)
        if i != j
    )
    assert gap > 0
    print(
        f"d={d} diagonal probes={d} true peak=16 planted peak={peak} "
        f"covariance dominance gap={F(gap, 16 * (d - 2))}"
    )


def scale_check():
    # Rows of length l_i=floor(d/i) give a self-transpose hyperbolic pattern.
    # The threshold in moments_load is deliberately tiny, so use compressed
    # histograms for a very large formal order to exhibit the asymmetry.
    k = 160
    d = 1 << k
    gamma = F(1, 1 << 20)
    rows, cols = 1 << 89, 1 << 37
    q = rows * cols
    assert q <= (d * k) >> 40
    profiles = []
    for j in range((k + 3) // 4, 3 * k // 4 + 1):
        a, b = 1 << j, 1 << (k - 21 - j)
        row_load = cols if a < rows else 0
        h = rows if b < cols else 0
        profiles.append((a * row_load + b * h, a, b, row_load, h))
    assert sum(z[0] for z in profiles) <= 4 * q
    val, a, b, row_load, h = min(profiles)
    assert val <= F(12 * q, k) <= gamma * d / 4
    assert gamma * d / 4 < a * b <= gamma * d / 2
    assert max(a * b, a * row_load, b * h, row_load * h) <= gamma * d
    assert max(a, b, row_load, h) ** 5 <= d**4
    # Dyadic strip scales all fail on the hyperbolic pattern.
    assert all(a * (d // (a + 1) - b) > gamma * d for _, a, b, _, _ in profiles)
    print(f"formal dyadic scales={len(profiles)} product tests and hyperbolic boundary ok")


if __name__ == "__main__":
    toy()
    scale_check()
