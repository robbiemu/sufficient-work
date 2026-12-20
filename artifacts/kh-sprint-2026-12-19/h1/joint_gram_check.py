"""Exact small checks for joint_gram.md, with the Python standard library."""

from fractions import Fraction as F
from itertools import product


def walsh(i, j):
    return (-1) ** ((i & j).bit_count())


def transpose(a):
    return [list(x) for x in zip(*a)]


def multiply(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in transpose(b)] for row in a]


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def difference(a, b):
    return [[x - y for x, y in zip(row, other)] for row, other in zip(a, b)]


def inverse(a):
    n = len(a)
    x = [list(map(F, r + s)) for r, s in zip(a, identity(n))]
    for i in range(n):
        j = next(j for j in range(i, n) if x[j][i])
        x[i], x[j] = x[j], x[i]
        x[i] = [u / x[i][i] for u in x[i]]
        for j in range(n):
            if j != i:
                x[j] = [u - x[j][i] * v for u, v in zip(x[j], x[i])]
    ans = [r[n:] for r in x]
    assert multiply(a, ans) == identity(n)
    return ans


def project(a):
    t = transpose(a)
    return multiply(a, multiply(inverse(multiply(t, a)), t))


def weighted_bound():
    count = 0
    for h in range(1, 5):
        for n in range(1, 6):
            for degrees in product(range(h + 1), repeat=5):
                if sum(degrees) <= n * h:
                    for squares in ([9, 4, 1, 1, 0], [1, 7, 3, 5, 9], [2] * 5):
                        assert sum(c * u for c, u in zip(degrees, squares)) <= (
                            h * sum(sorted(squares, reverse=True)[:n])
                        )
                        count += 1
    print("weighted inequalities", count)


def interpolation():
    d = 16
    r, c = [0, 1, 2], [0, 4]
    rows = [i for i in range(d) if i not in r]
    cols = [j for j in range(d) if j not in c]
    u = [[walsh(i, j) for j in c] for i in rows]
    v = [[walsh(i, j) for i in r] for j in cols]
    b = [[walsh(i, j) for j in cols] for i in rows]
    p0, q0 = project(u), project(v)
    p, q = difference(identity(len(rows)), p0), difference(identity(len(cols)), q0)
    m0 = multiply(p0, multiply(b, q0))
    assert multiply(p, b) == multiply(b, q) == difference(b, m0)
    omega = [(0, 0), (1, 0), (1, 3), (6, 8)]
    k = [[p[i][x] * q[j][y] for x, y in omega] for i, j in omega]
    ki = inverse(k)
    z = [[0 for _ in cols] for _ in rows]
    coeffs = multiply(ki, [[b[i][j] - m0[i][j]] for i, j in omega])
    for (i, j), (zval,) in zip(omega, coeffs):
        z[i][j] = zval
    interp = multiply(p, multiply(z, q))
    err = difference(difference(b, m0), interp)
    assert all(err[i][j] == 0 for i, j in omega)
    assert multiply(transpose(u), err) == [[0] * len(cols) for _ in c]
    assert multiply(err, v) == [[0] * len(r) for _ in rows]
    g = max(abs(val) for row in z for val in row)
    for col in transpose(q0):
        lhs = sum(sum(t * y for t, y in zip(row, col)) ** 2 for row in z)
        assert lhs <= 4 * g * g * sum(sorted([y * y for y in col], reverse=True)[:2])
    print(
        "strip interpolation",
        [str(row[0]) for row in coeffs],
        "mixed-column checks",
        len(cols),
    )


def finite_moments():
    # The all-probed diagonal is held fixed. Off-diagonal covariances touch
    # a common row or column, so their two partial traces are checked separately.
    d = 64
    ids = range(d)
    s = [walsh(j >> 3, j & 7) for j in ids]
    true_peak = max(abs(sum(walsh(i, j) * s[j] for j in ids)) for i in ids)
    assert true_peak == 8
    m = [
        [F(walsh(i, j)) if i == j else F(s[j], 2) if i == 0 else F(0) for j in ids]
        for i in ids
    ]
    assert all(m[i][i] == walsh(i, i) for i in ids)
    f = multiply(m, transpose(m))
    g = multiply(transpose(m), m)
    diag = [[1 - m[i][j] ** 2 for j in ids] for i in ids]
    loads = [[F(0) for _ in ids] for _ in ids]
    checked = 0
    for a in ids:
        assert f[a][a] + sum(diag[a]) == d
        assert g[a][a] + sum(diag[i][a] for i in ids) == d
        for b in range(a):
            # Correlations across rows a,b live in free columns outside a,b.
            if f[a][b]:
                term = -f[a][b] / (d - 2)
                total = f[a][b]
                for j in ids:
                    if j != a and j != b:
                        loads[a][j] += abs(term)
                        loads[b][j] += abs(term)
                        total += term
                assert total == 0
            # Correlations across columns a,b live in free rows outside 0,a,b.
            if g[a][b]:
                skip = {0, a, b}
                term = -g[a][b] / (d - len(skip))
                total = g[a][b]
                for i in ids:
                    if i not in skip:
                        loads[i][a] += abs(term)
                        loads[i][b] += abs(term)
                        total += term
                assert total == 0
            checked += 2
    assert all(loads[i][i] == diag[i][i] == 0 for i in ids)
    slack = min(diag[i][j] - loads[i][j] for i in ids for j in ids if i != j)
    assert slack > 0  # Diagonally dominant with nonnegative diagonal is PSD.
    score = sum(s[j] * m[0][j] for j in ids)
    # 1/2 < log(2) < 3/4 follows by integrating 1/x on [1,2].
    assert true_peak**2 < d * 8 < d * 12 < score**2
    print(
        "Gram off-diagonals",
        checked,
        "minimum free PSD slack",
        slack,
        "true peak",
        true_peak,
        "planted score",
        score,
    )


if __name__ == "__main__":
    weighted_bound()
    interpolation()
    finite_moments()
