"""Independent rational witnesses and stress checks. Run with python3.11 -B."""

from fractions import Fraction as Q
from itertools import product


def transpose(a):
    return tuple(zip(*a, strict=True))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def matmul(a, b):
    return tuple(tuple(dot(x, y) for y in transpose(b)) for x in a)


def norm1(a):
    return sum(abs(x) for row in a for x in row)


def rotation(u):
    c, s = (1 - u*u) / (1 + u*u), 2*u / (1 + u*u)
    return ((c, -s), (s, c))


def tied_axes():
    # Unscaled rows in two simple eigenspaces. A scalar and a zero block follow.
    rows = ((1, 0), (Q(3, 5), Q(4, 5)))
    assert 0 < dot(*rows) < 1 and all(dot(x, x) == 1 for x in rows)
    wide = tuple(tuple(Q(x, 3) for x in row) for row in ((1, 2, 2), (2, 1, -2)))
    assert matmul(matmul(rows, wide), transpose(wide)) == rows
    losses = []
    for h in range(61):
        p = rotation(Q(h, 60))
        assert matmul(transpose(p), p) == ((1, 0), (0, 1))
        # The repeated block is I, so inverse output rotation gives cost 2.
        losses.append((norm1(matmul(rows, p)) + 2) / 4 - Q(1, 4))
    assert min(losses) == Q(17, 20) == Q(3, 4) + Q(1, 10)
    assert [i for i, x in enumerate(losses) if x == min(losses)] == [0, 30, 60]
    print("Tied private axes, 61 rotations. Minimum 17/20, block bound 3/4.")


def aligned_cost_squared(a):
    # Apply an actual output rotation, keeping its square-root divisor separate.
    x, y = max(transpose(a), key=lambda z: dot(z, z))
    b = matmul(((x, y), (-y, x)), a)
    assert 0 in b[1]
    return Q(norm1(b)**2, x*x + y*y)


def six_axes():
    a = ((4, 0), (0, 1))
    v = rotation(Q(1, 2))
    b = matmul(((3, 0), (0, 2)), transpose(v))
    assert aligned_cost_squared(a) == aligned_cost_squared(matmul(b, v)) == 25
    assert aligned_cost_squared(b) == Q(169, 5) < Q(11881, 265) == aligned_cost_squared(matmul(a, v))
    cols = transpose(a + b + ((1, 0), (0, 1)))
    x, y = cols
    assert dot(x, x) + dot(y, y) == 32
    assert dot(x, x)*dot(y, y) - dot(x, y)**2 == 204
    assert 5*13**2 > 29**2 and 4*13 < 9**2  # L0 > 11/10, s1 < 5/8
    assert Q(11, 10) - Q(25, 312) > Q(61, 60)
    assert Q(11, 10) - Q(125, 2)/800 == Q(11, 10) - Q(125, 4)/400 == Q(327, 320)
    r = rotation(Q(-1, 1000))
    gain = (5 - norm1(matmul(r, ((4,), (1,))))) / 8
    spent = norm1(matmul(r, ((1,), (0,)))) - 1
    assert spent == Q(1998, 1000001) < Q(1, 400)
    assert gain == Q(3005, 4000004)
    print("Six axes. Both candidates verified. Saving 3005/4000004 at excess 1998/1000001.")


def spectral_test(v, scales):
    n = len(v)
    assert matmul(v, transpose(v)) == tuple(tuple(i == j for j in range(n)) for i in range(n))
    assert max(scales) == 1
    eig = tuple(s*s for s in scales)
    gap = min(x-y for x in eig for y in eig if x > y)
    c = tuple(tuple(t*s for t, s in zip(row, scales, strict=True)) for row in v)
    h = matmul(c, transpose(c))
    d = [h[j][j] for j in range(n)]
    order = sorted(range(n), key=d.__getitem__)
    off = sum(sum(x*x for x in row) - z*z for row, z in zip(h, d, strict=True))
    residual, mismatch = 0, 0
    for j, lam in zip(order, sorted(eig), strict=True):
        residual += (lam-d[j])**2
        mismatch += sum(t*t for t, mu in zip(v[j], eig, strict=True) if lam != mu)
    assert gap**2 * mismatch <= off + residual <= 2*off
    e = norm1(c) - sum(scales)
    # Test 2 ||offdiag H||_F^2 <= (3 + 2 sqrt(2)) E_2^2 by exact squaring.
    assert e >= 0 and max(0, 2*off - 3*e*e)**2 <= 8*e**4
    return 8*off >= gap**2  # implies eta >= gap/2


def transport():
    grids = (Q(0), Q(1, 5), Q(1, 2), Q(2, 3), Q(1))
    cases = []
    for t, u in product(grids, repeat=2):
        (c, _), (s, _) = rotation(t)
        (a, _), (b, _) = rotation(u)
        v = ((c, -s*a, s*b), (s, c*a, -c*b), (0, b, a))
        for scales in ((1, 0, 0), (1, 1, 0), (1, Q(1, 2), 0), (Q(4, 5), 1, Q(3, 5))):
            cases.append(spectral_test(v, scales))
    tied = ((1, 1, 1, 1), (1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1))
    cases.append(spectral_test(tuple(tuple(Q(x, 2) for x in row) for row in tied), (1, 1, 0, 0)))
    assert cases[-1] and not all(cases)
    print(f"Sorted assignment. {len(cases)} cases, {sum(cases)} certified outside eta < gap/2.")


if __name__ == "__main__":
    tied_axes()
    six_axes()
    transport()
