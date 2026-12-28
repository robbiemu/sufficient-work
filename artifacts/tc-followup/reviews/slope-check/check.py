"""Exact witnesses for the transport audit. Run with python3.11 -B."""

from fractions import Fraction as F
from itertools import combinations, product


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def transpose(a):
    return tuple(zip(*a, strict=True))


def gram(rows):
    return tuple(tuple(dot(x, y) for y in rows) for x in rows)


def cost(rows):
    return sum(abs(x) for row in rows for x in row)


def sqdist(a, b):
    return sum((x - y)**2 for r, s in zip(a, b, strict=True)
               for x, y in zip(r, s, strict=True))


def eye(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def tied_diagonal():
    # The leading 2 by 2 overlap has singular values 1 and 0.
    w = tuple(tuple(F(x, 2) for x in row) for row in
              ((1, 1, 1, 1), (1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1)))
    assert gram(w) == eye(4)
    assert w[0][:2] == w[1][:2] == (F(1, 2), F(1, 2))
    s = (1, 1, F(3, 5), 0)
    lam = tuple(x*x for x in s)
    h = gram(tuple(tuple(x*y for x, y in zip(row, s, strict=True)) for row in w))
    d = tuple(row[i] for i, row in enumerate(h))
    assert d == (F(59, 100),) * 4
    gap = min(a - b for a in lam for b in lam if a > b)
    mismatch = sum(w[i][j]**2 for i, j in product(range(4), repeat=2)
                   if lam[i] != lam[j])
    residual = sum((v - lam[i])**2 for i, v in enumerate(d))
    off = sum(x*x for row in h for x in row) - dot(d, d)
    trace_norm = sum(abs(v - lam[i]) for i, v in enumerate(d))
    assert sqdist(w, eye(4)) == 4 <= 2*mismatch == 5
    assert gap**2*mismatch <= off + residual == 2*off <= trace_norm**2
    print(f"Tied diagonal {d[0]}, spectral gap {gap}, mismatch {mismatch}, squared movement 4.")


def width():
    # Reflected hyperplane in R^4, with the rank-three constant at equality.
    rows = tuple(tuple(v) + (-1,) for v in eye(3))
    reduced = tuple(tuple(x + F(1, 3) for x in v) for v in eye(3))
    assert gram(rows) == gram(reduced) and cost(rows) == cost(reduced) == 6
    # Rank four. Removing each pair column adds 2I plus the all-ones matrix.
    pairs = tuple(tuple(int(i in p) for i in range(4)) for p in combinations(range(4), 2))
    wide = tuple(tuple(F(x, 8) for x in v) for v in eye(4))
    wide += tuple(tuple(F(x, 4) for x in v) for v in pairs) + ((F(3, 16),)*4,)
    thin = tuple(tuple(F(3*x, 8) for x in v) for v in eye(4)) + ((F(5, 16),)*4,)
    assert len(wide) == 11 > 10 >= len(thin) == 5
    assert gram(transpose(wide)) == gram(transpose(thin))
    assert sum(dot(v, v) for v in wide) == F(61, 64) < 1
    assert cost(thin) == F(11, 4) < cost(wide) == F(17, 4)
    print("Width 4 to 3 at equal cost. Width 11 to 5 lowers the entrywise sum from 17/4 to 11/4.")


def block_square(rows, basis):
    x, y = (tuple(dot(v, row) for row in rows) for v in basis)
    larger = max(dot(x, x), dot(y, y))
    area = abs(x[0]*y[1] - x[1]*y[0])
    return F((larger + abs(dot(x, y)) + area)**2, larger)


def six_axes():
    blocks = (((4, 0), (0, 1)), ((F(9, 5), F(12, 5)), (F(-8, 5), F(6, 5))), eye(2))
    v = ((F(3, 5), F(4, 5)), (F(-4, 5), F(3, 5)))
    assert gram(v) == eye(2)
    for block, basis, eig in zip(blocks, (eye(2), v, eye(2)), ((16, 1), (9, 4), (1, 1)), strict=True):
        cols = tuple(tuple(dot(r, z) for r in block) for z in basis)
        assert gram(cols) == ((eig[0], 0), (0, eig[1]))
    a, b = (tuple(block_square(block, basis) for block in blocks) for basis in (eye(2), v))
    assert a == (25, F(169, 5), 4) and b == (F(11881, 265), 25, 4)
    assert a[1] < b[0]
    (p, q), (_, r) = gram(transpose(sum(blocks, ())))
    assert p+r == 32 and p*r-q*q == 204
    assert (p+r)/64 == F(1, 2) and 4*13 < (25-16)**2  # s1 < 5/8
    assert 13**2 * 5 > (44-15)**2  # L0 > 11/10
    s = (1, 1, F(1, 2), F(1, 2), 0, 0)
    n2 = sum(s) - dot(s, s)
    g = min(x*x-y*y for x in s for y in s if x > y)
    assert g == F(1, 4) and n2 == F(1, 2)
    assert 2 < F(3, 2)**2 and 2*6*2 < 5**2
    k_upper = F(5, 2)*5*F(5, 8)/g
    floor_lower = F(11, 10) - k_upper*(F(201, 400) - n2)
    assert k_upper == F(125, 4) and floor_lower == F(327, 320)
    c, t = F(999999, 1000001), F(2000, 1000001)
    assert c*c+t*t == 1 and c > 4*t > 0
    gain = (5 - (4*c+t) - (c-4*t))/8
    extra = c + t - 1
    assert gain == F(3005, 4000004) and extra == F(1998, 1000001) < F(1, 400)
    print(f"Six axes. Squared costs {a[1]} < {b[0]} after common terms.")
    print(f"Slope < {k_upper}. At cap 201/400, D1 > {floor_lower}. Feasible saving {gain} at excess {extra}.")


def gap_order():
    assert 6**2 > 10 * F(3, 2)**2  # strictly positive first saving
    for n in (8, 80, 800):
        denominator = n*n+2*n-1
        b = F(n*n-2*n-1, denominator)
        c = F(n*n+1, denominator)
        gap = 1-b*b
        assert 0 < b < 1 and 2*c*c == 1+b*b
        spent = c + (b + gap/2)/c - (1+b)
        assert spent/gap == (1+b)/(2*c*(1+c)) > F(1, 2)
        print(f"Plane b = {b}. Second excess divided by gap = {spent/gap}.")


def averaged_means():
    directions = ((1, 0), (F(3, 5), F(4, 5)))
    targets = tuple(tuple(F(x, 4) for x in v) for v in directions)
    means = [[F(0), F(0)] for _ in directions]
    losses = [F(0), F(0)]
    for active, (a, b) in enumerate(directions):
        left = ((a, b), (-b, a))
        assert gram(left) == eye(2)
        assert tuple(dot(row, directions[active]) for row in left) == (1, 0)
        for task, u in enumerate(directions):
            oriented = tuple(dot(row, u) for row in left)
            if active == 1 and task == 0:
                endpoint = F(sum(map(abs, oriented)), 4) - dot(targets[0], targets[0])
                assert endpoint == F(23, 80)
            private = [F(0), F(0)]
            # One fair bit controls both weight diagonals. The extra draw is uniform.
            for z, draw in product((0, 1), range(1, 6)):
                if task == active:
                    v = (z, 0)
                else:
                    v = tuple((1-z)*int(draw <= 5*abs(x))*(1 if x >= 0 else -1) for x in oriented)
                restored = tuple(z*dot(col, v) for col in transpose(left))
                for j in range(2):
                    private[j] += F(v[j], 10)
                    means[task][j] += F(restored[j], 20)
                    losses[task] += (restored[j]-targets[task][j])**2/20
            assert tuple(2*x for x in private) == oriented
    assert tuple(map(tuple, means)) == targets
    assert losses == [F(3, 16)]*2 and losses[0] < endpoint
    print("Averaged pulled-back means only. Both losses 3/16, conditional first endpoint 23/80.")


if __name__ == "__main__":
    tied_diagonal()
    width()
    six_axes()
    gap_order()
    averaged_means()
