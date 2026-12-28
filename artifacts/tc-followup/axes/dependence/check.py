"""Exact simplex endpoints, legal certificates, and the odd-denominator argument."""
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm


def rank(a):
    a = [list(map(F, row)) for row in a]
    r = 0
    for j in range(len(a[0])):
        i = next((i for i in range(r, len(a)) if a[i][j]), None)
        if i is None:
            continue
        a[i], a[r] = a[r], a[i]
        v = a[r][j]
        for i in range(r+1, len(a)):
            if a[i][j]:
                c = a[i][j]/v
                a[i] = [x-c*y for x, y in zip(a[i], a[r])]
        r += 1
    return r


def mat(rows, cols, f):
    return [[f(i, j) for j in range(cols)] for i in range(rows)]


def identity(m, k):
    return mat(m, k, lambda i, j: int(i == j))


def mul(a, b):
    assert len(a[0]) == len(b)
    return [[sum(x*y for x, y in zip(v, w) if x and y) for w in zip(*b)] for v in a]


def price(u):
    return sum(abs(x)-x*x for row in u for x in row)


def data(n, scale):
    edges = tuple(combinations(range(n), 2))
    h = len(edges)
    p = 1 << (h.bit_length()-1)
    assert scale > 2*n and not scale & (scale-1)
    def value(i, j):
        if i < h:
            return (F(1, 2) if j == i else F(i+1, 2*p) if j == i+h else F(0))
        if j >= h:
            return F(0)
        a, b = edges[j]
        return F(int(a == i-h)-int(b == i-h), scale)

    return h, p, mat(h+n, 2*h, value)


def pad_input(t, r, k):
    y = list(t[:r])
    for row in identity(len(t[0]), len(t[0])):
        if len(y) == k:
            break
        if rank(y+[row]) > len(y):
            y.append(row)
    assert len(y) == rank(y) == k
    return y


def points(t, h):
    return price([row[:h] for row in t]), price([row[h:] for row in t])


def correlated(n, scale):
    h, p, t = data(n, scale)
    m = len(t)
    r = m-1
    x = identity(m, r)
    x[-1][h:] = [-1]*(n-1)
    y = t[:r]
    assert rank(t) == rank(x) == rank(y) == r and mul(x, y) == t
    # Use the very same threshold for every nonzero input letter.
    q = lcm(scale, 2*p)
    counts = mat(m, 2*h, lambda i, j: 0)
    counts_y = mat(r, 2*h, lambda i, j: 0)
    second = [0, 0]
    for z in range(q):
        v = [[(int(a > 0)-int(a < 0))*int(z < q*abs(a)) for a in row] for row in y]
        w = mul(x, v)
        for i, row in enumerate(v):
            for j, a in enumerate(row):
                counts_y[i][j] += a
        for i, row in enumerate(w):
            for j, a in enumerate(row):
                assert abs(a) <= 1 and (a == 0 or a*t[i][j] > 0)
                counts[i][j] += a
                second[j//h] += a*a
    for wanted, got in [(y, counts_y), (t, counts)]:
        assert all(F(b, q) == a for u, v in zip(wanted, got) for a, b in zip(u, v))
    d = tuple(F(second[u], q)-sum(a*a for row in t for a in row[u*h:(u+1)*h]) for u in (0, 1))
    assert d == points(t, h)
    odd = lcm(*(F(p, j).denominator for j in range(1, h+1)))
    assert odd % 2
    print(n, "vertices", h, "edges", "width", r, "bits", 2*r*(m+2*h),
          "joint private seed bits", q.bit_length()-1, "odd lcm", odd, "prices", *d)
    return x, y, t


def ranks():
    n, scale = 5, 128
    x, y, t = correlated(n, scale)
    h, p, _ = data(n, scale)
    m = h+n
    assert points(t, h) == (F(10875, 4096), F(495, 256))
    # Same shapes and products. Vary just one exterior rank on each comparison.
    for width, triples in [
        (15, [(x, y), (identity(m, m), t)]),
        (20, [(x, pad_input(t, 14, 19)), (t, identity(20, 20))])
    ]:
        for a, b in triples:
            u = [row+[0]*(width-len(row)) for row in a]
            v = b+[[0]*20 for _ in range(width-len(b))]
            assert mul(u, v) == t
            ra, rb = rank(u), rank(v)
            if ra == 15 or rb == 20:
                # Each output in these two constructions copies its single rounded input.
                assert u == identity(m, m) or v == identity(20, 20)
            else:
                assert ra == 14 and rb in (14, 19)
            print("charged", 2*width*(m+2*h), "bits ranks", ra, rb,
                  "rank test", ra == m or rb == 20)
    for ell in range(14, 21):
        y = pad_input(t, 14, ell)
        w = [[row[j]-F(p, j+1)*row[h+j] for j in range(h)] for row in y]
        assert rank(w) == ell-h
    print("seven residual image ranks verified")
    # All optional corrections to a diagonal pivot vanish modulo two.
    odd = lcm(*(F(p, j).denominator for j in range(1, h+1)))
    for j in range(1, h+1):
        for sign, integer, e in product((-1, 0, 1), range(-20, 21), (0, 1)):
            v = odd*scale*(F(e, scale)+integer+sign*F(p, j))
            assert v.denominator == 1 and v % 2 == e
    print("parity checks", h*3*41*2)


if __name__ == "__main__":
    assert __debug__
    ranks()
    for n in (6, 7, 8):
        correlated(n, 128)
