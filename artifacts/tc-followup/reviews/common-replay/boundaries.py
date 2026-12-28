"""Boundary signs, budget behavior and a scale-dependence regression."""
from collections import Counter
from fractions import Fraction
from math import comb
import sys

from receipt import ROOT

sys.path.insert(0, str(ROOT/"information"))
import annulus
import common
import fixed_access


def direct(known, lower, upper, side, m, n):
    """Homogeneous coordinates lambda = m/n, including both limits."""
    x, y, z, p, q, v = known
    a, b = 5*m*n-4*m*m, 5*m*n-4*n*n
    A = side*(a+b)
    C = side*(10*z*m*n-4*(x*m*m+y*n*n))
    W = p*a*a+q*b*b+2*v*a*b
    values = [A, A*C-W]
    for radius in (lower, upper):
        h = C+A*radius
        values.extend([h, h*h-4*W*radius, W-A*A*radius])
    if A > 0 and A*A*lower <= W <= A*A*upper:
        diff = A*C-W
    else:
        r = lower if A > 0 and W < A*A*lower else upper
        h = C+A*r
        diff = h*h-4*W*r if h >= 0 else -1
    return values, (diff > 0)-(diff < 0)


def evaluate(p, i):
    d = len(p)-1
    v = sum(comb(d, k)*c*i**k*(4-i)**(d-k) for k, c in enumerate(p))
    return Fraction(v, {2: 2, 4: 12}[d])


def polynomials():
    signs = Counter()
    for known in ((1, 1, 0, 0, 0, 0), (5, 5, 4, 0, 0, 0), (2, 2, 0, 1, 1, -1),
                  (7, 6, 4, 5, 4, 3), (2, 2, 2, 1, 1, 1)):
        for l, u in ((0, 0), (0, 1), (1, 1), (0, 4), (1, 4), (2, 9)):
            for side in (-1, 1):
                cells = [annulus.system(known, l, u, side)]
                for depth in range(4):
                    for k, cell in enumerate(cells):
                        yes, no = annulus.cert(cell, True), annulus.cert(cell, False)
                        for i in range(5):
                            m, n = 4*k+i, 4*len(cells)-4*k-i
                            values, sign = direct(known, l, u, side, m, n)
                            assert [evaluate(p, i) for p in cell] == values
                            point = [(v,) for v in values]
                            assert annulus.cert(point, True) == (sign > 0)
                            assert annulus.cert(point, False) == (sign < 0)
                            assert (not yes or sign > 0) and (not no or sign < 0)
                            signs[sign] += 1
                    cells = [part for cell in cells for part in zip(*map(annulus.halves, cell))]
    print("signed polynomial samples", sorted(signs.items()))


def scale_case(off):
    basis = [tuple(int(i == j) for j in range(4)) for i in range(4)]
    p = [basis[3]]*64+basis
    p[0], p[1] = basis[:2]
    p[20], p[21] = (-1, 0, 0, 0), (0, -1, 0, 0)
    g = [[sum(a*b for a, b in zip(x, y)) for y in p] for x in p]
    g[20][20] += 15
    g[21][21] += 15
    g[20][21] = g[21][20] = off
    a, b = (1 << 17)-3, (1 << 17)-2
    mat, unit, _ = common.actual.moments.certify(g)
    paid = common.Paid([mat[i][i] for i in range(64)], [row[64:] for row in mat])
    old = common.policy(paid, a, b, lambda i, prev: [mat[i][j] for j in prev], Counter())
    assert old["start"] == (16*unit**5, 16*unit**5, 0, 0, 0, 0)
    assert old["chain"] == (["unknown", "no"] if off == 0 else ["no"])

    def read(i, j):
        assert i == j or max(i, j) >= 64 or {i, j} == {0, 1}
        return Fraction(g[i][j])

    new = fixed_access.screen(a, b, read, Counter())
    assert new["probes"] == [0, 1] and new["chain"] == ["no"]
    print("unseen dot", off, "scale", unit, "old", old["chain"], "fixed", new["chain"])


def main():
    polynomials()
    case = (1, 1, 0, 0, 0, 0)
    bands = [(0, 3), (3, 3), (4, 4), (5, 5), (3, 5)]
    outcomes = [annulus.classify(case, band, band) for band in bands]
    assert outcomes == ["no", "unknown", "unknown", "yes", "both"]
    print("threshold", outcomes)
    s = Counter()
    assert annulus.query(case, 3, 3, -1, s) is None and s["depth"] == 48
    print("strict failure unresolved", dict(s))
    s = Counter()
    assert annulus.query(case, 0, 0, 1, s, cap=2) is False and s["nodes"] == 3
    print("cap 2", dict(s))
    for dot in (Fraction(0), Fraction(1, 4)):
        scale_case(dot)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    main()
