"""Run python3 -B artifacts/hs-flags/slabs_check.py with Python 3.10+.

Two hand-picked tetrahedra for slabs.md, h=2, k=64, xi=1/4, t=1/2.
Check the local construction exactly, omitting the cover and its work bound.
"""

from fractions import Fraction as F
from itertools import product


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def freeze(pair, lo, hi, y, top, c):
    # The scaled query (1,-1,t/c) lies on the vertical edge. The last
    # vertex is off its line and the origin is off their common x=1 plane.
    assert 0 <= lo < hi <= 1 and -1 < y <= 1 and 0 <= top <= 1
    assert c > 1 and lo <= F(1, 2)/c <= hi
    vertices = [(0, 0, 0), (1, -1, lo), (1, -1, hi), (1, y, top)]
    matrices = [[], []]
    discarded = set()
    for j, (a, b) in enumerate(pair):
        inside = []
        for s, u in product((-1, 1), repeat=2):
            values = [s*a*x+u*b*z-t for x, z, t in vertices]
            if min(values) < 0 < max(values):
                discarded.add(j)
            if s == 1 and all(abs(a*x+u*b*z) <= t for x, z, t in vertices):
                inside.append((s, u))
        # The two sign lines have orthogonal representatives of norm sqrt(2).
        for i in range(2):
            matrices[i].append(tuple(
                f*sum(v[i]*v[l] for v in inside)/2 if j not in discarded else F(0)
                for l, f in enumerate((a, b))))
    assert len(discarded) <= 16
    return matrices, discarded


def pivots(rows, coeff):
    residuals = rows
    expansion = []
    squares = []
    while True:
        p = max(residuals, key=lambda v: dot(v, v))
        delta2 = dot(p, p)
        if not delta2:
            break
        # p = Delta*u. Cancel both square roots in the flat vector.
        g = [dot(row, p)/(8*delta2) for row in rows]
        assert max(map(abs, g)) == F(1, 8)
        expansion.append((8*dot(coeff, p), g))
        squares.append(delta2)
        assert len(expansion) <= 2
        residuals = [tuple(x-a*dot(v, p)/delta2 for x, a in zip(v, p))
                     for v in residuals]
    target = [dot(row, coeff) for row in rows]
    assert target == [sum(b*g[j] for b, g in expansion) for j in range(64)]
    assert sum(abs(b) for b, g in expansion) <= 3*8*max(map(abs, target))
    return squares, expansion, target


def chi(i, j):
    return (-1)**((i & j).bit_count() % 2)


def check():
    eps = F(1, 2**40)
    tag = [chi(i, 32) for i in range(64)]
    mask = [tag[i]*chi((i >> 2) & 3, i & 3) for i in range(64)]
    pair = [(1+eps*d, r*(1-eps*d)) for d, r in zip(mask, tag)]
    assert dot(*zip(*pair)) == 0
    c = 1/(16*eps)
    matrices, discarded = freeze(pair, 2*eps, 1, -eps/(1-eps), 1, c)
    assert not discarded
    bank = []
    for rows in matrices:
        squares, expansion, target = pivots(rows, (c, -c))
        assert squares == [(1+eps**2)/2, 2*eps**2/(1+eps**2)]
        bank.append((expansion, target))

    # Two-row example of erasure.md at r=2. Restore the signs only now.
    w = [chi(i, 16)*chi((i >> 2) & 3, (0, 2, 3, 1)[i & 3]) for i in range(64)]
    for j in range(16):
        phi = [d*chi(i, j) for i, d in enumerate(mask)]
        v = [F(2*x+z, 8) for x, z in zip(w, phi)]
        unit = []
        for i, (a, b) in enumerate(pair):
            s, u = chi(i, j), chi(i, j+32)
            value = c*(s*a-u*b)
            assert value == s*bank[0][1][i]+u*bank[1][1][i] == F(phi[i], 8)
            unit.append(value)
        assert dot(unit, unit) == dot(unit, v) == 1
        for l, (expansion, _) in enumerate(bank):
            signed = [x*chi(i, j+32*l) for i, x in enumerate(v)]
            assert dot(signed, [row[l] for row in pair]) == (-1)**l*8*eps
            assert abs(dot(signed, expansion[1][1])) == F(1, 2)
    print("16 Walsh pairs, 4 flat vectors, second pivot response 1/2")

    # At the upper endpoint three retained entries have |w_j|=t. Their
    # signs need not be safe throughout this simplex. Four others cross.
    h = 2*eps/(2+eps)
    levels = [1, -1, 1] + [F(1, 2)]*4 + [0]*57
    pair = [(1+eps*d, r*(1-eps*d)) for d, r in zip(levels, tag)]
    c = 1/(4*eps)
    matrices, discarded = freeze(pair, 0, 2*eps, h-1, h, c)
    assert discarded == set(range(3, 7))
    unit = [c*(a-r*b) for (a, b), r in zip(pair, tag)]
    assert dot(unit, unit) == 1
    assert {j for j, x in enumerate(unit) if abs(x) >= F(1, 2)} == {0, 1, 2}
    for rows in matrices:
        squares, _, target = pivots(rows, (c, -c))
        assert squares == [F(1, 2)] and not any(target)
        assert all(rows[j] == (0, 0) for j in range(7))
    assert {j for j, x in enumerate(unit) if x} == discarded | {0, 1, 2}
    print("4 crossings, 3 threshold ties, 7 disagreements")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check()
