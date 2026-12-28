"""Exact width controls with no numerical optimizer."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'dependence'))
from check import identity, mat, mul, rank, points


def merged(n, b, j, last):
    edges = list(combinations(range(n), 2))
    s = len(edges)
    a, cstar = F(1, 2), F(1, 2)/(1-b)
    assert 0 < b < F(1, 2*n)
    c = [F(i+1, 16 if n == 5 else 2*s+1) for i in range(s)]
    c[j] = cstar
    assert len(set(c)) == s
    diag = mat(s, s, lambda i, h: c[i]*int(i == h))
    inc = mat(n, s, lambda i, h: int(i == edges[h][0])-int(i == edges[h][1]))
    p, q = edges[j]
    assert last not in (p, q)
    cycle = [0]*s
    for i, h in [(p, q), (q, last), (last, p)]:
        cycle[edges.index(tuple(sorted([i, h])))] = 1 if i < h else -1
    assert cycle[j] == 1 and all(sum(t*v for t, v in zip(row, cycle)) == 0 for row in inc)
    keep = [i for i in range(s) if i != j]
    x, y = [], []
    for h in keep:
        x.append([int(i == h) for i in range(s+n)])
        y.append([a*int(i == h) for i in range(s)]+diag[h])
    for h in keep:
        x.append([0]*s+[row[h] for row in inc])
        t = [-cycle[h]*int(i == j) for i in range(s)]
        y.append([b*int(i == h)+t[i] for i in range(s)]+t)
    x.append([cstar*int(i == j) for i in range(s)]+[-row[j] for row in inc])
    y.append([(1-b)*int(i == j) for i in range(s)]+[int(i == j) for i in range(s)])
    assert all(abs(t) <= 1 for row in x+y for t in row)
    target = [[a*int(i == h) for h in range(s)]+diag[i] for i in range(s)]
    target += [[b*t for t in row]+[0]*s for row in inc]
    assert len(x) == len(y) == 2*s-1
    assert mul(list(zip(*x)), y) == target
    assert rank(x) == rank(target) == s+n-1 and rank(y) == 2*s-1
    # Enumerate the only column pair where a fractional weight meets a fractional input.
    corr = [-sum(inc[i][h]*cycle[h] for h in keep) for i in range(n)]
    means = [[F(0)]*2 for _ in range(s+n)]
    for u, v in product((0, 1), repeat=2):
        mass = (cstar if u else 1-cstar)*((1-b) if v else b)
        for i in range(s+n):
            w = u*int(i == j) if i < s else -inc[i-s][j]
            add = 0 if i < s else corr[i-s]
            for t, z in enumerate((add+w*v, add+w)):
                m = target[i][j+t*s]
                assert z == 0 or (abs(z) == 1 and m*z > 0)
                means[i][t] += mass*z
    assert all(row == [target[i][j], target[i][j+s]] for i, row in enumerate(means))
    assert points(target, s) == (s*(a-a*a)+2*s*b*(1-b), sum(t*(1-t) for t in c))
    return len(y), points(target, s)


def singleton(b):
    cstar = F(1, 2)/(1-b)
    shifts = set()
    unshifted = set()
    for z, v, du, dx in product((-1, 1), repeat=4):
        for t in (b, 1-b):
            u = du*t
            if (z*u-b) % 1:
                continue
            x = dx*F(1, 2)/u
            if abs(x) > 1:
                continue
            shifts.add(x*v % 1)
            if x*v > 0:
                unshifted.add(x*v)
    assert shifts == {cstar, 1-cstar} and unshifted == {cstar}


if __name__ == '__main__':
    assert __debug__
    for n, b in [(5, F(1, 128)), (6, F(1, 17))]:
        singleton(b)
        cases = 0
        for j, edge in enumerate(combinations(range(n), 2)):
            last = next(i for i in range(n) if i not in edge)
            width, loss = merged(n, b, j, last)
            cases += 1
            if n == 5 and j == 7:
                print('changed eighth', *loss, 'width', width, 'bits', 70*width)
        print('vertices', n, 'b', b, 'merged edges', cases, 'width', width)
    for c in [F(1, 2), F(64, 127), F(63, 127)]:
        w = 20-int(c == F(64, 127))
        print('eighth', c, 'pairwise bits', 980, 'three-wise bits', 70*w)
