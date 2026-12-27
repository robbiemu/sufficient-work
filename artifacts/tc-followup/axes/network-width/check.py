"""Exact small examples for the two width tests. Run with Python 3.11 -B."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, floor


def matrix(m, n, f):
    return tuple(tuple(f(i, j) for j in range(n)) for i in range(m))


def transpose(a):
    return tuple(zip(*a))


def multiply(a, b):
    assert len(a[0]) == len(b)
    return tuple(tuple(sum(x*y for x, y in zip(u, v)) for v in transpose(b)) for u in a)


def scale(a, q):
    return tuple(tuple(q*x for x in row) for row in a)


def eliminate(a):
    z = [list(map(Q, row)) for row in a]
    rank, det = 0, Q(1)
    for j in range(len(z[0])):
        for i in range(rank, len(z)):
            if z[i][j]:
                z[i], z[rank] = z[rank], z[i]
                p = z[rank][j]
                det *= p * (-1 if i != rank else 1)
                for h in range(rank + 1, len(z)):
                    if z[h][j]:
                        f = z[h][j] / p
                        z[h] = [x-f*y for x, y in zip(z[h], z[rank])]
                rank += 1
                break
    return rank, abs(det) if rank == len(z[0]) == len(z) else Q(0)


def nonzero_volumes(a):
    return {eliminate(rows)[1] for rows in combinations(a, len(a[0]))} - {0}


def sign(x):
    return (x > 0) - (x < 0)


def draws(a, shifted=False):
    """One shared uniform, partitioned at every change of a decoded entry."""
    def cut(x):
        return ceil(x)-x if shifted else abs(x)

    points = sorted({0, 1} | {cut(x) for row in a for x in row})
    for l, h in zip(points, points[1:]):
        def label(x):
            return floor(x+l) if shifted else sign(x) * (l < abs(x))

        yield h-l, tuple(tuple(map(label, row)) for row in a)


def verify(name, x, y, atoms, split, exact=True):
    t = multiply(x, y)
    law = [(p, u, v, multiply(u, v)) for p, u, v in atoms]
    assert sum(p for p, *_ in law) == 1 and all(p > 0 for p, *_ in law)
    losses = [Q(0), Q(0)]
    for index, center in enumerate((x, y, t), 1):
        for i, row in enumerate(center):
            for j, a in enumerate(row):
                assert abs(a) <= 1
                pairs = [(atom[0], atom[index][i][j]) for atom in law]
                assert sum(p*z for p, z in pairs) == a
                if exact or index != 3:
                    assert all(z in (floor(a), ceil(a)) for p, z in pairs)
                if index == 3:
                    err = sum(p*(z-a)**2 for p, z in pairs)
                    assert err >= abs(a)-a*a
                    if exact:
                        assert err == abs(a)-a*a
                    losses[j >= split] += err
    print(name, "atoms", len(law), "bits", 2*len(y)*(len(x)+len(y[0])), "losses", *losses)
    return tuple(losses)


def pivot_grid():
    # Two adjacent labels per pivot. A coupling is fixed by its (1,1) mass.
    # A forbidden cell has zero mass at a feasible endpoint or at both.
    passed = tested = failed = 0
    for a, b, c, d in product((-1, 0, 1), repeat=4):
        f = ((1, 0), (0, 1), (a, b), (c, d))
        good = True
        for p, q in product(range(-4, 5), repeat=2):
            t = [u*p+v*q for u, v in f]
            if max(map(abs, t)) > 4:
                continue
            tested += 1
            def works(h):
                masses = (4-p%4-q%4+h, q%4-h, p%4-h, h)
                for w, (i, j) in zip(masses, product((0, 1), repeat=2)):
                    if w:
                        for (u, v), r in zip(f, t):
                            z = u*(p//4+i) + v*(q//4+j)
                            if not r//4 <= z <= -(-r//4):
                                return False
                return True
            endpoints = works(max(0, p%4+q%4-4)), works(min(p%4, q%4))
            if not any(endpoints):
                good = False
                failed += 1
        assert good == (nonzero_volumes(f) == {1})
        passed += good
    print("81 pivot frames, universal on grid", passed, "targets", tested, "failures", failed)


def network():
    # Four potentials, followed by the four oriented differences on a cycle.
    f = matrix(8, 4, lambda i, j: int(i%4 == j) - int(i >= 4 and (i+1)%4 == j))
    h = scale(matrix(4, 8, lambda i, j: 3*int(i == j) if j < 4
                     else (2, 1, 0, -1)[(j-i)%4]), Q(1, 16))
    t = multiply(f, h)
    assert nonzero_volumes(f) == {1} and len(nonzero_volumes(transpose(h))) > 1
    assert sum(x*x for row in t for x in row) == Q(45, 64)
    assert all(eliminate(transpose(t)[j:j+4])[0] == 4 for j in (0, 4))
    for k in (4, 6):
        x = matrix(8, k, lambda i, j: f[i][j] if j < 4 else Q(i == 0 and j == 4, 2))
        y = matrix(k, 8, lambda i, j: h[i][j] if i < 4 else Q(i == 5 and j == 7, 4))
        # Supply a different exact pair in the same orbit via a shear.
        def shear(s):
            return matrix(k, k, lambda i, j: int(i == j) + s*int(i == 0 and j == k-1))
        a, b = multiply(x, shear(-2)), multiply(shear(2), y)
        assert multiply(a, b) == multiply(x, y) == t
        assert multiply(a, shear(2)) == x and multiply(shear(-2), b) == y
        assert [eliminate(z)[0] for z in (a, b, t)] == [2+k//2, 2+k//2, 4]
        atoms = [(p*q, u, v) for p, u in draws(x) for q, v in draws(y, shifted=True)]
        assert verify("cycle", x, y, atoms, 4) == (Q(117, 64), Q(71, 32))
        rev = [(p, transpose(v), transpose(u)) for p, u, v in atoms]
        assert verify("transpose", transpose(y), transpose(x), rev, 4) == (Q(97, 64), Q(81, 32))


def matched(x, y):
    t = multiply(x, y)
    # Row indices selected by each of the two slots, then unused slots.
    step = abs(x[0][0])
    blank = 1-3*step
    schedule = [(step, pair) for pair in ((0, 1), (2, 3), (3, 2))]
    schedule.append((blank, (None, None)))

    def mass(i, l, j):
        a = t[i][j]
        same = [max(0, sign(a)*x[i][h]*y[h][j]) for h in range(2)]
        return abs(a)*same[l]/sum(same) if a else 0

    for p, rows in schedule:
        u = matrix(4, 2, lambda i, l: sign(x[i][l])*int(rows[l] == i))
        def mean(l, j):
            i = rows[l]
            if i is None:
                q = (abs(y[l][j])-sum(mass(h, l, j) for h in range(4)))/blank
            else:
                q = mass(i, l, j)/abs(x[i][l])
            assert 0 <= q <= 1
            return sign(y[l][j])*q
        for q, v in draws(matrix(2, len(y[0]), mean)):
            yield p*q, u, v


def boundary():
    f = ((1, 0), (0, 1), (1, 1), (1, -1))
    assert nonzero_volumes(f) == {1, 2}
    assert multiply(transpose(f), f) == ((3, 0), (0, 3))
    for s in (Q(1, 12), Q(1, 24), Q(1, 2400)):
        x, y = scale(f, Q(1, 6)), scale(transpose(f), 6*s)
        opt = verify(f"mixed {s}", x, y, matched(x, y), 2)
        assert opt == (6*s-6*s*s, 8*s-12*s*s)
        g = scale(transpose(f), s)
        det = [(p, f, v) for p, v in draws(g)]
        left = verify("fixed weight", f, g, det, 2, exact=False)
        rev = [(p, transpose(v), transpose(u)) for p, u, v in det]
        right = verify("fixed inputs", transpose(g), transpose(f), rev, 2, exact=False)
        assert left == right == (opt[0], opt[1]+4*s)

    # Direct replay of (3) in both directions with partial sign cancellation.
    j = scale(((70, -10), (-10, -70), (15, -20), (12, 9), (16, 12)), Q(1, 75))
    assert multiply(transpose(j), j) == ((1, 0), (0, 1))
    assert len(nonzero_volumes(j)) > 1
    t = scale(multiply(f, transpose(j)), Q(1, 16))
    x, y = scale(multiply(t, j), 2), scale(transpose(j), Q(1, 2))
    assert multiply(x, y) == t and x == scale(f, Q(1, 8))
    assert 16*4*Q(3, 16**2) <= 1
    atoms = list(matched(x, y))
    verify("norm test", x, y, atoms, 2)
    rev = [(p, transpose(v), transpose(u)) for p, u, v in atoms]
    verify("norm transpose", transpose(y), transpose(x), rev, 2)


def simplex():
    edges = list(combinations(range(5), 2))
    d = matrix(5, 10, lambda i, j: int(edges[j][0] == i)-int(edges[j][1] == i))
    assert multiply(d, transpose(d)) == matrix(5, 5, lambda i, j: 5*int(i == j)-1)
    c = matrix(15, 20, lambda i, j:
               (Q(i == j, 2) if j < 10 else Q((i+1)*(i+10 == j), 16)) if i < 10
               else (Q(d[i-10][j], 128) if j < 10 else 0))
    x = matrix(15, 14, lambda i, j: int(i == j) - int(i == 14 and j >= 10))
    assert nonzero_volumes(x) == {1} and eliminate(c)[0] == 14
    assert Q(1, 4)+Q(5, 128**2)+Q(100, 256) < 1 and 16**2 >= 16*15
    for s in (1, Q(1, 16)):
        t = scale(c, s)
        y = t[:14]
        assert multiply(x, y) == t
        law = [(p, x, v) for p, v in draws(y)]
        losses = verify(f"simplex {s}", x, y, law, 10)
        assert losses == (s*Q(165, 32)-s*s*Q(10245, 4096), s*Q(55, 16)-s*s*Q(385, 256))


if __name__ == "__main__":
    pivot_grid()
    network()
    boundary()
    simplex()
