"""Independent exact examples for tight routing. Python 3.11, standard library."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product


def det(rows):
    if not rows:
        return 1
    return sum((-1)**j * x * det([r[:j] + r[j + 1:] for r in rows[1:]])
               for j, x in enumerate(rows[0]) if x)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def gram(cols, weights):
    return [[sum(x*y*w for x, y, w in zip(r, s, weights, strict=True))
             for s in zip(*cols)] for r in zip(*cols)]


def shift(H, a):
    return [[x - (i == j)*a for j, x in enumerate(r[:-1])]
            for i, r in enumerate(H[:-1])]


def adj_times(M, g):
    if len(g) == 1:
        return g
    (a, b), (c, d) = M
    x, y = g
    return [d*x - b*y, a*y - c*x]


def cross(name, cols, labels, slope, d_loss):
    # At price 1+t write the omitted direction as (-u,1).
    # Applying [I,u] gives valid coordinates for the projected columns.
    k = len(cols[0]) - 1
    H = gram(cols, [1]*len(cols))
    h = H[-1][-1]
    assert h > 0 and not any(H[-1][:-1])
    assert det([v[:-1] for v in cols[:k]]) == 0
    M = shift(H, h)
    assert M[0][0] > 0 and det(M) > 0
    assert any(det(sub) != 0 for sub in combinations(cols, k + 1))
    # The signed minor is linear in u by the rank-one update formula.
    def minor(u):
        return det([tuple(x + y*v[-1] for x, y in zip(v[:-1], u, strict=True))
                    for v in cols[:k]])
    H2 = gram(cols, [j == 2 for j in labels])
    g = H2[-1][:-1]
    du = [Q(v, det(M)) for v in adj_times(M, g)]
    assert minor(du) == slope
    assert -2*dot(g, du) == d_loss < 0
    # Certify actual signs without knowing the least eigenvalue a.
    # For 0 <= a <= b, G-aI is positive definite. The numerator
    # minor(adj(G-aI) g) is affine in a for these dimensions.
    for t in (Q(-1, 100), Q(1, 100)):
        Z = gram(cols, [1 + t*(j == 2) for j in labels])
        b = Z[-1][-1]
        assert Z[-1][:-1] == [t*x for x in g]
        assert b > 0 and shift(Z, b)[0][0] > 0 and det(shift(Z, b)) > 0
        for a in (0, b):
            v = adj_times(shift(Z, a), Z[-1][:-1])
            assert t*slope*minor(v) > 0
    print(name, ''.join(map(str, labels)), h, det(M), slope, d_loss,
          (h-H2[-1][-1], H2[-1][-1]))
    return du


print("case tasks h det_gap minor_derivative second_loss_derivative excess_pair")
extras = [(0, 1), (2, 1), (2, -1)]
mixed = [(2, 0, 1), (-2, 0, 1), (1, 3, 0)]
separate = [(2, 0, 1), (3, 0, 0), (-2, 0, 1), (1, 3, 0)]
for p, q in ((1, 2), (2, 1)):
    for star in (1, 2):
        cross("extras", extras, [star, p, q], Q(2*(p-q), 5), Q(-8, 5))
        u = cross("mixed", mixed, [p, q, star], Q(3*(q-p), 5), Q(-7, 5))
        if star == p:
            # Actual common positions 0 and 2, with 1 the extra.
            assert det([mixed[i][:-1] for i in (0, 2)]) == 6
            assert 4*u[1]/6 == Q(q-p, 10)
            if p == 1:
                mixed_du = u
    cross("separate", separate, [p, p, q, q], Q(18*(p-q), 103), Q(-56, 103))
print("opposite minor signs certified at prices 99/100 and 101/100")


def four(v):
    return (v[0], v[1], 0, 0)


def unit(j, n=4):
    return tuple(int(i == j) for i in range(n))


# Width four. Common a,c,b,d have column weights 1/4.
# Three large classes add x,y,z respectively, each of weight 1.
a, x, c = map(four, mixed)
A = [tuple(2*z for z in v) for v in (a, c, (0, 0, 10, 0), (0, 0, 0, 10))]
assert det(A) == 24*20*20
assert any(det(sub) for sub in combinations(A + [x], 4))
coords = tuple(Q(det(A[:i] + [x] + A[i+1:]), det(A)) for i in range(4))
assert coords == (Q(-1, 2), 0, 0, 0)
d, y, z = unit(3), unit(0), unit(2)
T = [d, coords, y, z]
assert det(T) == 0 and det([d, unit(1), y, z]) != 0
assert tuple(2*i + j for i, j in zip(coords, y, strict=True)) == (0,)*4
# The unscaled c-coordinate derivative and its contribution to det(T).
change = tuple((4*mixed_du[1]/6)/2*v for v in unit(1))
assert abs(det([d, change, y, z])) == Q(1, 20)
# The same support also allows a dictionary with no singular restriction.
V = [tuple(t**j for j in range(4)) for t in range(7)]
mins = [det(S) for S in combinations(V, 4)]
assert len(mins) == 35 and min(mins) == 12
print("three classes, small row d|xyz, 2x+y=0, absolute slope 1/20")
print("same support, 35 positive four-column minors, minimum", min(mins))

loss = [0, 0]
for pair, keep in [(((1, 0), (0, 2)), 1), (((2, 1), (2, -1)), 0)]:
    G = gram(pair, [1, 1])
    assert G[0][1] == 0 and G[keep][keep] > G[1-keep][1-keep]
    assert (pair[0][keep] == 0) == (keep == 1)
    loss = [v + col[1-keep]**2 for v, col in zip(loss, pair, strict=True)]
assert loss == [2, 1]
print("width one exceptional pair", tuple(loss))

# A support with mixed common tasks. At infinite price only one
# priority column is present. The secondary optimum fixes the rest.
def project(v, *axes):
    return tuple(sum(Q(dot(v, axis), dot(axis, axis))*axis[i] for axis in axes)
                 for i in range(len(v)))


a, y = unit(0, 3), unit(1, 3)
h = (1, -1, 0)
for delta in (Q(1, 8), Q(1, 3), Q(2)):
    x = (1, 1, delta)
    bad = (0, delta, -1)
    assert dot(x, bad) == 0 and project(x, x, bad) == x
    assert project(a, x, bad) == tuple(t/(2+delta**2) for t in x)
    assert dot(project(y, x, bad), bad) == delta
    H1 = gram([a, y], [Q(1, 2), Q(1, 2)])
    low = delta**2/(2*(2+delta**2))
    assert low < Q(1, 2)
    for vec, val in ((h, Q(1, 2)), ((-delta, -delta, 2), low)):
        assert dot(vec, x) == 0
        gain = tuple(dot(row, vec) for row in H1)
        assert tuple(z-b for z, b in zip(gain, project(gain, x))) == tuple(
            val*t for t in vec)
    for j in range(11):
        u = j*delta/10
        v = (1, 1, u)
        if 0 < j < 10:
            price = u/(2*(delta-u)*(2+delta*u))
            H = gram([a, y, x], [Q(1, 2), Q(1, 2), price])
            hi = delta/(2*(delta-u))
            lo = delta*u/(2*(2+delta*u))
            for vec, val in ((v, hi), (h, Q(1, 2)), ((-u, -u, 2), lo)):
                assert all(dot(row, vec) == val*z for row, z in zip(H, vec))
            assert lo < Q(1, 2) < hi
        alpha = 2/(2+delta*u)
        assert 2/(2+delta**2) <= alpha <= 1
        pa, py, px = (project(w, h, v) for w in (a, y, x))
        assert tuple(alpha*c-b for b, c in zip(pa, px)) == py
        assert all(det(pair) for pair in combinations(
            [(1, 0), (0, 1), (-1, alpha), (-1, 2)], 2))
print("mixed common tasks, 27 interior spectra and 6 lexicographic endpoints")

# Exhaust all ordered label strings and collapse by counts for comparison.
cases = {}
strings = 0
for k, d in product(range(1, 7), repeat=2):
    for labels in product((1, 2), repeat=k+d):
        if len(set(labels)) < 2:
            continue
        strings += 1
        C, E = labels[:k], labels[k:]
        for tall in (False, True):
            witnesses = (len(set(E)) == 2, len(set(C)) == 2, k >= 2 and d >= 2)
            passing = (not tall or (len(set(C)) == len(set(E)) == 1
                                    and min(k, d) == 1))
            assert passing == (not tall or not any(witnesses))
            case = "static" if not tall else "tall pass" if passing else (
                "extras", "mixed", "separate")[witnesses.index(True)]
            key = k, d, C.count(1), E.count(1), tall
            assert cases.setdefault(key, case) == case
assert len(cases) == 1314
assert strings == sum(2**(k+d)-2 for k, d in product(range(1, 7), repeat=2))
print("ordered two-task label strings", strings, "count patterns", len(cases))
print(sorted(Counter(cases.values()).items()))

# Conditional means in a nontrivial prescribed joint law.
# A vector target is listed by shared index, private index, task and column.
width = [2, 3]
law = {(0, 0, 1): Q(1, 5), (0, 0, 0): Q(1, 4),
       (1, 1, 1): Q(1, 4), (1, 0, 0): Q(3, 10)}
assert sum(law.values()) == 1
def target(i, j, t, c):
    return (i+2*j-3*c+t, -i+j+2*c-t)

masses = Counter()
moments = Counter()
for (i, j, l), w in law.items():
    for t, n in enumerate(width):
        for c in range(n):
            key = (i, (j, l)[t], t, c)
            masses[key] += w
    for t, n in enumerate(width):
        for c in range(n):
            v = target(i, (j, l)[t], t, c)
            left = tuple(2*n*r for r in v)
            for s, m in enumerate(width):
                for b in range(m):
                    right = int((t, c) == (s, b))
                    key = (i, (j, l)[s], s, b)
                    for h in (0, 1):
                        moments[key, h] += w/(2*n)*left[h]*right
for key, w in masses.items():
    assert tuple(moments[key, h]/w for h in (0, 1)) == target(*key)
print("joint law, recovered target columns", len(masses))
