"""Independent rational regressions for the nearest-rounding and nearest-cells notes."""
from fractions import Fraction as F
from itertools import product


def dot(v, w):
    return sum(a * b for a, b in zip(v, w, strict=True))


def loss(v, w):
    return sum((a - b)**2 for a, b in zip(v, w, strict=True))


def mul(A, v):
    return tuple(dot(row, v) for row in A)


def det(A):
    (a, b), (c, d) = A
    return a * d - b * c


def winners(v, words):
    costs = [loss(v, w) for w in words]
    return [i for i, cost in enumerate(costs) if cost == min(costs)]


def radius_exceeds(r2, s2, b):
    p = r2 + s2 - b
    return p > 0 and p*p > 4*r2*s2


def fixed(q, delta):
    eps, t, g = delta/10, delta/(2*q), 100*q/delta
    a = 1 + delta
    c1, c2 = (a,)*q + (0,), (1,)*q + (g,)
    books = []
    for end in (0, 1):
        words = [(1,)*q + (end,)]
        for j, sign in product(range(q+1), (1, -1)):
            words.append(tuple(1 + sign*eps*(j == i) for i in range(q)) + (end + sign*eps,))
        books.append(words)

    below, all_costs, threshold = [], [], []
    count = 0
    for j in range(q+1):
        def decode(v):
            return (v[0] + (t*v[j] if j < q else 0),) + v[1:q] + (g*v[-1],)

        left, right = [[decode(v) for v in book] for book in books]
        assert all(radius_exceeds(dot(z, z), dot(c1, c1), 64*q*q) for z in left[1:])
        assert all(radius_exceeds(dot(z, z), dot(c2, c2), t*t) for z in right[1:])
        costs1 = [loss(c1, z) for z in left]
        costs2 = [loss(c2, z) for z in right]
        all_costs.extend(costs1)
        for i, d in enumerate(costs1):
            for m, b in enumerate(costs2):
                count += 1
                if b < t*t:
                    assert j == q and m == 0
                    below.append((d, i))
                if b <= t*t:
                    threshold.append(d)
    high = q*delta**2 - 2*delta*eps + (g*g+1)*eps**2
    assert min(below) == (q*delta**2, 0)
    assert min(d for d, i in below if i) == high
    assert min(threshold) == min(all_costs) == q*delta**2 - 2*delta*t + t*t
    ties = winners(c1, books[0])
    assert len(ties) == q and all((high, i) in below for i in ties)

    # At a fixed pair of last-coordinate offsets the horizontal extrema
    # occur when all mixed deviations have the appropriate common sign.
    for r, s in product((-eps/2, eps/2), repeat=2):
        rho = r/(1+s)
        for step in (-eps, eps):
            lo, hi = [1 + e - r - rho*(1 + step - s) for e in (-eps, eps)]
            assert 0 < lo <= hi
            top = (1 + q*t/2)*hi + rho + abs(rho)*t
            assert top <= 1 + 45*delta/76 < 1 + 3*delta/5
    return count


def planar(delta):
    a, t, g = 1 + delta, delta/2, 100/delta
    v, w = (1, g), (1+t, g)
    R2, S2 = dot(v, v), dot(w, w)
    assert S2 > R2 and (R2 + S2 - t*t)**2 < 4*R2*S2
    r = t/(10*g*g)
    c, s = (1-r*r)/(1+r*r), 2*r/(1+r*r)
    d2 = (c+g*s, g*c-s)
    b = loss(d2, v)
    assert b > 0 and radius_exceeds(R2, S2, b)
    # Recover both orientations by reflection through d2, then both signs.
    rot = (a*c, -a*s)
    ref = tuple(2*a*x/R2-y for x, y in zip(d2, rot))
    choices = []
    for vec, sign in product((rot, ref), (-1, 1)):
        d1 = tuple(sign*x for x in vec)
        assert dot(d1, d1) == a*a and dot(d1, d2) == sign*a
        if d1[0] <= 1 + 3*delta/5:
            assert d1[0] < 0
            choices.append(loss(d1, (1, 0)))
    assert len(choices) == 2
    assert min(choices) == a*a + 1 + 2*a*((g*g-1)*c-2*g*s)/R2
    if delta == 1:
        assert b == F(40004, 40000000001)
        assert min(choices) == F(3600039680010009, 400040000010001)
    # At the radial threshold the shortest rotation has cosine dot(v,w)/(RS).
    u = dot(v, w)
    assert u*u + det((v, w))**2 == R2*S2
    assert (a*u)**2 > (1+t/2)**2*R2*S2
    assert (2*a*(1+t)*u)**2 > (a*a+(1+t)**2-delta**2)**2*R2*S2
    # Rotate by a positive angle strictly smaller than the radial alignment angle.
    r = t/(3*g)
    c, s = (1-r*r)/(1+r*r), 2*r/(1+r*r)
    assert 0 < s*u < c*t*g and 1+t/2 < a*c
    d1, d2 = (a*c, -a*s), (c+g*s, g*c-s)
    b = loss(d2, w)
    assert (R2 + S2 - b)**2 < 4*R2*S2 and b < t*t
    assert dot(d2, w) == u*c + t*g*s
    assert (delta-t)**2 < loss(d1, (1+t, 0)) < delta**2


def algebra():
    # All four weights are singular and span two independent differences.
    # The private centers coincide at zero. Two interior preimages suffice.
    y1, y2 = (F(1, 2), F(-1, 2), 0), (0, 0, F(1, 2))
    box = [(0, 0, 0)] + [tuple(s*(i == j) for i in range(3))
                           for s, j in product((-2, 2), range(3))]
    assert winners(y1, box) == winners(y2, box) == [0]
    codes = list(product((0, 1), repeat=2))
    for i, (a, b) in enumerate(codes):
        X = ((a, a-2, 0), (b, b, 2), (1, 1, 0))
        assert mul(X, y1) == (1, 0, 0) and mul(X, y2) == (0, 1, 0)
        assert -2*det((X[0][:2], X[2][:2])) == -4
        assert winners((X[0][0], X[1][1]), codes) == [i]
    # Fix X e1=2 e1 and X e2=e2. The two margins force X33=m.
    for m, z in product((0, 2), range(-1, 4)):
        diag = (2, 1, z)
        left = (1, 1, m)
        margins = [loss(diag, (2, 1, m+s))-loss(diag, left) for s in (-1, 1)]
        assert margins == [2*(z-m), 2*(m-z)]
        assert (min(margins) >= 0) == (z == m)
        assert min(margins) <= 0
    # Compare abstract and actual paired losses at h=(1,-1).
    high = [(0, 0, s, 1) for s in (1, -1)]
    low = [(F(3, 5), F(4, 5), s) for s in (1, -1)]
    for pair in (low, high):
        assert [dot(x, x) for x in pair] == [2, 2] and dot(*pair) == 0
    z = [(1, 0, 0), (0, 1, 0)]
    assert [loss(v, w+(0,)) for v, w in zip(high, z)] == [3, 3]
    assert [loss(v, w) for v, w in zip(low, z)] == [F(9, 5), F(7, 5)]
    print("Dependent differences and singular words passed for four weight choices")
    print("Weak feasibility forces X33=m, with singularity at m=0 and ties at m=2")
    print("Residual Gram with h=(1,-1) improves (3,3) to (9/5,7/5)")


def lift():
    # Full-rank weight difference. Start at X, then recover each Y by Cramer's rule.
    U, W = (1, 0, 0, 2), (2, -1, 1, 3)
    D = ((2, -1), (1, 1))
    counts = [0, 0, 0]
    for a, b, c, d in product(range(-2, 3), repeat=4):
        den = a*d-b*c
        if not den:
            continue
        Y = ((F(2*d-b, den), F(-d-b, den)), (F(a-2*c, den), F(a+c, den)))
        w = 1/max(map(abs, Y[0]+Y[1]+(det(Y), F(1))))
        u = det(Y)*w
        T = tuple(tuple(x*w for x in r) for r in Y)
        assert 0 < w <= 1 and det(T) == u*w
        J = ((T[1][1], -T[0][1]), (-T[1][0], T[0][0]))
        coeff = tuple(dot(row, col) for row in D for col in zip(*J))
        X = (a, b, c, d)
        assert coeff == tuple(u*x for x in X)
        scaled = u*(dot(W, W)-dot(U, U)) - 2*(dot(coeff, W)-dot(coeff, U))
        assert scaled == u*(loss(X, W)-loss(X, U))
        counts[int(u > 0)] += 1
        counts[2] += int(scaled == 0)
    assert min(counts) > 0
    print("Full-rank weight difference, negative and positive lifts, ties", *counts)


def priority():
    # The left words share row two. Book order specifies priority.
    weights = [(F(11, 10), 0), (1, 0), (F(9, 10), 0),
               (1, F(9, 10)), (1, F(-9, 10))]
    eps = F(1, 12)
    private = [(1, 0)] + [(1 + j*s, s) for j, s in product((0, 1), (eps, -eps))]
    assert all(120*abs(v[1])-2 >= 8 for v in private[1:])
    assert all(radius_exceeds(120**2+t*t, 1, 1) for i, (_, t) in enumerate(weights) if i != 1)
    # Bilinear maximum over the two closed cells by the product of their corners.
    xs = list(product((F(19, 20), F(21, 20)), (-F(9, 20), F(9, 20))))
    ys = [(1+t-r, r) for t, r in product((-eps, eps), (-eps/2, eps/2))]
    assert all(1 in winners(x, weights) for x in xs)
    assert all(winners(y, private)[0] == 0 for y in ys)
    best, x0, y = max((dot(x, y), x, y) for x, y in product(xs, ys))
    assert best == F(6, 5) and y == (F(9, 8), F(-1, 24))
    assert all(x[0] == F(21, 20) for x, v in product(xs, ys) if dot(x, v) == best)
    assert winners(x0, weights) == [0, 1, 4]
    previous = 100
    for j in list(range(5, 21)) + [None]:
        r = F(1, 2) + (F(1, 2**j) if j else 0)
        d1 = (2*(1-r*r)/(1+r*r), 4*r/(1+r*r))
        d2 = (-d1[1]/2, d1[0]/2)
        x = ((d1[0]-x0[1]*y[1])/y[0], x0[1])
        X = (x, (0, d1[1]/y[1]))
        assert det(X) != 0 and mul(X, y) == d1
        assert dot(d1, d1) == 4 and dot(d2, d2) == 1 and dot(d1, d2) == 0
        assert 1 in winners(x, weights) and (winners(x, weights)[0] == 1) == (j is not None)
        cost = loss(d1, (1, 0))
        assert previous > cost >= F(13, 5)
        assert (cost > F(13, 5)) == (j is not None)
        previous = cost
    print("Priority boundary, 16 improving rational witnesses above 13/5")
    print("At h=6/5 favorable ties give 13/5 and the specified priority rejects U")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this check.")
    deltas = (F(1), F(2, 3), F(3, 8), F(1, 32))
    count = sum(fixed(q, d) for q, d in product((1, 2, 4, 6), deltas))
    print("Fixed-axis candidate triples across widths 2, 3, 5, 7", count)
    for d in deltas:
        planar(d)
    print("Planar sign, reflection, radial endpoint and interior checks", *deltas)
    algebra()
    lift()
    priority()
