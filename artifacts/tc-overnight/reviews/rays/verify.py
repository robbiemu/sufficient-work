"""Independent rational checks for two lines, their menus, and the review fixes."""

from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, floor


ANGLES = [(F(c, d), F(s, d)) for c, s, d in
          [(1, 0, 1), (24, 7, 25), (12, 5, 13), (4, 3, 5), (3, 4, 5),
           (7, 24, 25), (0, 1, 1)]]
# A law is (target length, least radius, greatest radius). Zero lower
# endpoint for a cap, equal endpoints for a fixed length.
FIRST = [(F(3, 2), F(5, 4), F(5, 4)), (F(3, 2), 0, F(9, 10)),
         (F(3, 2), 0, F(2))]
SECOND = [(F(4, 5), F(3, 2), F(3, 2)), (F(4, 5), 0, F(16, 25)),
          (F(4, 5), 0, F(4, 5))]
PAIRS = list(product(FIRST, SECOND))
EPS = F(1, 2**40)


def loss(law, dot):
    """Compute the parallel and perpendicular residuals after projection."""
    a, lo, hi = law
    projection = a * abs(dot)
    r = min(hi, max(lo, projection))
    return (projection - r)**2 + a*a*(1 - dot*dot)


def threshold(law, budget):
    """Smallest admissible squared cosine, or None when no angle works."""
    a, lo, hi = law
    if budget < loss(law, F(1)):
        return None
    if a == 0 or hi == 0:
        return F(0)
    if lo == 0 and budget >= a*a - hi*hi:
        return max(F(0), 1 - budget / (a*a))
    return max(F(0), (a*a + hi*hi - budget) / (2*a*hi))**2


def feasible(pair, d, first, second):
    """Check cos(theta_1 + theta_2) <= d without evaluating any angles."""
    u = threshold(pair[0], first)
    v = threshold(pair[1], second)
    if u is None or v is None:
        return False
    t = u + v - 1 - d*d
    return t <= 0 or t*t <= 4*d*d*(1-u)*(1-v)


def check_splits():
    assert all(c*c+s*s == 1 for c, s in ANGLES)
    for law in FIRST + SECOND:
        for c, _ in ANGLES:
            assert threshold(law, loss(law, -c)) == c*c
        assert threshold(law, loss(law, F(1))-EPS) is None
        assert threshold(law, loss(law, F(0))+EPS) == 0
    for law, value in [((F(0), 2, 2), 4), ((F(3), 0, 0), 9), ((F(0), 0, 2), 0)]:
        assert threshold(law, value) == 0 and threshold(law, value-EPS) is None

    count = 0
    endpoints = set()
    # Specify decoder angle and both deviations first, then recover alpha.
    for (b, c), (u, v), (w, z), side in product(ANGLES, ANGLES, ANGLES, [-1, 1]):
        x, y = w*b-side*z*c, w*c+side*z*b
        ca, sa = u*x-side*v*y, u*y+side*v*x
        if ca < 0 or sa < 0:
            continue
        d = ca*b + sa*c
        assert d == u*w-v*z >= 0
        endpoints.add((ca, b))
        for pair in PAIRS:
            first = loss(pair[0], u)
            second = loss(pair[1], x*b+y*c)
            assert feasible(pair, d, first, second)
            assert not feasible(pair, d, first-EPS, second)
            assert not feasible(pair, d, first, second-EPS)
            count += 1
    assert set(product([0, 1], repeat=2)) <= endpoints
    print("Sharp splits, including collinear and perpendicular limits", count)


def check_rotations():
    normals = [(1, 2, 3), (-2, 1, 1), (1, -3, 4), (0, 2, 1), (1, 1, -1)]
    axes = mixtures = 0
    for (a, b), (c, s), pair in product(ANGLES, ANGLES, PAIRS):
        d = a*c+b*s
        # Both endpoints followed by common 3D Householder reflections.
        # Target lines e1 and (a,b,0), decoder lines e1 and (c,s,0).
        points = [(F(1), d), (d, F(1))]
        for i, j, k in normals:
            scale = F(2, i*i+j*j+k*k)
            points.append((1-scale*i*i, d-scale*(a*i+b*j)*(c*i+s*j)))
        losses = [(loss(pair[0], u), loss(pair[1], v)) for u, v in points]
        for current, other in zip(losses, losses[1:]+losses[:1]):
            assert feasible(pair, d, *current)
            axes += 1
            mix = tuple((x+2*y)/3 for x, y in zip(current, other))
            assert feasible(pair, d, *mix)
            mixtures += 1
    print("Common-axis choices and two-point expected budgets", axes, mixtures)

    # Exact y can cost more than the optimum under an upper bound y.
    unit = (F(1), F(0), F(1))
    y = loss(unit, F(3, 5))
    assert y == F(16, 25) and feasible((unit, unit), F(1), 0, y)
    # Collinear targets and decodes have identical angles in every frame.
    assert y > loss(unit, F(1))
    # Different mode-specific fixed radii can make randomization strictly help.
    one, two = (F(1), 1, 1), (F(1), 2, 2)
    pairs = [(one, two), (two, one)]
    costs = [tuple(loss(law, F(1)) for law in pair) for pair in pairs]
    assert costs == [(0, 1), (1, 0)]
    assert not any(feasible(pair, F(1), F(1, 2), F(1, 2)) for pair in pairs)
    print("Exact-y example", y, "and variable-radius mixture", (costs[0][0]+costs[1][0])/2)


def check_ties():
    # In eighth-turns the two signed books have even and odd indices.
    # A tie goes to the next counterclockwise vector in the book.
    def nearest(u, parity):
        def key(v):
            forward = (v-u) % 8
            return min(forward, 8-forward), forward
        return min(range(parity, 8, 2), key=key)

    # Collinear targets have one common phase up to private sign flips.
    # At the two endpoint budgets, one of the two books must align exactly.
    endpoints = []
    for parity in [1, 0]:
        pairs = {(nearest(u+i, 0) % 4, nearest(u+j, 1) % 4)
                 for u in range(parity, 8, 2) for i, j in product([0, 4], repeat=2)}
        endpoints.append(sorted(pairs))
    assert endpoints == [[(0, 3), (2, 1)], [(0, 1), (2, 3)]]
    print("Literal direction pairs at the two endpoints under fixed ties", *endpoints)


def check_metric():
    # Euclidean ties give 200*x + 40*y = 191. The boundary points have
    # numerators (955 +/- sqrt(t), 191 -/+ 5 sqrt(t)) over 1040.
    assert F(1, 25) < F(1, 16)
    assert 400*(1+F(1, 25)-F(9, 16)) == 191
    assert (200*5+40*4)**2 < 191**2*41
    t = 5119
    assert 955**2 + 191**2 + 26*t == 1040**2 and 955 == 5*191
    assert 200*955+40*191 == 191*1040 and 200 == 40*5
    # Coefficients of the two constrained losses, scaled by 2080.
    first = (2080*F(25, 16)-3*955, -3)
    second = (2080*F(66, 25)-4*(955+F(4, 5)*191), -4*(-1+4))
    assert first == (385, -3) and second == (1060, -12)
    assert first[0]-2080*F(1, 16) == 3*85 and t < 85**2
    assert second[0]-first[0] == 9*75 and t < 75**2
    print("Favorable Euclidean minimum (385 - 3 sqrt(5119))/2080 > 1/16")


def check_designs():
    count = 0
    for m, n, modes in product([1, 2, 3, 5, 7, 9, 11], repeat=3):
        period = 4*m*n*modes
        centers = set()
        for mode in range(modes):
            a = [(-2*i*n) % period for i in range(m)]
            b = [2*mode*m*n+2*j+1 for j in range(n)]
            for i, j in product(a, b):
                centers.add(min((i-j) % period, (j-i) % period))
        # In units pi/period check the endpoints and every interior gap.
        ordered = sorted(centers)
        assert len(ordered) == m*n*modes and ordered[0] == 1
        assert ordered[-1] == period//2-1
        assert all(j-i == 2 for i, j in zip(ordered, ordered[1:]))
        count += 1
    print("Exact projective covers with conditional separate books", count)
    for m in range(2, 7):
        v = m*(m-1)+1
        total = optimal = 0
        for others in combinations(range(1, v), m-1):
            book = (0,)+others
            distances = sorted([0]+[min(j-i, v+i-j) for i, j in combinations(book, 2)])
            radius = max(v-2*distances[-1],
                         max(j-i for i, j in zip(distances, distances[1:])))
            assert radius >= 1  # Units pi/(2v).
            residues = {(j-i) % v for i in book for j in book if i != j}
            assert (radius == 1) == (len(residues) == v-1)
            total += 1
            optimal += (radius == 1)
        assert optimal > 0
        print("Identical anchored subsets, m, total, optimal", m, total, optimal)


def check_clarifications():
    # Two rank-one square witnesses with the same row Gram and loss two.
    x, y = ((1, 0), (0, 0)), ((0, 1), (0, 0))
    def gram(matrix):
        return [[sum(a*b for a, b in zip(u, v)) for v in matrix] for u in matrix]
    assert gram(x) == gram(y)
    assert sum((a-b)**2 for u, v in zip(x, y) for a, b in zip(u, v)) == 2
    assert {(1-s)**2 for s in [-1, 1]} == {0, 4}
    # Best loss approximating I by freely scaled coordinate columns after
    # private axes are optimized. Count the missing singular directions.
    linked = [(0, 0), (1, 1)]
    assert min(2-len(set(cols)) for cols in linked) == 1
    assert min(2-len(set(cols)) for cols in product(range(2), repeat=2)) == 0
    print("Rectangular slack and linked-dictionary boundaries verified")

    fractions = {F(i, d) for d in range(1, 36) for i in range(1, d+1)}
    checks = 0
    for m, h in product(range(1, 33), sorted(fractions)):
        k = floor(m*h)
        if not k:
            continue
        q = ceil(1/h)
        h0 = max(F(k, m), F(1, q))
        assert h0 <= h and floor(m*h0) == k and ceil(1/h0) == q
        checks += 1
    print("Rational circle-width replacements preserving both counts", checks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_splits()
    check_rotations()
    check_ties()
    check_metric()
    check_designs()
    check_clarifications()
