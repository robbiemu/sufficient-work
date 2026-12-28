"""Independent exact checks for positive-vectors.md. Run with Python 3.11."""

from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations, product


def dot(u, v):
    return sum(x * y for x, y in zip(u, v, strict=True))


def norm2(v):
    return dot(v, v)


def dist2(u, v):
    return sum((x - y) ** 2 for x, y in zip(u, v, strict=True))


def projection(h, p):
    # Costs use integer-scaled Cauchy-Binet minors. Minimize over row
    # histograms first, then choose p-1 rows giving the prescribed totals.
    L = 10 * h * h
    a = tuple(L + j for j in range(h - 1)) + (2 * L,)
    twice_b = tuple(L + v for v in a[:-1]) + (6 * L,)
    lifts = tuple(x + 3 * y for x, y in zip(a, twice_b))

    def cost(x):
        return sum((a[j] * x[k] - a[k] * x[j]) ** 2
                   for j, k in combinations(range(h), 2))

    scores = {}
    for ids in product(range(h), repeat=h):
        counts = tuple(ids.count(j) for j in range(h))
        value = cost(tuple(lifts[j] for j in ids))
        scores[counts] = min(value, scores.get(counts, value))

    @cache
    def minimax(remaining):
        if not any(remaining):
            return 0
        options = []
        for counts, value in scores.items():
            tail = tuple(x - y for x, y in zip(remaining, counts))
            if min(tail) >= 0:
                options.append(max(value, minimax(tail)))
        return min(options)

    target = 9 * (norm2(a) * norm2(twice_b) - dot(a, twice_b) ** 2)
    assert minimax((p - 1,) * h) == target > 0


targets = ((1, 1), (2, 2), (4, 7), (11, 20))
scales = (2, 2, 3, 3)


def flatten(order):
    # Coordinates of each slot are adjacent.
    return tuple(x for k in order for x in targets[k])


def minors(P, order, group):
    # Stacked least-squares residual via Gram determinant ratios.
    rows = []
    for k in group:
        i = 4 * (order.index(k) // 2)
        for j in range(2):
            rows.append((P[i+j], P[i+2+j], (1 + j) * scales[k]))

    def area(a, b):
        return a[0] * b[1] - a[1] * b[0]

    den = sum(area(a, b) ** 2 for a, b in combinations(rows, 2))
    num = sum((a[2]*area(b, c) + b[2]*area(c, a) + c[2]*area(a, b)) ** 2
              for a, b, c in combinations(rows, 3))
    return num, den


def mixed():
    records = []
    for tail in permutations((1, 2, 3)):
        if tail[0] == 1:
            continue
        order = (0,) + tail
        P = flatten(order)
        for labels in product((0, 1), repeat=3):
            ids = (0,) + labels  # quotient by swapping the two second words
            groups = tuple(tuple(k for k, v in enumerate(ids) if v == b)
                           for b in sorted(set(ids)))
            loss = sum(Q(*minors(P, order, g)) for g in groups) / 4
            records.append((loss, order, groups))
    records.sort()
    best = {o: min(c for c, t, _ in records if t == o) for _, o, _ in records}
    assert len(records) == 32
    assert [best[o] for o in sorted(best)] == [
        Q(5, 4), Q(101, 292), Q(2909, 2768), Q(1565, 7252)]
    C, order, groups = records[0]
    assert order == (0, 3, 2, 1) and groups == ((0, 2), (1, 3))
    assert records[1][0] > C
    print("Mixed rows, modulo second-word swaps, 32 cases")
    for o in sorted(best):
        print(" ", o, best[o])
    print("Unique minimizing groups", groups, "gap to runner-up", records[1][0] - C)
    return C, order, groups


def transitions(C, order, groups):
    P = flatten(order)

    def partial(i):
        # Moving one entry changes only one column in each stacked matrix.
        # Every minor is affine in the step, so central differences of its
        # squared sum differentiate the numerator and denominator exactly.
        def move(d):
            return P[:i] + (P[i] + d,) + P[i+1:]
        result = Q()
        for group in groups:
            a, b = minors(P, order, group)
            u, v = minors(move(1), order, group)
            r, s = minors(move(-1), order, group)
            result += Q((u-r)*b - (v-s)*a, 2*b*b)
        return result / 4

    grad = tuple(partial(i) for i in range(8))
    H2 = 4 * norm2(grad)
    assert H2 == Q(4455805000, 5959274797)
    E = tuple(-4 * x / H2 for x in grad)
    assert norm2(E) / 4 == 1 / H2 and dot(E, grad) == -1
    W = ((Q(1410, 1813), Q(270, 1813)), (Q(2510, 5439), Q(1445, 5439)))

    def second(U):
        err = 0
        for group, w in zip(groups, W):
            for k in group:
                i = 4 * (order.index(k) // 2)
                y = (U[i]*w[0] + U[i+2]*w[1], U[i+1]*w[0] + U[i+3]*w[1])
                err += dist2(y, (scales[k], 2*scales[k]))
        return err / 4

    def point(t):
        return tuple(x + t*y for x, y in zip(P, E))

    assert second(P) == C
    R = (second(point(1)) + second(point(-1))) / 2 - C
    assert R > 0
    print("H^2", H2, "and fixed-word curvature coefficient", R)
    tests = 0
    for A, tau in product((32, 65, 317, 4096), (0, Q(1, 7), Q(439, 1000), 1)):
        t = (tau + Q(1, A)) / A**2
        U = point(t)
        assert max(map(abs, U + W[0] + W[1])) <= A
        assert dist2(P, U) / 4 == t*t / H2
        assert second(U) == C - t + R*t*t <= C - tau / A**2
        tests += 1
    print("Feasible mixed perturbations", tests, "including tau zero")


def sharp(A, theta):
    # Explicit physical matrices and vectors for the one-bit upper bound.
    d = Q(A-4)
    u = 3 * theta / d**2
    s = Q(7, 5)
    low = tuple((1 + t*u*(d/6-s), -1 + t*u*(d/6+s))
                for t in (Q(-1, 2), Q(1, 2)))
    high = ((1 + d/2, -1 + d/2), (1 + d, -1 + d))
    first = ((Q(1, 2)+3/d, -Q(1, 2)+3/d), (1+9/d, -1+9/d))
    a = 9*s/d + (d if theta else 0)
    second = ((a+Q(3, 2), a-Q(3, 2)), (3/d, 3/d))
    assert all(abs(x) <= A for row in low+high+first+second for x in row)
    D1 = D2 = 0
    for k in range(4):
        i, j = divmod(k, 2)
        M = (low, high)[i]
        D1 += dist2(tuple(dot(r, first[j]) for r in M), targets[k])
        D2 += dist2(tuple(dot(r, second[i]) for r in M), (scales[k], 2*scales[k]))
    assert D2 / 4 == (2-theta)**2 / 4
    assert D1 / 4 == Q(9, 40) * theta**2 / d**4
    return D1 / 4


if __name__ == "__main__":
    for h, p in product(range(2, 6), repeat=2):
        projection(h, p)
    print("Projection minimax gives 36 times residual norm squared for all 16 pairs p,h=2..5")
    transitions(*mixed())
    for A, theta in product((16, 37, 4096), (Q(), Q(1, 10**8), Q(2, 3), Q(3, 2), Q(2))):
        sharp(A, theta)
    assert sharp(16, Q(2)) == Q(1, 23040)
    print("Sharp one-bit code, 15 tests including B=0 and B=1, A=16 loss at B=0", sharp(16, Q(2)))
