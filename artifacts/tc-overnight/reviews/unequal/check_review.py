"""Independent finite checks for unequal-planes.md, Python 3.11 standard library."""

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, permutations, product
from math import asin, atan2, cos, hypot, pi, sin, sqrt


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def subsets(indices):
    for n in range(len(indices) + 1):
        yield from combinations(sorted(indices), n)


def frame(i, j, a, b, d, extra):
    rows = [[a * (k == i) + b * (k == j) for k in range(5)]]
    return rows + [[d * (k == z) for k in range(5)] for z in extra]


def overlap():
    # By signed permutation, fix the first rotation on (0,1). Keep integers
    # by scaling each frame. H is the compression, with scale (5d)^2.
    shared = disjoint = two = unequal = 0
    for u in subsets({2, 3, 4}):
        x = frame(0, 1, 4, 3, 5, u)
        for i, j in permutations(range(5), 2):
            for v in subsets(set(range(5)) - {i, j}):
                for (a, b, d), sign in product([(4, 3, 5), (12, 5, 13)], [-1, 1]):
                    y = frame(i, j, a, sign * b, d, v)
                    cross = [[dot(m, n) for n in y] for m in x]
                    h = [[dot(m, n) for n in cross] for m in cross]
                    k = [[(5*d)**2 * z - dot(m, n) for z, n in zip(m, h)] for m in h]
                    diag = [row[r] for r, row in enumerate(k)]
                    tr2 = sum(dot(row, row) for row in k)
                    unequal += len(x) != len(y)
                    if min(i, j) < 2:
                        # K is PSD. This identity is equivalent to rank <= 1.
                        assert sum(diag)**2 == tr2
                        shared += 1
                    else:
                        assert tr2 == dot(diag, diag)
                        expected = []
                        if (0 in v) != (1 in v):
                            expected.append((12*d*d)**2)
                        if (i in u) != (j in u):
                            expected.append((25*a*b)**2)
                        assert sorted(filter(bool, diag)) == sorted(expected)
                        disjoint += 1
                        two += len(expected) == 2
    print("planes: overlap", shared, "disjoint", disjoint, "two folds", two, "unequal ranks", unequal)


def turn(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def difference(u, v):
    return dot(u, v), u[1]*v[0] - u[0]*v[1]


def norm(x):
    return sum(map(abs, x))


def pivots(m, polar, rank, excess, counts):
    if (1 + excess)**2 >= 2:
        return
    selected = [(x, y) for x, y in zip(m, polar) if 2*dot(y, y) > 1]
    assert len(selected) == rank
    ids = [max(range(6), key=lambda i: abs(x[i])) for x, y in selected]
    assert len(set(ids)) == rank
    cols = [x for x, y in selected]
    for j, k in enumerate(ids):
        v = [z / cols[j][k] for z in cols[j]]
        cols = [v if i == j else [z - row[k]*a for z, a in zip(row, v)]
                for i, row in enumerate(cols)]
    counts[0] += 1
    for k, (x, y), g in zip(ids, selected, cols):
        delta = norm(x) - dot(x, y)
        w = norm(x)/abs(x[k]) - 1
        assert 2*y[k]**2 > dot(y, y) and norm(g) - 1 <= w < 1
        assert (1+w)**2 <= (1+delta)**2 * (1+w*w)
        if 2*delta > excess:
            assert norm(g)**2 * dot(x, x) <= norm(x)**2 * dot(g, g)
            counts[1] += 1
            counts[2] += any(x[i] for i in ids if k != i)


def matrix(parts, extra, t, r, counts):
    # Six left axes. Apply identical mixing to both images, plus private
    # right rotations into a redundant column and between active columns.
    base = [[Q(0)] * 6 for _ in parts]
    for j, pair in enumerate(parts):
        base[j][2*j:2*j+2] = pair
    if extra:
        base.append([Q(int(i == 4)) for i in range(6)])
    for i, j, z in [(0, 2, t), (1, 4, -t), (0, 5, t/2)]:
        c, s = turn(z)
        for v in base:
            v[i], v[j] = c*v[i] - s*v[j], s*v[i] + c*v[j]
    scales = [Q(1)]*len(parts) + [Q(3, 2)]*extra
    m = [[a*z for z in v] for a, v in zip(scales, base)]
    for cols in (m, base):
        cols.append([Q(0)] * 6)
        for i, j, z in [(0, -1, r), (1, -2, r/2), (0, 1, -r)]:
            if i == j % len(cols):
                continue
            c, s = turn(z)
            cols[i], cols[j] = ([c*x-s*y for x, y in zip(cols[i], cols[j])],
                                [s*x+c*y for x, y in zip(cols[i], cols[j])])
    e = sum(map(norm, m)) - sum(scales)
    assert e == sum(norm(x)-dot(x, y) for x, y in zip(m, base))
    pivots(m, base, len(scales), e, counts)
    return e


def compare(a, b, plane):
    # Sign of a-f(p-I(b)) by isolating the one radical, no angle inversion.
    c, s = plane
    assert 0 <= b <= c+s-1
    x = 1+a - s*(1+b)
    w = x*x - c*c*(2-(1+b)**2)
    return -1 if x < 0 else (w > 0) - (w < 0)


def budgets():
    zero, q, p, x, y = map(turn, [Q(0), Q(1, 11), Q(1, 3), Q(1, 12), Q(1, 22)])
    fp, fq = norm(p)-1, norm(q)-1
    rows = [0]*6
    counts = [0]*3
    angles = product([zero, x, difference(p, x), p], [zero, y, q])
    for (a, b), extra, flipped, t in product(angles, [0, 1], [0, 1],
                                            map(Q, [0, "1/6000", "-1/900", "1/200", "-1/36"])):
        left = [difference(p, a), difference(q, b)]
        right = [(s, c) if flipped == i else (c, -s) for i, (c, s) in enumerate((a, b))]
        e = matrix(left, extra, t, -t, counts)
        h = matrix(right, 1-extra, t, t/2, counts)
        if h <= fq:
            check = compare(e-fp, h, q)
            rows[0] += 1
        elif h < fp:
            check = max(compare(e, h-fq, p), compare(e-fq, h, p))
            rows[1] += 1
            rows[2] += e < fp
            rows[5] += e < fp and t != 0
        elif h <= fp+fq:
            check = compare(e, h-fp, q)
            rows[3] += 1
        else:
            check = (e > 0) - (e < 0)
            rows[4] += 1
        assert check >= 0
        if t == 0 and (a in (zero, p) or (a, b) in ((x, q), (difference(p, x), zero))):
            assert check == 0
    print("budgets: low", rows[0], "middle", rows[1], "high", rows[3], "above", rows[4])
    print("both below f(p) in middle", rows[2], "of which mixed", rows[5])
    print("pivots: eligible", counts[0], "dominant", counts[1], "with off-diagonal", counts[2])


def clips():
    # Angles are integer multiples of 2 atan(1/40). All clips need only
    # be tested at integer thresholds, where both sides are piecewise linear.
    dirs = [(Q(1), Q(0))]
    for _ in range(14):
        dirs.append(difference(dirs[-1], turn(Q(-1, 40))))
    assert all(0 <= s <= c for c, s in dirs)

    def profile(v):
        return tuple(sum(min(k, z) for z in v) for k in range(1, 15))

    costs = [norm(u)-1 for u in dirs]
    pool = [(v, profile(v), sum(costs[k] for k in v))
            for v in combinations_with_replacement(range(15), 4)]
    cases = tight = 0
    for target in [(4,), (4, 4), (4, 8, 13), (4, 4, 9, 12)]:
        floor = sum(costs[k] for k in target) - costs[4]
        for v, h, budget in pool:
            if budget > costs[4]:
                continue
            assert sum(v) <= 4
            need = [a-b for a, b in zip(profile(target), h)]
            best = min(e for _, g, e in pool if all(x >= y for x, y in zip(g, need)))
            low = compare(best-floor, budget, dirs[4])
            high = compare(budget, best-floor, dirs[4])
            assert low == high >= 0
            if v[-2] == 0:
                assert low == 0
            cases += 1
            tight += low == 0
    print("clips: candidates per side", len(pool), "outer comparisons", cases, "tight", tight)


def shortening():
    # Spherical angular distance from the dot product and residual length.
    def f(z):
        return cos(z) + sin(z) - 1

    checked = failures = 0
    for n, i, psi in product(range(1, 120), range(1, 13), [0, pi/8]):
        theta = n*pi/480
        c, s = cos(theta), sin(theta)
        lim = (min(2*f(theta/2), sqrt(2)-1)-f(theta))/s
        omega = asin(lim*(2+lim))/2 * i/13
        a, b = s*cos(omega), s*sin(omega)
        cost = c + a + b*(cos(psi)+sin(psi)) - 1
        if cost >= min(2*f(theta/2), sqrt(2)-1):
            continue
        g, z = c-s, omega*s
        alpha, eta = theta-z*g, z*hypot(1, g)
        distance = atan2(hypot(a*cos(alpha)-c*sin(alpha), b), c*cos(alpha)+a*sin(alpha))
        assert g*g >= omega*(1+omega/3) and 0 <= eta <= alpha <= theta
        assert distance <= eta + 2e-13 and f(alpha)+f(eta) <= cost + 2e-13
        # Divide the naive excess by b and rationalize 1-sqrt(1-b^2).
        gap = f(atan2(a, c))*b/(1+sqrt(1-b*b)) - f(psi)
        assert abs(b*gap - (f(atan2(a, c)) + f(asin(b)) - cost)) <= 2e-13
        assert (gap > 0) == (psi == 0)
        failures += gap > 0
        checked += 1
    assert failures > 0
    print("vectors: shortened", checked, "naive projection too costly", failures)


if __name__ == "__main__":
    overlap()
    budgets()
    clips()
    shortening()
