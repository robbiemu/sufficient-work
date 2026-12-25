#!/usr/bin/env python3
"""Independent small checks of the two shared-vector notes. Standard library only."""

import json
import math
import random
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product

PI = math.pi
HALF = PI/2
SQRT = math.sqrt
rng = random.Random(890732)
counts = {}


def close(x, y, tol=2e-7):
    assert abs(x-y) < tol, (x, y)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def trans(a):
    return list(zip(*a, strict=True))


def mul(a, b):
    bt = trans(b)
    return [[dot(r, c) for c in bt] for r in a]


def eye(k):
    return [[int(i == j) for j in range(k)] for i in range(k)]


def norm2(a):
    return sum(dot(r, r) for r in a)


def diff2(a, b):
    return sum((x-y)**2 for u, v in zip(a, b, strict=True)
               for x, y in zip(u, v, strict=True))


def eig(a):
    # Symmetric Jacobi sweeps. Check the trace and squared norm as well.
    d = [list(r) for r in a]
    pairs = list(combinations(range(len(a)), 2))
    for _ in range(40):
        for i, j in pairs:
            aij = d[i][j]
            if abs(aij) < 1e-14:
                continue
            t = 2*aij/(abs(d[j][j]-d[i][i])+math.hypot(d[j][j]-d[i][i], 2*aij))
            if d[j][j] < d[i][i]:
                t = -t
            c = 1/math.hypot(1, t)
            s = t*c
            for z in range(len(d)):
                if z not in (i, j):
                    u, v = d[i][z], d[j][z]
                    d[z][i] = d[i][z] = c*u-s*v
                    d[z][j] = d[j][z] = s*u+c*v
            d[i][i] -= t*aij
            d[j][j] += t*aij
            d[i][j] = d[j][i] = 0
        if all(abs(d[i][j]) < 1e-13 for i, j in pairs):
            break
    else:
        raise AssertionError("did not converge")
    values = sorted([row[i] for i, row in enumerate(d)], reverse=True)
    close(sum(values), sum(row[i] for i, row in enumerate(a)))
    close(dot(values, values), norm2(a))
    return values


def singular(a):
    # Clip negative roundoff at zero. These checks are numerical.
    if len(a) > len(a[0]):
        a = trans(a)
    return [SQRT(max(0., x)) for x in eig(mul(a, trans(a)))]


def loss(c, z):
    # Compute directly in column coordinates, without taking row-Gram roots.
    return norm2(c) + norm2(z) - 2*sum(singular(mul(trans(c), z)))


def orth(k):
    a = eye(k)
    for i in range(k):
        for j in range(i+1, k):
            t = rng.random()*2*PI
            c, s = math.cos(t), math.sin(t)
            p, q = a[i], a[j]
            a[i] = [c*x-s*y for x, y in zip(p, q)]
            a[j] = [s*x+c*y for x, y in zip(p, q)]
    if rng.randrange(2):
        a[-1] = [-x for x in a[-1]]
    return a


def gram_checks():
    # A square witness gives a bound, not necessarily the same rectangular loss.
    x, y = [[1, 0], [0, 0]], [[0, 1], [0, 0]]
    assert mul(x, trans(x)) == mul(y, trans(y))
    assert diff2(x, y) == 2
    assert [diff2([[1], [0]], [[s], [0]]) for s in (1, -1)] == [0, 4]
    vectors = [(0, 0), (1, 2), (-1, -2), (1, -1)]
    steps = [(x*x, x*y, y*y) for x, y in vectors]
    states = {(0, 0, 0)}
    for n in range(1, 6):
        states = {tuple(a+b for a, b in zip(x, y)) for x in states for y in steps}
        direct = {tuple(map(sum, zip(*cols))) for cols in product(steps, repeat=n)}
        assert states == direct
        assert len(states) <= math.comb(n+len(steps)-1, n) <= (2*n*4+1)**3
    counts["integer_gram_layers"] = n

    # Work in Helmert coordinates on the zero-sum hyperplane. Use every
    # missing-edge position and the direct spectrum of the resulting Gram.
    tries = 0
    for k in range(2, 8):
        h = [[x/SQRT(i*(i+1)) for x in [1]*i+[-i]+[0]*(k-i)]
             for i in range(1, k+1)]
        close(diff2(mul(h, trans(h)), eye(k)), 0)
        edges = list(combinations(range(k+1), 2))
        a = ((SQRT(k-1) + SQRT(k+1))/(2*k))**2
        optimum = 1-SQRT(1-1/(k*k))
        for missing in [None]+edges:
            for varied in (False, True):
                cols = []
                for i, j in edges:
                    if (i, j) == missing:
                        continue
                    w = 1/(k+1)
                    if missing:
                        w = a if i in missing or j in missing else (1-2*a)/(k-1)
                    if varied:
                        w *= rng.random()*2
                    cols.append([(r[i]-r[j])*SQRT(w) for r in h])
                d = sum((1-t)**2 for t in singular(cols))
                lower = optimum if missing else 0
                assert d >= lower-1e-10
                if not varied:
                    close(d, lower)
                tries += 1
    counts["simplex_gram_checks"] = tries


def horiz(v):
    x, y = v
    s = dot(v, v)
    return ((x*x-y*y)/s, 2*x*y/s)


def chord_cost(c, u, v):
    # Formula under review, with c stored by rows and u,v physical rays.
    a, b = c
    trace = norm2(c)
    h = ((dot(a, a)-dot(b, b))/trace, 2*dot(a, b)/trace)
    p, q = horiz(u), horiz(v)
    m = [(x+y)/2 for x, y in zip(p, q)]
    r = math.hypot(*m)
    beta = [x/r for x in m] if r > 1e-13 else [-p[1], p[0]]
    t = dot(h, beta)
    return trace*(1-dot(h, m)-SQRT(max(0, (1-r*r)*(1-t*t))))/2


def ray_cost(c, u, v):
    # Both column signs are free in O(2). Maximize projected column
    # energy over the first right column by a 2-by-2 Rayleigh quotient.
    def coeff(w):
        return [dot(x, w)/math.hypot(*w) for x in trans(c)]
    a, b = coeff(u)
    p, q = coeff(v)
    j, l, m = a*a+q*q, b*b+p*p, a*b-p*q
    return norm2(c) - (j+l+math.hypot(j-l, 2*m))/2


def planar():
    rays = [(1, 0), (0, 2), (-1, 0), (3, 4), (4, -3), (1, -2)]
    targets = [eye(2), [[0, 1], [0, 0]], [[1, 1], [-2, -2]]]
    targets += [[[rng.uniform(-1, 1) for _ in range(2)] for _ in range(2)]
                for _ in range(12)]
    tries = 0
    for c, u, v in product(targets, rays, rays):
        close(ray_cost(c, u, v), chord_cost(c, u, v))
        tries += 1
    counts["direct_chord_tests"] = tries

    # The equilateral example reduces to |theta|<=asin(sqrt(b)) by
    # sign and triangle symmetry. Test the predicted endpoint against
    # direct right-coordinate eigenvalues on the whole admissible sector.
    tri = [(1, 0), (1, SQRT(3)), (1, -SQRT(3))]
    def trial(theta):
        c, s = math.cos(theta), math.sin(theta)
        mat = [[c*SQRT(3)/2, -s/2], [s*SQRT(3)/2, c/2]]
        return min(ray_cost(mat, u, v) for u, v in product(tri, repeat=2))
    for b in [0, 1/13]+[i/100 for i in range(1, 26)]:
        z = math.asin(SQRT(b))
        x = math.cos(PI/3-2*z)/2
        expected = (1-x/2-SQRT(3*(1-x*x))/2)/2
        close(trial(z), expected)
        close(min(trial(z*i/50) for i in range(-50, 51)), expected)
    counts["triangle_budgets"] = 27

    # For the nonisometric exact-U gauge, compare the candidate projection
    # to a direct orthogonal-column optimum and the ordinary factor metric.
    close(ray_cost(eye(2), (1, 0), (3, 4)), 1/5)
    z = [Fraction(3, 10), Fraction(4, 5)]
    factor = dot([Fraction(1, 2), 3], z)/dot(z, z)
    assert factor == Fraction(255, 73) != 3

    # Linked column choices violate the common independent dictionary
    # hypothesis. Their best loss is 1 instead of 0 for the full chord.
    e, f = (1, 0), (0, 1)
    assert min(ray_cost(eye(2), u, u) for u in (e, f)) == 1
    assert ray_cost(eye(2), e, f) == 0

    # This three-ray polygon lies strictly to one side of the origin.
    # An interior target needs three columns. The isotropic target is
    # outside, and its nearest boundary is on the side facing the origin.
    off = [(1, 0), (4, 3), (4, -3)]
    c = [[SQRT(7/8), 0, 0], [0, SQRT(1/8), 0]]
    z = [[SQRT(w)*t/math.hypot(*p) for t in p]
         for w, p in zip([47/72, 25/144, 25/144], off)]
    close(loss(c, trans(z)), 0.)
    assert min(chord_cost(c, u, v) for u, v in combinations(off, 2)) > 0.001
    close(min(chord_cost(eye(2), u, v) for u, v in combinations(off, 2)), 1/25)
    counts["linked_and_polygon_cases"] = True


def arc_checks():
    # Compare the sorted feasible-union query with an exhaustive scan of
    # all critical points, including isolated tangencies and the circle cut.
    from bisect import bisect_left, bisect_right
    turn = 2*PI
    def clipped(t):
        return min(1., max(-1., t))
    def value(candidate, theta):
        kind, r, phase, c = candidate
        x = r*math.cos(theta-phase)
        if kind == "ray":
            return (1-c*x-SQRT((1-c*c)*max(0, 1-x*x)))/2
        return 2-SQRT(max(0, 2*(1+c*x+SQRT((1-r*r)*(1-c*c)))))

    def cuts(candidate):
        kind, r, phase, c = candidate
        edges = [0., turn, phase, (phase+PI) % turn]
        if kind == "ray" and r and c <= r:
            edges += [(phase+s*math.acos(c/r)) % turn for s in (-1, 1)]
        return sorted(set(edges))

    def arcs(candidate, b):
        kind, r, phase, c = candidate
        if not r or (kind == "fixed" and not c):
            return [(0., turn)] if value(candidate, 0.) <= b else []
        if b < 0:
            return []
        if kind == "ray":
            w, z = math.acos(c), math.acos(clipped(1-2*b))
            lo = math.cos(min(PI, w+z))
            hi = math.cos(max(0., w-z))
        else:
            lo = (max(2-b, 0.)**2/2-1-SQRT((1-r*r)*(1-c*c)))/c
            hi = 1.
        if lo > r+1e-14 or hi < -r-1e-14:
            return []
        p, q = math.acos(clipped(hi/r)), math.acos(clipped(lo/r))
        return [(max(0., a+t), min(turn, d+t)) for a, d in [(p, q), (-q, -p)]
                for t in [phase-turn, phase, phase+turn] if d+t >= 0 and a+t <= turn]

    def query(cands, allowed):
        starts = [x for x, _ in allowed]
        ends = [y for _, y in allowed]
        best = math.inf
        for candidate in cands:
            events = cuts(candidate)
            for x, y in zip(events, events[1:]):
                first, last = bisect_left(ends, x), bisect_right(starts, y)-1
                if first <= last:
                    for t in (max(x, starts[first]), min(y, ends[last])):
                        best = min(best, value(candidate, t))
        return best

    tests = 0
    for r, s in product([0., 0.5, 1.], repeat=2):
        for kind in ("ray", "fixed"):
            ac = [(kind, r, 0., 1.), (kind, r, 1.25, 0.), (kind, r, 4.5, 0.75)]
            for bc in [[("ray", s, 0., 1.)], [("ray", s, 0., 0.5), ("ray", s, 1., 0.)],
                       [("fixed", s, 0.5, 0.), ("fixed", s, 4., s)]]:
                for b in (-0.1, 0., 0.02, 0.25, 0.8, 2., 3.):
                    raw = sorted(z for c in bc for z in arcs(c, b))
                    merged = []
                    for x, y in raw:
                        if merged and x <= merged[-1][1]:
                            merged[-1] = (merged[-1][0], max(y, merged[-1][1]))
                        else:
                            merged.append((x, y))
                    events = [z for c in ac for z in cuts(c)] + [z for pair in raw for z in pair]
                    events += [turn*i/64 for i in range(64)]
                    brute = min((value(c, z) for z in events
                                 if min(value(t, z) for t in bc) <= b+1e-12 for c in ac),
                                default=math.inf)
                    ans = query(ac, merged)
                    assert ans == brute or abs(ans-brute) < 1e-7, (ac, bc, b, brute, ans)
                    tests += 1
    counts["arc_queries"] = tests


# Four ordered angle symbols with cosines squared 1, 3/4, 1/4, 0.
# Repeated symbols exercise the multiplicity cases in hyperplane compression.
@lru_cache(None)
def spectra(k, r, s):
    common = max(0, r+s-k)
    return [(0,)*common+x for x in combinations_with_replacement(
        range(4), min(r, s)-common)]


def window(a, h, b):
    return all(a[i] <= x <= (a[i+h] if i+h < len(a) else 3)
               for i, x in enumerate(b))


@lru_cache(None)
def cofactor(a, b):
    # Use four times the squared cosines. Remove repeated eigenvalues
    # one copy at a time, leaving one coordinate per distinct eigenvalue.
    d = [(4, 3, 1, 0)[x] for x in a]
    f = [(4, 3, 1, 0)[x] for x in b]
    assert len(d) == len(f)+1
    for i in reversed(range(len(f))):
        assert d[i] >= f[i] >= d[i+1]
        if d[i] == d[i+1]:
            d.pop(i)
            f.pop(i)
    def poly(x, roots):
        return math.prod(x-r for r in roots)
    p = [Fraction(poly(x, f), poly(x, [v for v in d if v != x])) for x in d]
    assert sum(p) == 1 and min(p) >= 0
    for x in range(-1, len(d)+1):
        assert poly(x, f) == sum(t*poly(x, [v for v in d if v != y])
                                for t, y in zip(p, d))


@lru_cache(None)
def children(k, a, r, s):
    # Delete one dimension from the first space, independently of
    # which space is larger. Complete the actual compression with zeros.
    ret = []
    for b in spectra(k, r-1, s):
        if window(a, 1, b):
            cofactor(a+(3,)*(r-len(a)), b+(3,)*(r-1-len(b)))
            ret.append(b)
    return ret


def compression():
    # Compare the transitive closure of all one-step deletions to the
    # single window formula for all ranks and sorted lists on this grid.
    cases, nearest = 0, 0
    for k in range(2, 7):
        for r, s in product(range(1, k+1), repeat=2):
            for a in spectra(k, r, s):
                reach = {(r, s): {a}}
                for i, j in product(range(r, 0, -1), range(s, 0, -1)):
                    options = {b for b in spectra(k, i, j) if window(a, r+s-i-j, b)}
                    if i < r:
                        assert options == {z for b in reach[i+1, j]
                                           for z in children(k, b, i+1, j)}
                    if j < s:
                        assert options == {z for b in reach[i, j+1]
                                           for z in children(k, b, j+1, i)}
                    reach[i, j] = options
                    cases += 1
        # Check every nearest-interval pair under actual cross-task ranks.
        for r, s, t, u in product(range(1, k+1), repeat=4):
            i, j = min(r, t), min(s, u)
            h, hp, m = r+s-i-j, t+u-i-j, min(i, j)
            for a, b in product(spectra(k, r, s), spectra(k, t, u)):
                x = a + (3,)*h
                y = b + (3,)*hp
                p = tuple(min(max(x[l], y[l]), x[l+h]) for l in range(m))
                q = tuple(min(max(x[l], y[l]), y[l+hp]) for l in range(m))
                assert p in spectra(k, i, j) and q in spectra(k, i, j)
                assert window(a, h, p) and window(b, hp, q)
                assert all(abs(p[l]-q[l]) == max(0, x[l]-y[l+hp], y[l]-x[l+h])
                           for l in range(m))
                nearest += 1
    counts["interlacing_windows"] = cases
    counts["distinct_cofactor_tests"] = cofactor.cache_info().currsize
    counts["paired_nearest_lists"] = nearest


def angles(x, y):
    def angle(c):
        if c >= 1-1e-13:
            return 0.
        if c <= 1e-8:
            return HALF
        return math.acos(c)
    return [angle(t) for t in singular(mul(x, trans(y)))]


def gaps(x1, x2, y1, y2):
    sizes = list(map(len, (x1, x2, y1, y2)))
    m = min(sizes)
    total = min(sizes[0], sizes[2])+min(sizes[1], sizes[3])
    h, hp = sum(sizes[:2])-total, sum(sizes[2:])-total
    a = angles(x1, x2)+[HALF]*h
    b = angles(y1, y2)+[HALF]*hp
    return [max(0., a[i]-b[i+hp], b[i]-a[i+h]) for i in range(m)]


def pair_cost(x, y, levels):
    a, b, c, d = levels
    k = len(x[0])
    n = max(len(x), len(y))
    def matrix(frame, hi, lo):
        if b == d == 0:  # rectangular factors when possible
            return trans([[hi*v for v in row] for row in frame]+[[0]*k]*(n-len(frame)))
        p = mul(trans(frame), frame)
        return [[(hi-lo)*u + lo*v for u, v in zip(r, s)] for r, s in zip(p, eye(k))]
    direct = loss(matrix(x, a, b), matrix(y, c, d))
    floor = sum(((a if i < len(x) else b)-(c if i < len(y) else d))**2
                for i in range(k))
    excess = direct-floor
    close(excess, sum(g(t, levels) for t in angles(x, y)), 1e-6)
    return excess


def g(t, levels):
    a, b, c, d = levels
    m, n = a*c+b*d, a*d+b*c
    return 2*(m-math.hypot(m*math.cos(t), n*math.sin(t)))


def split(delta, left, right, lam):
    # Independently minimize on the covered strictly convex intervals.
    lo, hi = 0., delta
    def value(u):
        return g(u, left)+lam*g(delta-u, right)
    for _ in range(70):
        u, v = (2*lo+hi)/3, (lo+2*hi)/3
        if value(u) <= value(v):
            hi = v
        else:
            lo = u
    return (lo+hi)/2


partial = ((2, 0, 1, 0), (1, 0, 1.5, 0))
positive = ((2, 1, 1.5, 0.5), (1.5, 1, 2, 1))
mixed = ((2, 0, 1.5, 0.5), (1.5, 1, 2, 0))


def principal():
    prefix, weighted, single = 0, 0, 0
    for k in range(2, 8):
        for trial in range(24):
            r, s, t, u = [rng.randrange(1, k) for _ in range(4)]
            p, q = orth(k), orth(k)
            x1, x2 = p[:r], q[:s]
            y1 = (p if trial % 4 == 0 else orth(k))[:t]
            y2 = (q if trial % 4 == 1 else orth(k))[:u]
            d = gaps(x1, x2, y1, y2)
            x = sorted(angles(x1, y1), reverse=True)
            y = sorted(angles(x2, y2), reverse=True)
            for j in range(1, len(d)+1):
                assert sum(sorted(d, reverse=True)[:j]) <= sum(x[:j])+sum(y[:j])+1e-6
                prefix += 1
            for left, right in (partial, positive, mixed):
                a = pair_cost(x1, y1, left)
                b = pair_cost(x2, y2, right)
                if (left, right) == partial:
                    for lam in (0.2, 1, 5):
                        w, v = 2*left[0]*left[2], 2*lam*right[0]*right[2]
                        lower = sum(w+v-SQRT(w*w+v*v+2*w*v*math.cos(t)) for t in d)
                        assert a+lam*b >= lower-2e-6
                        weighted += 1
                elif max(d) <= PI/8:
                    for lam in (0.2, 1, 5):
                        us = [split(t, left, right, lam) for t in d]
                        lower = sum(g(v, left)+lam*g(t-v, right) for t, v in zip(d, us))
                        assert a+lam*b >= lower-2e-6
                        weighted += 1
                elif sum(t > 1e-7 for t in d) == 1:
                    v = min(max(d), max(y))
                    assert a >= g(max(d)-v, left)-2e-6 and b >= g(v, right)-2e-6
                    single += 1
    # Scalar roots, including zero, make the mismatch contribution vanish.
    for levels in [(0, 0, 2, 1), (1, 1, 2, 1), (2, 0, 3, 3)]:
        close(pair_cost(x1, y1, levels), 0., 1e-6)
    counts["angular_prefix_tests"] = prefix
    counts["weighted_inequalities"] = weighted
    counts["large_single_gap_tests"] = single


def planes(ts, common=0):
    frame = eye(2*len(ts)+common)
    result = frame[:common]
    for i, t in enumerate(ts):
        j = common+i
        result.append([math.cos(t)*x+math.sin(t)*y
                       for x, y in zip(frame[j], frame[j+len(ts)])])
    return result


def witnesses():
    tests = 0
    for levels, alpha, beta in [
        (partial, [0, 0], [2*math.atan2(9, 40), 2*math.atan2(5, 12)]),
        (partial, [0, 0], [HALF, HALF]),
        (positive, [0, HALF], [PI/8, HALF-PI/9]),
        (positive, [PI/8, PI/8], [0, PI/4]),
        (mixed, [PI/8, PI/8], [0, PI/4]),
    ]:
        left, right = levels
        for common, lam in product((0, 1), (0.25, 1, 4)):
            ds = [abs(t-u) for t, u in zip(alpha, beta)]
            us = [split(t, left, right, lam) for t in ds]
            shifts = [math.copysign(w, y-x) for x, y, w in zip(alpha, beta, us)]
            x1 = planes(shifts, common)
            x2 = planes([v+w for v, w in zip(alpha, shifts)], common)
            y1, y2 = planes([0, 0], common), planes(beta, common)
            a = pair_cost(x1, y1, left)
            b = pair_cost(x2, y2, right)
            close(a, sum(g(t, left) for t in us))
            close(b, sum(g(t-v, right) for t, v in zip(ds, us)))
            if levels == partial:
                w, v = 2*left[0]*left[2], 2*lam*right[0]*right[2]
                close(a+lam*b, sum(w+v-SQRT(w*w+v*v+2*w*v*math.cos(t)) for t in ds))
            tests += 1
    counts["budget_witnesses"] = tests

    # Both lists need a deletion. Each task has a different larger side.
    e = eye(6)
    def tilt(t):
        return [math.cos(t), 0, 0, math.sin(t), 0, 0]
    a, b, u = PI/6, PI/3, PI/15
    x1, x2 = [e[4], tilt(u), e[1]], [e[4], tilt(a+u)]
    y1, y2 = [e[0], e[1]], [tilt(b), e[4], e[5]]
    d = gaps(x1, x2, y1, y2)
    close(d[0], b-a)
    close(d[1], 0.)
    close(pair_cost(x1, y1, positive[0]), g(u, positive[0]))
    close(pair_cost(x2, y2, positive[1]), g(b-a-u, positive[1]))
    counts["opposite_rank_excesses"] = True

    # Test the large-gap failure on actual four-dimensional square roots.
    level = (2, 1, 2, 1)
    y1, y2 = planes([0, 0]), planes([PI/3, HALF])
    for u, expected in [([PI/3, PI/3], 20-2*SQRT(73)),
                        ([PI/6, HALF], 12-SQRT(91))]:
        x1, x2 = planes(u), y2
        close(angles(x1, x2)[1], PI/6)
        close(pair_cost(x2, y2, level), 0)
        close(pair_cost(x1, y1, level), expected)
    assert 12-SQRT(91) < 20-2*SQRT(73)
    counts["sorted_failure_checked"] = True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    gram_checks()
    planar()
    arc_checks()
    compression()
    principal()
    witnesses()
    print(json.dumps(counts, indent=2, sort_keys=True))
