"""Independent checks of nuclear-axes.md. Python 3.11, standard library."""
from fractions import Fraction as F
from itertools import product
from math import acos, atan2, cos, hypot, pi, sin, sqrt, tan
from random import Random


def transpose(a):
    return [list(row) for row in zip(*a)]


def mul(a, b):
    return [[sum(x*y for x, y in zip(row, col, strict=True))
             for col in transpose(b)] for row in a]


def eye(m, n=None, rank=None):
    n = n if n is not None else m
    rank = rank if rank is not None else min(m, n)
    return [[F(i == j and i < rank) for j in range(n)] for i in range(m)]


def rotate(a, i, j, t):
    c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    a[i], a[j] = ([c*x-s*y for x, y in zip(a[i], a[j])],
                  [s*x+c*y for x, y in zip(a[i], a[j])])


def hull(points):
    def cross(p, q, z):
        return (q[0]-p[0])*(z[1]-p[1]) - (q[1]-p[1])*(z[0]-p[0])

    def lower(s):
        out = []
        for p in s:
            while len(out) >= 2 and cross(out[-2], out[-1], p) <= 0:
                out.pop()
            out.append(p)
        return out[:-1]

    s = sorted(set(points))
    poly = lower(s) + lower(reversed(s))
    assert len(poly) >= 3
    return lambda v: all(cross(a, b, v) >= 0 for a, b in zip(poly, poly[1:]+poly[:1]))


def choose_axis(frame):
    # Fold the top two heavy arcs into the two quarter-turn sectors.
    heavy = sorted([(x*x+y*y, x, y) for x, y in frame if x*x+y*y > F(1, 2)],
                   reverse=True)
    if not heavy:
        return F(1), F(0)
    if heavy[0][0] == 1:
        return heavy[0][1:]
    intervals = []
    for i, (length2, x, y) in enumerate(heavy[:2]):
        theta = atan2(y, x) - i*pi/2
        if i:
            theta += round((center-theta)/pi)*pi
        else:
            center = theta
        width = pi/4 - acos(1/sqrt(2*length2))
        intervals.append((theta-width, theta+width))
    lo = max(a for a, b in intervals)
    hi = min(b for a, b in intervals)
    assert lo <= hi+1e-13
    t = F(tan((lo+hi)/4)).limit_denominator(10**8)
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def check_planes():
    # Verify containment Q^T [-1,1]^2 in J^T [-1,1]^m by rational hulls.
    rng = Random(28191)
    frames = [
        [[F(i, 3), F(j, 3)] for i, j in [(-1, 2), (2, -1), (2, 2)]],
        [[F(i, 2), F(j, 2)] for i, j in product((-1, 1), repeat=2)],
        [[F(1), F(0)]] + [[F(0), F(1, 2)]]*4,
    ]
    for m in range(2, 8):
        for _ in range(12):
            frame = eye(m, 2)
            for i in range(1, m):
                rotate(frame, i-1, i, F(rng.choice([1, 2]), 3))
            for _ in range(m):
                i, j = rng.sample(range(m), 2)
                rotate(frame, i, j, F(rng.randrange(-3, 4), 5))
            frames.append(frame)
    counts = [0]*4
    failed_id = 0
    for frame in frames:
        assert mul(transpose(frame), frame) == eye(2)
        counts[sum(x*x+y*y > F(1, 2) for x, y in frame)] += 1
        inside = hull([tuple(sum(k*x for k, x in zip(sign, col)) for col in transpose(frame))
                       for sign in product((-1, 1), repeat=len(frame))])
        failed_id += not all(inside(v) for v in product((-1, 1), repeat=2))
        c, s = choose_axis(frame)
        assert c*c+s*s == 1
        assert all(inside((i*c-j*s, i*s+j*c)) for i, j in product((-1, 1), repeat=2))
    assert all(counts) and failed_id
    print(f"Rational square-in-zonotope tests: {len(frames)}, counts by 0–3 heavy rows {counts}, "
          f"{failed_id} fail the identity orientation")


def inverse(a):
    n = len(a)
    w = [u+v for u, v in zip(a, eye(n))]
    for i in range(n):
        w[i] = [x/w[i][i] for x in w[i]]
        for j in range(n):
            if i != j:
                w[j] = [x-w[j][i]*y for x, y in zip(w[j], w[i])]
    result = [row[n:] for row in w]
    assert mul(a, result) == eye(n)
    return result


def ortho(n):
    w = eye(n)
    for i in range(1, n):
        rotate(w, i-1, i, F(1, i+2))
    assert mul(w, transpose(w)) == eye(n)
    return w


def rounded_risk(x, y, target):
    # One shared uniform random number for all adjacent rounding.
    cuts = sorted({F(0), F(1)} | {abs(t) for row in y for t in row})
    assert cuts[-1] == 1
    mean = eye(len(target), len(target[0]), 0)
    risk = F(0)
    for a, b in zip(cuts, cuts[1:]):
        v = [[F((t > a) - (t < -a)) for t in row] for row in y]
        z = mul(x, v)
        for i, row in enumerate(z):
            for j, value in enumerate(row):
                mean[i][j] += (b-a)*value
                risk += (b-a)*(value-target[i][j])**2
    assert mean == target
    return risk


def check_lift(m, k, rank, rows, expected):
    left, base = ortho(m), eye(k)
    for i in range(k-1):
        base[i][i+1] = F(i+2)
    partial = eye(m, k, rank)
    A = mul(mul(transpose(left), partial), base)
    scale = F(10**6) if rank < k else F(1)
    diag = eye(k)
    for i in range(rank, k):
        diag[i][i] = scale
    gauge = mul(inverse(base), diag)
    x = mul(mul(left, A), gauge)
    assert x == partial
    for block, loss in zip(rows, expected, strict=True):
        n = len(block[0])
        right = ortho(n)
        raw = block[:rank] + [[F(0)]*n for _ in range(rank-len(block))]
        raw += [[scale-j-2*i for j in range(n)] for i in range(k-rank)]
        B = mul(mul(inverse(base), raw), right)
        y = mul(mul(inverse(gauge), B), transpose(right))
        target = mul(mul(mul(left, A), B), transpose(right))
        assert mul(x, y) == target
        assert rounded_risk(x, y, target) == loss
        assert sum(abs(t)-t*t for row in target for t in row) == loss


def check_constructions():
    mixed = [[[F(112, 113)], [F(-15, 113)]],
             [[F(5, 6), F(0)], [F(22, 45), F(7, 15)]]]
    diag = [[[F(1), F(0), F(0)], [F(0), F(2, 3), F(0)], [F(0), F(0), F(1, 4)]],
            [[F(0), F(1, 3)], [F(0), F(0)], [F(1, 2), F(0)]]]
    # Exact spectral data and folded angle for the interior budget.
    grams = [mul(t, transpose(t)) for t in mixed]
    pair = [[F(4, 5), F(-3, 5)], [F(3, 5), F(4, 5)]]
    assert mul(mul(transpose(pair), grams[1]), pair) == [[1, 0], [0, F(7, 18)**2]]
    assert mul(transpose(pair), mixed[0]) == [[F(403, 565)], [F(-396, 565)]]
    assert mul(grams[0], grams[1]) != mul(grams[1], grams[0])
    for dims in [(2, 2, 2), (5, 2, 2), (3, 5, 2), (4, 5, 3)]:
        check_lift(*dims, mixed, [F(14, 113), F(1033, 1620)])
    check_lift(6, 5, 4, diag, [F(59, 144), F(17, 36)])
    check_lift(2, 5, 0, diag, [0, 0])
    check_lift(3, 4, 1, [[[F(-3, 7)]], [[F(0), F(0)]]], [F(12, 49), 0])
    print("Exact transformed product means and losses: 7 shared instances, 14 tasks")
    print("Mixed rank 1/2 interior point (D1,D2) = (14/113,1033/1620)")


def error(a, b, x):
    c = hypot(a*cos(x), b*sin(x))
    return c+(a*b+(a*a-b*b)*cos(x)*sin(x))/c-a*a-b*b


def direct(a, b, x):
    # Two-column case. Independently evaluate every right-axis breakpoint.
    u, v = (a*cos(x), -b*sin(x)), (a*sin(x), b*cos(x))
    def at(row):
        p, q = row
        return sum(abs(p*r+q*s)+abs(q*r-p*s) for r, s in (u, v))/hypot(p, q)
    return min(at(w) for w in (u, v) if hypot(*w) > 0)-a*a-b*b


def check_budgets():
    cases = [((1, 0), (1, 0), pi/4), ((1, .5), (1, .5), -pi/4),
             ((.8, .3), (.99, 0), 1.2), ((.4, 0), (1, .999), -.08),
             ((.9, .89), (.8, .79), -1.45), ((1, 0), (1, 7/18), acos(403/565))]
    count = 0
    for a, b, delta in cases:
        phi = min(abs(delta), pi/2-abs(delta))
        p, q = (error(*a, 0), error(*a, phi)), (error(*b, 0), error(*b, phi))
        sign = 1 if (0 < delta <= pi/4 or delta < -pi/4) else -1
        for i in range(21):
            f = i/20
            budget = q[0] + f*(q[1]-q[0])
            lo, hi = 0, phi
            for _ in range(55):
                x = (lo+hi)/2
                if error(*b, x) < budget:
                    lo = x
                else:
                    hi = x
            x = phi if i == 20 else (0 if not i else (lo+hi)/2)
            opt = error(*a, phi-x)
            theta = sign*(phi-x)
            assert abs(direct(*a, theta)-opt) < 1e-11
            assert abs(direct(*b, theta-delta)-budget) < 1e-11
            if 0 < i < 20:
                assert opt > (1-f)*p[1]+f*p[0]
            for j in range(257):
                theta = j*pi/512
                if direct(*b, theta-delta) <= budget:
                    assert direct(*a, theta) >= opt-1e-10
                count += 1
    print(f"Floating checks: {len(cases)*21} budget optima, {count} competing rotations")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("The checks require Python assertions")
    check_planes()
    check_constructions()
    check_budgets()
