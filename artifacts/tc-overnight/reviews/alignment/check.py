"""Independent finite checks for weighted-equality.md and same-order.md."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import acos, asin, atan2, cos, hypot, lcm, pi, sin, sqrt


# Rational rotations through p, x and p-x. Their costs in units 1/65 are 26,20,14.
P, X, Y = (F(4, 5), F(3, 5)), (F(12, 13), F(5, 13)), (F(63, 65), F(16, 65))
ZERO = F(1), F(0)
HALF = F(1, 2)


def dot(u, v):
    return sum(x * y for x, y in zip(u, v, strict=True))


def rotate(pair, vector):
    c, s = pair
    t, r = vector
    return c*t - s*r, s*t + c*r


def exact_prices():
    assert rotate(X, Y) == P
    assert [65 * (sum(pair) - 1) for pair in (P, X, Y)] == [26, 20, 14]
    scales = (1, HALF)
    assert sum(s - s*s for s in scales) == F(1, 4)
    # A = I. L rotates each plane by minus the angle paid by task 1.
    # G = L^T. Hence U = I and the input matrices below are the products.
    def policy(one, two, opposite=False):
        targets = [[], []]
        for i, (c, s) in enumerate((one, two)):
            assert rotate((c, s), (c, -s)) == ZERO
            for task, original in enumerate((ZERO, P)):
                scale = scales[1-i if task and opposite else i]
                block = rotate((c, -s), original)
                assert rotate((c, s), block) == original
                targets[task].extend(scale*t for t in block)
        # Omitted entries are exactly zero. Use one uniform draw on a common grid.
        n = lcm(*(x.denominator for row in targets for x in row))
        loss = []
        for row in targets:
            total = 0
            for x in row:
                assert -1 <= x <= 1
                draws = [(1 if x >= 0 else -1) * (k < abs(x)*n) for k in range(n)]
                assert sum(draws) == n*x
                total += sum((z-x)**2 for z in draws)
            loss.append(total / n)
        return tuple(loss)

    left, right = policy(P, P), policy(ZERO, ZERO)
    assert left == right[::-1] == (F(17, 20), F(1, 4))
    same, opposite = policy(P, ZERO), policy(ZERO, P, True)
    assert same == (F(13, 20), F(9, 20)) and opposite == (F(9, 20),)*2
    assert same == tuple((2*x+y)/3 for x, y in zip(left, right, strict=True))
    outer = policy(P, Y), policy(ZERO, Y)
    assert outer == ((F(197, 260), F(21, 52)), (F(93, 260), F(209, 260)))
    assert all(sum(pair) - sum(left) == F(4, 65) for pair in outer)
    print("D2=9/20, D1 same=13/20, opposite=9/20, endpoint mixture=13/20")
    print("Outer split losses (197/260,21/52) and (93/260,209/260), chord gap 4/65")


def order_tests():
    # Levels 1,2,3 in units 1/3. Each task has one extra commuting direction.
    levels = (1, 2, 3)
    tested = sharp = splits = 0
    for h in range(1, 5):
        masks = list(product((0, 1), repeat=h))
        for a, b in product(product(levels, repeat=h), combinations_with_replacement(levels, h)):
            for r, s in product((1, 3), repeat=2):
                ua, ub = sorted((*a, r)), sorted((*b, s))
                pa = [sum(ua[:j]) for j in range(h+1)]
                pb = [sum(ub[:j]) for j in range(h+1)]
                whole, split = set(), set()
                for mask in masks:
                    j = sum(mask)
                    # Ones allocate full shares to task 2. Select a zero for a split.
                    ca, cb = sum(a) - dot(a, mask), dot(b, mask)
                    assert ca >= pa[h-j] and cb >= pb[j]
                    if (ca, cb) == (pa[h-j], pb[j]):
                        whole.add(j)
                    for i in range(h):
                        if mask[i]:
                            continue
                        cost = (26*ca-12*a[i], 26*cb+20*b[i])
                        bound = (26*pa[h-j-1]+14*ua[h-j-1], 26*pb[j]+20*ub[j])
                        assert cost[0] >= bound[0] and cost[1] >= bound[1]
                        a_order = sorted(a[k] for k in range(h) if not mask[k] and k != i) + [a[i]]
                        b_order = sorted(b[k] for k in range(h) if mask[k]) + [b[i]]
                        matches = a_order == ua[:h-j] and b_order == ub[:j+1]
                        assert (cost == bound) == matches
                        if cost == bound:
                            split.add(j)
                        splits += 1
                corners = {0, h} | {j for j in range(1, h)
                                    if ua[h-j]*ub[j] > ua[h-j-1]*ub[j-1]}
                anti = all((a[i]-a[k])*(b[i]-b[k]) <= 0 for i in range(h) for k in range(i))
                eligible = r >= max(a) and s >= max(b) and anti
                assert eligible == (len(whole) == h+1) == (corners <= whole)
                if eligible:
                    assert len(split) == h
                tested += 1
                sharp += eligible
    print(f"Scale lists {tested}, all corners sharp {sharp}, split assignments {splits}")


def support_tests():
    # All edge signs in a path can be removed by vertex and column signs.
    # On two edges, complementing a line with a terminal singleton swaps its entries.
    squares = {t*t for t in P}
    assert (X[0]*Y[0]-X[1]*Y[1])**2 in squares
    assert all((x*y)**2 not in squares for x, y in product(X, Y))
    # On three edges, compare trace and determinant of the middle compression.
    allowed = {(u+v, u*v) for u, v in product(squares, repeat=2)}
    tested = 0
    for small, middle in [(X, Y), (Y, X)]:
        for left, right in [(small, P), (P, small)]:
            for i, j, k, end in product(range(2), repeat=4):
                a, b = left[::-1] if i else left
                c, d = middle[::-1] if j else middle
                e, f = right[::-1] if k else right
                d1 = (a*a, f*f)[end]
                d2 = (b*c)**2 + (d*e)**2
                off = (a*b*c, d*e*f)[end]
                assert off and (d1+d2, d1*d2-off*off) not in allowed
                tested += 1
    print(f"Excluded 4 two-edge and {tested} three-edge path cases, parallel control passes")


ELL, TOL = pi/4, 2e-7


def turn(u, v, angle):
    c, s = cos(angle), sin(angle)
    return tuple(zip(*((x*c+y*s, y*c-x*s) for x, y in zip(u, v, strict=True))))


def unit(*v):
    return tuple(x/hypot(*v) for x in v)


def frames():
    e, f, g, h = (tuple(int(i == j) for j in range(4)) for i in range(4))
    yield e, f, g, h
    x, y, z = unit(0, 1, 1, 1), unit(0, 1, -1, 0), unit(0, 1, 1, -2)
    yield e, x, y, z
    yield y, z, x, e
    yield (unit(1, 1, 1, 0, 0, 0), unit(0, 0, 0, 1, 1, 1),
           unit(1, -1, 0, 0, 0, 0), unit(0, 0, 0, 1, -1, 0))
    left, right = turn(e, f, ELL), turn(g, h, ELL)
    yield left[0], right[0], left[1], right[1]
    for a, b in product((atan2(5, 12), ELL, atan2(4, 3)), (0, atan2(5, 12)/2)):
        u, w = turn(left[0], right[0], a)
        v, t = turn(left[1], right[1], b)
        yield u, v, w, t


def angles(pair, high):
    u, v = ([x[i] for i in high] for x in pair)
    a, b = dot(u, u), dot(v, v)
    d = hypot(a-b, 2*dot(u, v))
    return [acos(sqrt(min(1, max(0, (a+b+r)/2)))) for r in (-d, d)]


def charge(t):
    return cos(t)+sin(t)-1


def row_excess(pair):
    return sum(map(hypot, *pair))-2


def cheapest(pair, a):
    # An angle minimizing the two-column cost aligns some nonzero row.
    u, v = pair
    rows = [(a*x, y) for x, y in zip(u, v, strict=True) if x or y]
    anchors = [atan2(y, x) for x, y in rows]
    def cost(t):
        c, s = cos(t), sin(t)
        return [abs(x*c+y*s) + abs(y*c-x*s) for x, y in rows]

    best = min(sum(cost(t)) for t in anchors)-a-1
    dominant = max(map(abs, u))
    eta = min(ELL, acos(min(1, dominant)))
    assert best+TOL >= row_excess(pair)+(a-1)*charge(eta)

    # Embed the right plane in four coordinates. Find a single rotation
    # meeting every row limit by intersecting circular arcs at their endpoints.
    r, s = turn(unit(12, 0, 5, 0), unit(0, 24, 0, -7), atan2(8, 15))
    limits = [sum(abs(x*i+y*j) for i, j in zip(r, s, strict=True)) for x, y in rows]
    ends = [0]
    for t, bound, (x, y) in zip(anchors, limits, rows, strict=True):
        width = asin(min(1, bound/(sqrt(2)*hypot(x, y))))-ELL
        ends.extend((t-width, t+width))
    assert any(all(x <= y+TOL for x, y in zip(cost(t), limits, strict=True)) for t in ends)
    return best


def image_tests():
    counts = [0]*6
    checks = straddled = outer = 0
    for basis in frames():
        for i, j in product(range(4), repeat=2):
            assert abs(dot(basis[i], basis[j]) - int(i == j)) <= TOL
        for r, t, alpha in product((0, ELL, atan2(5, 12)), (0, pi, atan2(3, 4)),
                                   (atan2(5, 12), atan2(3, 4), ELL, atan2(4, 3))):
            first = turn(*basis[:2], r)
            other = turn(*basis[2:], t)
            second = tuple(turn(x, y, alpha)[0] for x, y in zip(first, other, strict=True))
            p = min(alpha, 2*ELL-alpha)
            w = charge(p)
            high = [i for i, (x, y) in enumerate(zip(*first)) if x*x+y*y > 0.5+1e-12]
            beta = angles(second, high)
            z = sum(min(b, 2*ELL-b, p) for b in beta)
            for pair, total in [(first, 2*p-z), (second, z)]:
                assert row_excess(pair)+TOL >= charge(min(p, total))+charge(max(0, total-p))
            k = len(high)
            if k == 2:
                h, l = angles(first, high)
                assert sum(abs(b-alpha) for b in beta) <= h+l+TOL
                if h > p:
                    assert z+TOL >= p-l-max(0, h-ELL)
                straddled += int(beta[0] > ELL+TOL and beta[1] < ELL-TOL)
                counts[3 + int(h > ELL+TOL) - int(h < ELL-TOL)] += 1
            else:
                counts[k if k < 2 else 5] += 1
            for a in (1, 1.25, 2, 3, 17):
                one, two = (cheapest(pair, a) for pair in (first, second))
                assert one+two+TOL >= (a+1)*w
                checks += 1
                if a < 2:
                    continue
                for spend, price in ((one, two), (two, one)):
                    if spend <= w+TOL:
                        # Remove the square root from the first branch.
                        y = 1+min(w, max(0, spend))
                        rhs = price-a*w+1-sin(p)*y
                        assert rhs >= -TOL and rhs*rhs+TOL >= cos(p)**2*(2-y*y)
                        outer += 1
    assert all(counts) and straddled and outer
    print("Frame counts k=0,1,2 below/at/above pi/4,3", *counts)
    print(f"Strict straddles {straddled}, paired price checks {checks}, first-branch tests {outer}")
    print("Deterministic numerical tolerance 2e-7, high-row tie tolerance 1e-12")


if __name__ == "__main__":
    exact_prices()
    order_tests()
    support_tests()
    image_tests()
