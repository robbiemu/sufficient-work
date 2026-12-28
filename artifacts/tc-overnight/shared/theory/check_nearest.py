"""Exact checks for nearest-rounding.md. Run without optimization."""
from fractions import Fraction as F
from itertools import product


def plus(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


def times(s, x):
    return tuple(s * a for a in x)


def minus(x, y):
    return plus(x, times(-1, y))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def square(x):
    return dot(x, x)


def dist(x, y):
    return square(minus(x, y))


def unit(k, i):
    return tuple(F(i == j) for j in range(k))


def transpose(rows):
    return tuple(zip(*rows, strict=True))


def apply(matrix, x):
    return tuple(dot(row, x) for row in matrix)


def matrix_dist(left, right):
    return sum(dist(x, y) for x, y in zip(left, right, strict=True))


def nearest(x, words, metric=dist):
    costs = [metric(x, w) for w in words]
    best = min(costs)
    return [j for j, c in enumerate(costs) if c == best]


def independent(columns):
    reduced = {}
    for v in columns:
        for i, row in reduced.items():
            v = minus(v, times(v[i], row))
        if not any(v):
            return False
        pivot = next(j for j, x in enumerate(v) if x)
        reduced[pivot] = times(F(1) / v[pivot], v)
    return True


def earlier_examples():
    u = ((1, 0), (0, 4))
    x = ((F(4, 3), 0), (0, 4))
    sam = ((F(3, 4), 0), (1, F(1, 5)))
    e = unit(2, 0)
    assert nearest(e, sam) == [1]
    assert apply(x, sam[0]) == e
    assert dist(e, apply(u, sam[0])) == F(1, 16)
    assert square(apply(u, sam[1])) > F(5, 4) ** 2
    assert nearest(x, (u, tuple(times(2, row) for row in u)), matrix_dist) == [0]

    # D and Y have their common denominator sqrt(10) suppressed.
    u = ((2, 0), (0, 1))
    x = ((2, F(-1, 3)), (F(-2, 3), F(3, 2)))
    d = ((3, -1), (1, 3))
    rays = ((F(1, 2), 0), (F(3, 10), F(4, 5)))
    y = tuple(times(3, z) for z in rays)
    assert [square(v) for v in d] == [10, 10] and dot(*d) == 0
    assert dot((F(1, 2), 3), rays[1]) / square(rays[1]) == F(255, 73)
    assert independent(x) and tuple(apply(x, v) for v in y) == d
    assert nearest(x, (u, tuple(times(2, row) for row in u)), matrix_dist) == [0]
    loss = sum(dist(target, apply(u, v)) for target, v in zip(d, y)) / 10
    assert loss == F(1, 5)
    print("Earlier examples with two weight words: 1/16 per request and 1/5 total")


def evaluation_witnesses():
    count = 0
    for k in range(2, 9):
        e = tuple(unit(k, j) for j in range(k))
        n = k - 2
        # The extra difference and the first difference have independent
        # images on one test vector, giving a first cut of size two.
        for extra in range(1 + int(k >= 3)):
            slots = [(0, j) for j in range(n)] + [(1, 0)] * extra
            weights = [e]
            for i, j in slots:
                rows = list(e)
                rows[i] = plus(rows[i], times(F(1, 2), e[j]))
                weights.append(tuple(rows))
            private = [e[n], e[n + 1]]
            ys = [plus(v, tuple(F((i + 1) * (j + 1), 100) if j < n else F(0)
                                for j in range(k))) for i, v in enumerate(private)]
            targets = [times(2, e[n]), plus(e[n], times(3, e[n + 1]))]
            for j, u in enumerate(weights):
                cols = list(transpose(u)[:n])
                # Keep the first n columns, then force the two products.
                for y, d in zip(ys, targets):
                    lead = apply(u, y[:n] + (0, 0))
                    cols.append(minus(d, lead))
                x = transpose(cols)
                assert independent(cols)
                assert nearest(x, weights, matrix_dist) == [j]
                for w in weights:
                    assert matrix_dist(x, w) == matrix_dist(x, u) + matrix_dist(u, w)
                for i, (y, d) in enumerate(zip(ys, targets)):
                    assert nearest(y, private) == [i]
                    assert apply(x, y) == d
                count += 1
    print("Strict evaluation witnesses in widths 2 through 8:", count)


def private_book(v, eps):
    k = len(v)
    last = unit(k, k - 1)
    directions = [last] + [plus(last, unit(k, i)) for i in range(k - 1)]
    return [v] + [plus(v, times(sign * eps, e))
                  for e in directions for sign in (1, -1)]


def setup(q, delta):
    eps, t, g, a = delta / 10, delta / (2 * q), 100 * q / delta, 1 + delta
    ones = (F(1),) * q
    v1, v2 = ones + (F(0),), ones + (F(1),)
    identity = tuple(unit(q + 1, i) for i in range(q + 1))
    u = identity[:q] + (times(g, identity[-1]),)
    weights = [u] + [(plus(u[0], times(t, e)),) + u[1:] for e in identity[:q]]
    return (eps, t, g, a, weights, private_book(v1, eps), private_book(v2, eps),
            times(a, v1), apply(u, v2))


def center_corners(v, eps):
    # Coordinates are deviations in y_k and in all y_j+y_k.
    for bits in product((-1, 1), repeat=len(v)):
        last = bits[-1] * eps / 2
        yield plus(v, tuple(b * eps - last for b in bits[:-1]) + (last,))


def radial_at_least(r2, s2, gap2):
    mid = r2 + s2 - gap2
    return mid >= 0 and mid * mid >= 4 * r2 * s2


def fixed_frontier(q, delta):
    eps, t, g, a, ws, p1, p2, c1, c2 = setup(q, delta)
    u = ws[0]
    v1, v2 = p1[0], p2[0]
    floor = q * delta ** 2
    high = floor - 2 * delta * eps + (1 + g ** 2) * eps ** 2
    low = floor - 2 * delta * t + t ** 2
    all1, forced1 = [], []
    triples = 0
    for w in ws:
        for v in p1[1:]:
            assert radial_at_least(square(apply(w, v)), square(c1), (8 * q) ** 2)
        for v in p2[1:]:
            assert radial_at_least(square(apply(w, v)), square(c2), 1)
        for i, j in product(range(len(p1)), range(len(p2))):
            x, y = dist(c1, apply(w, p1[i])), dist(c2, apply(w, p2[j]))
            triples += 1
            all1.append(x)
            if y < t ** 2:
                assert w == u and j == 0
                forced1.append((x, i))
    assert min(all1) == low and min(forced1) == (floor, 0)
    assert min(x for x, j in forced1 if j) == high
    # The fallback at X=U has a tie, all branches incur the same loss.
    assert nearest(v2, p2) == [0]
    near = nearest(c1, p1)
    assert len(near) == q
    assert all(dist(c1, apply(u, p1[i])) == high for i in near)
    x = tuple(times(a, row[:-1]) + (-delta,) for row in u[:-1]) + (u[-1],)
    assert independent(x) and nearest(x, ws, matrix_dist) == [1]
    assert apply(x, v1) == c1 and apply(x, v2) == c2
    assert dist(c1, apply(ws[1], v1)) == low
    assert dist(c2, apply(ws[1], v2)) == t ** 2

    # Probe all vertices of both exact center cells. The proof bounds
    # their interiors as well and is independent of these samples.
    corners = [list(center_corners(v, eps)) for v in (v1, v2)]
    for pp, cc in zip((p1, p2), corners):
        assert all(0 in nearest(y, pp) for y in cc)
    bound = ((1 + delta / 4) * (1 + 3 * delta / 20) * (1 + delta / 19)
             + F(3, 2) * delta / 19)
    assert bound <= 1 + 45 * delta / 76 < 1 + 3 * delta / 5
    for y1, y2 in product(*corners):
        rho = y1[-1] / y2[-1]
        h = minus(y1, times(rho, y2))
        assert h[-1] == 0 and min(h[:-1]) > 0
        assert h[0] + t * sum(h) / 2 + rho + abs(rho) * t <= bound
    return triples, len(corners[0]) * len(corners[1])


def rotation(half_tangent):
    r = half_tangent
    return ((1 - r * r) / (1 + r * r), 2 * r / (1 + r * r))


def negative_turn(x, rot):
    c, s = rot
    return (c * x[0] + s * x[1], -s * x[0] + c * x[1])


def free_curve(delta):
    _, t, g, a, ws, p1, p2, c1, c2 = setup(1, delta)
    z1, z2 = apply(ws[1], p1[0]), apply(ws[1], p2[0])
    r2, s2 = square(c2), square(z2)
    P = r2 * s2
    u, v = g * g + 1 + t, t * g
    assert P == u * u + v * v
    assert s2 > r2 and (r2 + s2 - t * t) ** 2 < 4 * P

    def check_witness(d1, d2, winner):
        assert square(d1) == a * a and square(d2) == r2 and dot(d1, d2) == a
        x = transpose((d1, minus(d2, d1)))
        assert independent(x) and nearest(x, ws, matrix_dist) == [winner]
        assert apply(x, p1[0]) == d1 and apply(x, p2[0]) == d2
        return dist(d1, apply(ws[winner], p1[0])), dist(d2, apply(ws[winner], p2[0]))

    # The left branch includes zero and a strictly positive rational budget.
    cos2, sin2 = (g * g - 1) / r2, 2 * g / r2
    shown = []
    for r in (F(0), t / (10 * g * g)):
        c, s = rotation(r)
        d1 = negative_turn(times(a, (-cos2, sin2)), (c, s))
        d2 = negative_turn(c2, (c, s))
        loss, b = check_witness(d1, d2, 0)
        assert b == 2 * r2 * (1 - c) and (b > 0) == (r > 0)
        assert radial_at_least(s2, r2, b) and (s2 + r2 - b) ** 2 > 4 * P
        assert loss == a * a + 1 + 2 * a * (cos2 * c - sin2 * s)
        assert loss > 3 and a * (cos2 * c - sin2 * s) > 1 + 3 * delta / 5
        shown.append((loss, b))

    # At b* use vectors multiplied by sqrt(P). All comparisons stay rational.
    d1 = negative_turn(c1, (u, v))
    d2 = negative_turn(c2, (u, v))
    x = transpose((d1, minus(d2, d1)))
    assert independent(x) and apply(x, p1[0]) == d1 and apply(x, p2[0]) == d2
    assert square(d1) == P * a * a and square(d2) == P * r2 and dot(d1, d2) == P * a
    assert d2 == times(r2, z2)
    assert x[0][0] > 0 and x[0][0] ** 2 > (1 + t / 2) ** 2 * P
    assert 4 * dot(d1, z1) ** 2 > P * (a * a + square(z1) - delta ** 2) ** 2
    assert dot(d1, z1) > 0

    # The right branch includes an interior budget and saturation.
    for r in (t / (4 * g), F(0)):
        c, s = rotation(r)
        assert s * u < c * v
        d1, d2 = negative_turn(c1, (c, s)), negative_turn(c2, (c, s))
        loss, b = check_witness(d1, d2, 1)
        assert (s2 + r2 - b) ** 2 < 4 * P
        assert (b < t * t) if r else (b == t * t)
        assert b == s2 + r2 - 2 * (u * c + v * s)
        assert loss == a * a + (1 + t) ** 2 - 2 * a * (1 + t) * c
        assert loss < delta * delta
        shown.append((loss, b))
    return shown


def main():
    earlier_examples()
    evaluation_witnesses()
    deltas = [F(1), F(1, 2), F(1, 5), F(1, 16)]
    totals = [fixed_frontier(q, d) for q in range(1, 6) for d in deltas]
    print("Fixed-axis instances, triples and cell-corner pairs:",
          len(totals), *map(sum, zip(*totals)))
    for delta in deltas:
        shown = free_curve(delta)
        print(f"Free axes, delta={delta}, five witnesses including b*."
              f" At b=0 the exact ratio is {shown[0][0] / delta ** 2}.")
        if delta == 1:
            for loss, budget in shown:
                print(f"  b={budget}, D1={loss}")


if __name__ == "__main__":
    main()
