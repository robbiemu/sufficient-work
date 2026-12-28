"""Rational checks for nearest-cells.md. Run alongside check_nearest.py."""
from fractions import Fraction as F
from itertools import combinations, product

from check_nearest import (apply, center_corners, dist, dot, independent, matrix_dist,
                           minus, nearest, plus, rotation, setup, square, times,
                           transpose, unit)


def zero(n):
    return (F(0),) * n


def identity(n):
    return tuple(unit(n, j) for j in range(n))


def flat(rows):
    return tuple(x for row in rows for x in row)


def elimination(n, rows, rhs=None):
    """Return a particular solution, a kernel basis and the rank."""
    if rhs is None:
        rhs = zero(len(rows))
    pivots = {}
    for row, b in zip(rows, rhs, strict=True):
        v = tuple(map(F, row)) + (F(b),)
        for j, u in pivots.items():
            if v[j]:
                v = minus(v, times(v[j], u))
        i = next((j for j in range(n) if v[j]), None)
        if i is None:
            assert v[-1] == 0
            continue
        v = times(1 / v[i], v)
        for j, u in pivots.items():
            if u[i]:
                pivots[j] = minus(u, times(u[i], v))
        pivots[i] = v
    particular = tuple(pivots[i][-1] if i in pivots else F(0) for i in range(n))
    kernel = []
    for j in range(n):
        if j not in pivots:
            kernel.append(tuple(-pivots[i][j] if i in pivots else F(i == j)
                                for i in range(n)))
    return particular, kernel, len(pivots)


def complete(cols):
    out = list(cols)
    for e in identity(len(cols[0])):
        if independent(out + [e]):
            out.append(e)
    return out


def get_plane(k, hs):
    """Use a first quadratic probe when p=k-1. hs is independent."""
    p, chosen = len(hs), []
    es = identity(k)

    def evaluation(e):
        return transpose([apply(h, e) for h in hs])

    if p == k - 1:
        probes = list(es) + [plus(i, j) for i, j in combinations(es, 2)]
        first = next((e for e in probes if elimination(p, evaluation(e))[2] >= 2), None)
        if first is None:
            return None
        chosen.append(first)
    while True:
        rows = [r for e in chosen for r in evaluation(e)]
        _, kernel, _ = elimination(p, rows)
        if not kernel:
            break
        chosen.append(next(e for e in es if any(apply(evaluation(e), kernel[0]))))
    assert len(chosen) <= k - 2
    if not chosen:
        chosen = list(es[:k - 2])
    else:
        chosen = complete(chosen)[:k - 2]
    return elimination(k, chosen)[1]


def interpolate(x, y, s):
    return tuple(plus(v, times(s, minus(w, v))) for v, w in zip(x, y, strict=True))


def radius(center, shift, words):
    result = F(1)
    for word in words:
        diff = minus(word, center)
        slope = dot(diff, shift)
        if slope > 0:
            result = min(result, square(diff) / (4 * slope))
    return result


def recover(ws, books, targets):
    """Recover the first word in each supplied book. Inputs are columns."""
    u = ws[0]
    k = len(u)
    hs = [tuple(minus(r, s) for r, s in zip(w, u)) for w in ws[1:]]
    assert independent([flat(h) for h in hs])
    plane = get_plane(k, hs)
    assert plane is not None and len(plane) == 2
    v = [book[0] for book in books]
    r = min(radius(z, minus(e, z), b) for z, e, b in zip(v, plane, books))
    for trial_y in range(1, 2 * k + 2):
        y = interpolate(v, plane, trial_y * r / (2 * k + 1))
        rows = [zero(j * k) + col + zero((k - j - 1) * k)
                for col in y for j in range(k)] + [flat(h) for h in hs]
        if independent(rows):
            break
    else:
        raise AssertionError("No full minor")
    rhs = flat(targets) + tuple(dot(flat(h), flat(u)) for h in hs)
    solution = elimination(k * k, rows, rhs)[0]
    x0 = tuple(solution[j:j+k] for j in range(0, k*k, k))
    source = complete(y)
    x1 = tuple(elimination(k, source, row)[0] for row in transpose(complete(targets)))
    r = radius(flat(u), minus(flat(x1), flat(x0)), [flat(w) for w in ws])
    for trial_x in range(1, k + 2):
        x = interpolate(x0, x1, trial_x * r / (k + 1))
        if independent(x):
            break
    else:
        raise AssertionError("No invertible extension")
    assert nearest(x, ws, matrix_dist) == [0]
    for word, book, d in zip(y, books, targets):
        assert nearest(word, book) == [0] and apply(x, word) == d
    return trial_y, trial_x


def interpolation_checks():
    # Along the first line the initial nonzero sample gives y1=0.
    e = identity(2)
    v = [times(F(-1, 4), e[0]), zero(2)]
    trials = [recover([e], [[z] for z in v], e)]
    assert trials == [(2, 1)]
    for k in range(3, 7):
        e = identity(k)
        # The first trial toward X1=I has zero first diagonal entry.
        u = (times(F(-1, k), e[0]),) + e[1:]
        w = (plus(u[0], times(8, e[0])),) + e[1:]
        pair = recover([u, w], [[e[-2]], [e[-1]]], e[-2:])
        assert pair == (1, 2)
        trials.append(pair)

        # Diagonal differences need a two-coordinate initial probe for p=k-1.
        for p in range(k):
            ws = [e]
            for j in range(p):
                ws.append(e[:j] + (times(F(4, 3), e[j]),) + e[j+1:])
            books = [[zero(k), times(F(1, 10), z), times(F(-1, 10), z)]
                     for z in e[:2]]
            trials.append(recover(ws, books, e[:2]))
        # The sharp family has a common image line.
        weights = setup(k - 1, F(1))[4]
        hs = [tuple(minus(r, s) for r, s in zip(w, weights[0])) for w in weights[1:]]
        assert get_plane(k, hs) is None
    print("Constructive interpolation cases:", len(trials))
    print("Maximum trials for Y and X:", *map(max, zip(*trials)))
    print("Common-line failures correctly detected: 4")


def section_checks():
    # With private words 0 and ±2e_j the center cell is the unit box.
    cases = 0
    for k in (2, 3):
        points = list(product((-1, 0, 1), repeat=k))
        for x in points:
            if not any(x):
                continue
            bound = sum(map(abs, x))
            levels = (-bound, 0, bound)
            sections = {h: [p for p in points if dot(x, p) == h] for h in levels}
            ranks = {h: elimination(k, pts)[2] for h, pts in sections.items()}
            for h in levels:
                assert ranks[h] == (1 + x.count(0) if h else k - 1)
            for a, b in product(levels, repeat=2):
                union_rank = elimination(k, sections[a] + sections[b])[2]
                criterion = min(ranks[a], ranks[b]) > 0 and union_rank >= 2
                actual = any(independent([p, q]) for p in sections[a] for q in sections[b])
                assert actual == criterion
                cases += 1
    print("Box-section tests, including point faces and collinear pairs:", cases)


def residual_checks():
    # The abstract Gram uses five dimensions. Its residual pair is a tilted
    # copy of a pair in the actual plane, with smaller paired inner products.
    e = identity(3)
    ws = [e] + [e[:2] + (plus(e[2], col),) for col in e]
    count = 0
    for h1, h2 in product((-1, 0, 1), repeat=2):
        centers = ((1, 0, h1), (0, 1, h2))
        for s, t in product((F(1, 9), F(1, 5), F(1, 4)), repeat=2):
            c, d = rotation(s)
            f, g = rotation(t)
            real = ((c, d, h1), (g, f, h2))
            x = ((c, g, 0), (d, f, 0), e[2])
            assert independent(x) and nearest(x, ws, matrix_dist) == [0]
            assert tuple(apply(x, v) for v in centers) == real
            assert all(nearest(v, centers) == [i] for i, v in enumerate(centers))
            for p, q in ((F(3, 5), F(4, 5)), (F(5, 13), F(12, 13))):
                high = [(p * i, p * j, h, q * i, q * j) for i, j, h in real]
                assert independent(high + list(identity(5)[:3]))
                assert dot(*high) == dot(*real)
                for target, lifted, center in zip(real, high, centers):
                    assert square(target) == square(lifted) and target[2] == lifted[2]
                    assert dist(target, center) < dist(lifted, center + (0, 0))
                count += 1
    print("Full-rank Gram witnesses dominated in three dimensions:", count)


def det(m):
    return m[0][0] * m[1][1] - m[1][0] * m[0][1]


def apply_adjugate(d, matrix):
    (a, b), (c, m) = matrix
    return tuple((x * m - y * c, y * a - x * b) for x, y in d)


def lifted_margin(d, left, other, T, u):
    # Sign is the winner's squared-distance advantage times |u|.
    diff = minus(flat(other), flat(left))
    m = dot(flat(apply_adjugate(d, T)), diff)
    return (1 if u > 0 else -1) * ((square(flat(other)) - square(flat(left))) * u - 2 * m)


def planar_checks():
    eps, t, _, a, ws, p1, p2, c1, c2 = setup(1, F(1))
    d = transpose((c1, c2))
    grid = [F(-1), F(0), F(1), F(2)]
    candidates = [(v[:2], v[2:]) for v in product(grid, repeat=4)]
    candidates.extend(transpose((y, z)) for y, z in product(
        center_corners(p1[0], eps), center_corners(p2[0], eps)))
    # Add a point exactly on the weight bisector.
    candidates.append((times(1 / (1 + t / 2), d[0]), (F(0), F(1))))
    seen = [0, 0]
    ties = [0, 0]
    for y in candidates:
        s = det(y)
        if not s:
            continue
        seen[int(s > 0)] += 1
        x = tuple(times(1 / s, r) for r in apply_adjugate(d, y))
        assert transpose([apply(x, col) for col in transpose(y)]) == d
        scale = 1 / max(map(abs, flat(y) + (s, F(1))))
        T = tuple(times(scale, r) for r in y)
        u = s * scale
        assert det(T) == u * scale
        check = lifted_margin(d, *ws, T, u)
        assert check == abs(u) * (matrix_dist(x, ws[1]) - matrix_dist(x, ws[0]))
        ties[0] += int(check == 0)
        for j, pp in enumerate((p1, p2)):
            for w in pp[1:]:
                center = pp[0]
                check = ((square(w) - square(center)) * scale
                         - 2 * dot(transpose(T)[j], minus(w, center)))
                assert check == scale * (dist(transpose(y)[j], w) - dist(transpose(y)[j], center))
                ties[1] += int(check == 0)
    assert min(ties) > 0

    # The impossible U and both centers have determinant zeros in the
    # closed lift for w=0. At w>0 mixed affine corner bounds forbid them.
    for sign in (-1, 1):
        T = (zero(2), zero(2))
        assert det(T) - sign * 0 == 0 and lifted_margin(d, *ws, T, sign) > 0
    for y1, y2 in product(center_corners(p1[0], eps), center_corners(p2[0], eps)):
        y = transpose((y1, y2))
        lower = (a * y2[1] - y1[1]) / (1 + t / 2)
        assert 0 < det(y) < lower
    print("Planar lifts with negative and positive determinants:", *seen)
    print("Weight and private bisector equalities:", *ties)
    print("Excluded boundary zeros in the homogeneous lift: 2")


if __name__ == "__main__":
    interpolation_checks()
    section_checks()
    residual_checks()
    planar_checks()
