"""Independent finite checks for the isoclinic ternary frontier. Standard library only."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from random import Random


def zeros(rows, cols):
    return [[F(0) for _ in range(cols)] for _ in range(rows)]


def transpose(matrix):
    return list(map(list, zip(*matrix)))


def product(left, right):
    cols = transpose(right)
    return [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in left]


def entry_sum(matrix):
    return sum(abs(x) for row in matrix for x in row)


def frobenius_squared(matrix):
    return sum(x * x for row in matrix for x in row)


def rotation(half_tangent):
    t = F(half_tangent)
    return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)


def turn_rows(matrix, i, j, cosine, sine):
    row_i, row_j = matrix[i], matrix[j]
    matrix[i] = [cosine * x + sine * y for x, y in zip(row_i, row_j)]
    matrix[j] = [-sine * x + cosine * y for x, y in zip(row_i, row_j)]


def turn_cols(matrix, i, j, cosine, sine):
    for row in matrix:
        x, y = row[i], row[j]
        row[i], row[j] = cosine * x + sine * y, -sine * x + cosine * y


def compare_frontier(p, c, s, first, second):
    """Exact comparison of two rational costs with a one-square-root formula."""
    assert first >= 0 and second >= 0 and c >= s >= 0 and c * c + s * s == 1
    beta = c + s - 1
    if second >= p * beta:
        return (first > 0) - (first < 0)
    j, u = divmod(second, beta)
    t = first - (p - j - 1) * beta + 1 - s * (1 + u)
    if t < 0:
        return -1
    square = t * t - c * c * (2 - (1 + u) ** 2)
    return (square > 0) - (square < 0)


def instance(p, cosine, sine, spare, wide1, wide2, outside, off_eigenspace=False):
    """First and second tasks have rationals on paired planes plus orthogonal spares."""
    d1, d2 = F(2, 5), F(3, 7)
    m = 2 * p + spare + outside
    q = p + spare
    first, second = zeros(m, q + wide1), zeros(m, p + wide2)
    singulars = [d1] * p + [F(i + 3, i + 4) for i in range(spare)]
    if off_eigenspace:
        assert spare
        singulars[0], singulars[-1] = singulars[-1], singulars[0]
    for i in range(p):
        first[2 * i][i] = singulars[i] * cosine
        first[2 * i + 1][i] = singulars[i] * sine
        second[2 * i][i] = d2
    for i in range(spare):
        first[2 * p + i][p + i] = singulars[p + i]
    return first, second, singulars, d2


def planar_witness(first, second, p, cosine, sine, aligned, numerator, denominator):
    c, s = max(cosine, sine), min(cosine, sine)
    sign = 1 if cosine >= sine else -1
    for i in range(p):
        t = s / (1 + c) if i < aligned else F(0)
        if i == aligned:
            t = F(numerator, denominator) * s / (1 + c)
        cx, sx = rotation(t)
        for task in (first, second):
            turn_rows(task, 2 * i, 2 * i + 1, cx, sign * sx)


def costs(first, second, singulars, d2):
    d1 = min(singulars)
    rank2 = frobenius_squared(second) / (d2 * d2)
    return (entry_sum(first) - sum(singulars)) / d1, entry_sum(second) / d2 - rank2


def check_knots_and_arcs():
    cases = 0
    strict_interior = 0
    for p in (1, 2, 3, 5):
        for cosine, sine in (rotation(F(1, 9)), rotation(F(1, 3)), (F(5, 13), F(12, 13))):
            c, s = max(cosine, sine), min(cosine, sine)
            beta = c + s - 1
            for spare in (0, 2):
                for aligned in range(p + 1):
                    for numerator in range(5):
                        first, second, singulars, d2 = instance(p, cosine, sine, spare, 2, 3, 2)
                        planar_witness(first, second, p, cosine, sine, aligned, numerator, 4)
                        e1, e2 = costs(first, second, singulars, d2)
                        assert compare_frontier(p, c, s, e1, e2) == 0
                        assert compare_frontier(p, c, s, e2, e1) == 0
                        interior = aligned < p and 0 < numerator < 4
                        assert (e1 + e2 > p * beta) == interior
                        strict_interior += interior
                        cases += 1
    print(f"Plane constructions and reflected budgets: {cases} equalities, {strict_interior} strict chord gaps")


def perturb_private(matrix, rng, gentle):
    count = len(matrix[0])
    if count >= 2:
        i, j = rng.sample(range(count), 2)
        t = rng.choice((-1, 1)) * rng.choice((F(1, 100), F(1, 60)) if gentle else (F(1, 18), F(1, 6), F(1, 2)))
        turn_cols(matrix, i, j, *rotation(t))


def check_mixed_orientations():
    rng = Random(172923)
    counts = Counter()
    for p in (1, 2, 3, 4):
        for label, spare, wide1, wide2, off in (
            ("both widths p", 0, 0, 0, False),
            ("first wider", 0, 2, 0, False),
            ("second wider", 0, 0, 3, False),
            ("both wider", 0, 2, 3, False),
            ("unequal aligned", 2, 2, 0, False),
            ("unequal tilted", 2, 1, 0, True),
        ):
            for trial in range(48):
                cosine, sine = rng.choice(((F(4, 5), F(3, 5)), (F(5, 13), F(12, 13))))
                c, s = max(cosine, sine), min(cosine, sine)
                first, second, singulars, d2 = instance(p, cosine, sine, spare, wide1, wide2, 3, off)
                if off:
                    # Rotate a high and a low singular direction in their own image.
                    # These paired left operations keep the first image projector fixed.
                    a, b = first[0], first[1]
                    axis = [cosine * x + sine * y for x, y in zip(a, b)]
                    saved = first[2 * p + spare - 1]
                    rc, rs = rotation(F(1, 4))
                    new = [rc * x + rs * y for x, y in zip(axis, saved)]
                    first[2 * p + spare - 1] = [-rs * x + rc * y for x, y in zip(axis, saved)]
                    first[0] = [cosine * x for x in new]
                    first[1] = [sine * x for x in new]
                planar_witness(first, second, p, cosine, sine, rng.randrange(p), rng.randrange(1, 9), 9)
                gentle = trial % 3 != 0
                for _ in range(2):
                    i, j = rng.sample(range(len(first)), 2)
                    t = rng.choice((-1, 1)) * (F(1, 70) if gentle else F(1, 5))
                    for task in (first, second):
                        turn_rows(task, i, j, *rotation(t))
                        perturb_private(task, rng, gentle)
                assert frobenius_squared(first) == sum(x * x for x in singulars)
                assert frobenius_squared(second) == p * d2 * d2
                e1, e2 = costs(first, second, singulars, d2)
                assert compare_frontier(p, c, s, e1, e2) >= 0
                counts[label, "all"] += 1
                if max(e1, e2) < p * (c + s - 1):
                    counts[label, "inside"] += 1
    for label, kind in counts:
        if kind == "all":
            print(f"{label}: {counts[label, kind]} exact converse checks, {counts[label, 'inside']} inside both endpoint costs")


def check_wide_interior():
    # Both 5-column frames use every column. Test interior costs above sqrt(2)-1.
    p = 4
    c, s = F(4, 5), F(3, 5)
    total = strictly_inside = 0
    for indices in combinations(range(10), 2):
        for private in range(2):
            for t in (F(-1, 40), F(1, 40)):
                first, second, singulars, d2 = instance(p, c, s, 0, 1, 1, 2)
                planar_witness(first, second, p, c, s, 1, 1, 2)
                turn_cols(first, private, p, *rotation(F(1, 75)))
                turn_cols(second, private + 1, p, *rotation(F(-1, 65)))
                for task in (first, second):
                    turn_rows(task, *indices, *rotation(t))
                    assert all(any(row[j] for row in task) for j in range(p + 1))
                e1, e2 = costs(first, second, singulars, d2)
                assert (1 + min(e1, e2)) ** 2 > 2
                assert compare_frontier(p, c, s, e1, e2) > 0
                # The curve at this budget also lies above that initial threshold.
                assert compare_frontier(p, c, s, F(1, 2), e2) < 0
                strictly_inside += max(e1, e2) < p * (c + s - 1)
                total += 1
    print(f"Wide rank-four interior: {total} two-sided perturbations, {strictly_inside} inside both endpoint costs")


def check_mixtures():
    scenarios = 0
    for p in (1, 4, 6):
        for spare in (0, 2):
            c, s = F(4, 5), F(3, 5)
            beta = c + s - 1
            endpoint = []
            for align in (0, p):
                first, second, singulars, d2 = instance(p, c, s, spare, 2, 1, 2)
                planar_witness(first, second, p, c, s, align, 0, 1)
                endpoint.append((entry_sum(first) - frobenius_squared(first), entry_sum(second) - frobenius_squared(second)))
            n1 = sum(d - d * d for d in singulars)
            n2 = p * (d2 - d2 * d2)
            for w in (F(0), F(1, 9), F(1, 2), F(7, 8), F(1)):
                losses = [(1 - w) * a + w * b for a, b in zip(*endpoint)]
                assert (losses[0] - n1) / min(singulars) == (1 - w) * p * beta
                assert (losses[1] - n2) / d2 == w * p * beta
                scenarios += 1
    print(f"Conditional two-mode expectations, with floors and both individual scales: {scenarios}")


def check_reflections():
    rng = Random(61139)
    count = 0
    equality_example = [F(1, 2)] * 4
    for p in (1, 2, 3):
        for trial in range(24):
            n = p + 1
            isometry = [[F(i == j) for j in range(n)] for i in range(n)]
            for _ in range(5):
                i, j = rng.sample(range(n), 2)
                turn_rows(isometry, i, j, *rotation(rng.choice((F(1, 2), F(1, 5), F(-1, 4)))))
            u = isometry[-1]
            if p == 3 and trial == 0:
                u = equality_example
            j = max(range(n), key=lambda i: abs(u[i]))
            if u[j] < 0:
                u = [-x for x in u]
            a = u[j]
            assert sum(abs(x) for i, x in enumerate(u) if i != j) <= 1 + a
            vec = [F(rng.randrange(-8, 9)) for _ in range(n)]
            proj = sum(x * y for x, y in zip(vec, u))
            z = [x - proj * y for x, y in zip(vec, u)]
            normal = [x + int(i == j) for i, x in enumerate(u)]
            compact = [x - z[j] * y / (1 + a) for x, y in zip(z, normal)]
            assert compact[j] == 0
            assert sum(x * x for x in compact) == sum(x * x for x in z)
            assert sum(map(abs, compact)) <= sum(map(abs, z))
            count += 1
    print(f"Right-space deletions: {count} exact norm and entrywise checks in ranks 1--3")


def dependency(matrix, support):
    """One rational null vector inside the specified dependent private columns."""
    a = [[row[j] for j in support] for row in matrix]
    pivots = []
    i = 0
    for j in range(len(support)):
        k = next((k for k in range(i, len(a)) if a[k][j]), None)
        if k is None:
            continue
        a[i], a[k] = a[k], a[i]
        a[i] = [x / a[i][j] for x in a[i]]
        for k in range(len(a)):
            if k != i and a[k][j]:
                a[k] = [x - a[k][j] * y for x, y in zip(a[k], a[i])]
        pivots.append(j)
        i += 1
    free = next(j for j in range(len(support)) if j not in pivots)
    v = [F(0)] * len(matrix[0])
    v[support[free]] = F(1)
    for i, j in enumerate(pivots):
        v[support[j]] = -a[i][free]
    assert all(sum(x * y for x, y in zip(row, v)) == 0 for row in matrix)
    return v


def check_small_gap_deletions():
    rng = Random(490601)
    total = rational_reflections = 0
    for p in (2, 4, 6, 9):
        for extra in (1, 2, 4):
            for trial in range(18):
                n = p + extra
                t = [[F(i == j and i < p) for j in range(n)] for i in range(p + 2)]
                for j in range(n):
                    k = rng.choice([k for k in range(n) if k != j])
                    turn_cols(t, k, j, *rotation(F(rng.choice((-1, 1)), 35 * p)))
                for i in range(p):
                    turn_rows(t, i, p + trial % 2, *rotation(F(rng.choice((-1, 1)), 60 * p)))
                if trial % 2:
                    turn_cols(t, 0, p, *rotation(F(1, 9)))
                excess = entry_sum(t) - p
                assert (1 + excess) ** 2 <= 2 and frobenius_squared(t) == p
                pivot = [(i, j) for i, row in enumerate(t) for j, z in enumerate(row) if 2 * z * z > 1]
                assert len(pivot) >= p
                assert len({i for i, j in pivot}) == len({j for i, j in pivot}) == len(pivot)
                off = entry_sum(t) - sum(abs(t[i][j]) for i, j in pivot)
                assert off ** 2 <= 2
                cols = [j for i, j in pivot[:p]]
                extra_col = rng.choice([j for j in range(n) if j not in cols])
                w = dependency(t, cols + [extra_col])
                magnitude = max(map(abs, w))
                assert sum(abs(w[j]) for j in cols) <= 2 * magnitude
                remainder = sum(map(abs, w)) - 2 * magnitude
                norm2 = sum(x * x for x in w)
                assert remainder <= 0 or remainder ** 2 <= norm2
                if extra == 1:
                    # The rational input rotation supplies a rational unit null in codimension one.
                    norm = F(isqrt(norm2.numerator), isqrt(norm2.denominator))
                    assert norm * norm == norm2
                    j = max(range(n), key=lambda j: abs(w[j]))
                    u = [x / norm * (1 if w[j] > 0 else -1) for x in w]
                    normal = [x + (k == j) for k, x in enumerate(u)]
                    compact = [[x - row[j] * y / (1 + u[j]) for x, y in zip(row, normal)] for row in t]
                    assert all(row[j] == 0 for row in compact)
                    assert all(sum(map(abs, a)) <= sum(map(abs, b)) for a, b in zip(compact, t))
                    assert product(compact, transpose(compact)) == product(t, transpose(t))
                    rational_reflections += 1
                total += 1
    print(f"Small-gap private compression: {total} exact null-vector certificates, {rational_reflections} reflected Gram and row checks")


def check_weighted_deletions():
    """Exercise the weighted row inequality and the stronger largest-column selection."""
    rng = Random(229903)
    weighted = strong = above_initial = 0
    for p in (4, 5, 8):
        n = p + 1
        for trial in range(20):
            orth = [[F(i == j) for j in range(n)] for i in range(n)]
            for i in range(n):
                turn_cols(orth, i, (i + 1) % n, *rotation(rng.choice((F(1, 3), F(1, 9), F(-1, 2)))))
            if p == 4 and trial == 0:
                # A rational obstruction to deleting a single coordinate by this reflection.
                u = [F(6, 13)] * 4 + [F(5, 13)]
                normal = [x + (i == 4) for i, x in enumerate(u)]
                orth = [[F(i == j) - normal[i] * normal[j] / (1 + u[-1]) for j in range(5)] for i in range(5)]
            u = orth[-1]
            a = max(map(abs, u))
            for z in orth[:-1]:
                assert sum(zj * uj for zj, uj in zip(z, u)) == 0
                assert sum(x * x for x in z) == 1
                cost = sum(map(abs, z)) - 1
                mass = sum(abs(uj) * zj * zj / a for uj, zj in zip(u, z))
                assert (cost + mass) ** 2 >= 2 * mass * mass
                weighted += 1
            if p == 4 and trial == 0:
                assert sum(map(abs, u)) > 1 + 2 * a
                delta = entry_sum(orth[:-1]) - p
                assert (2 + delta) ** 2 > 8
        for extra in (1, 2, 4):
            for trial in range(16):
                n = p + extra
                mat = [[F(i == j and i < p) for j in range(n)] for i in range(p + 2)]
                for j in range(n):
                    k = rng.choice([k for k in range(n) if k != j])
                    turn_cols(mat, k, j, *rotation(F(rng.choice((-1, 1)), 120 * p)))
                turn_cols(mat, 0, 1, *rotation(F(1, 4) if p == 4 else F(1, 6)))
                turn_rows(mat, p - 1, p, *rotation(F(1, 110)))
                delta = entry_sum(mat) - p
                # D_p = (sqrt(2)-1) A / (1+2(sqrt(2)-1)).
                target = F(3 * p - 1, p - 1) - 2 * delta
                assert target > 0 and (delta + target) ** 2 <= 2 * target ** 2
                q = [sum(x * x for x in col) for col in transpose(mat)]
                top = sorted(range(n), key=q.__getitem__, reverse=True)[:p + 1]
                h = p - sum(q[j] for j in top)
                cutoff = q[top[-1]]
                assert delta ** 2 * cutoff >= ((1 - delta) * cutoff + h) ** 2
                w = dependency(mat, top)
                a = max(map(abs, w))
                mass = sum(abs(wj) * qj / a for wj, qj in zip(w, q))
                assert (delta + mass) ** 2 >= 2 * mass ** 2
                left = sum(map(abs, w)) - 2 * a
                assert left <= 0 or left ** 2 <= sum(x * x for x in w)
                strong += 1
                above_initial += (1 + delta) ** 2 > 2
    print(f"Weighted row inequalities: {weighted}; stronger kernel checks: {strong}, {above_initial} above sqrt(2)-1")


def check_decoder():
    # Five image directions, one kernel direction, two unused output coordinates.
    p = 2
    c, s = F(4, 5), F(3, 5)
    first, second, singulars, d2 = instance(p, c, s, 1, 2, 3, 2)
    planar_witness(first, second, p, c, s, 1, 1, 2)
    diags = [F(2), F(-3), F(4), F(5), F(2, 3)]
    extra = [F(1), F(-2), F(0), F(4), F(3)]
    weight = zeros(7, 6)
    for i, d in enumerate(diags):
        weight[i][i], weight[i][-1] = d, extra[i]
    kernel = [-x / d for x, d in zip(extra, diags)] + [F(1)]
    large = 64
    gauge = zeros(6, 6)
    for i, d in enumerate(diags):
        gauge[i][i] = 1 / d
    for i, x in enumerate(kernel):
        gauge[i][-1] = x * large
    decoded_weight = product(weight, gauge)
    assert decoded_weight == [[F(i == j and i < 5) for j in range(6)] for i in range(7)]
    for task, norms in ((first, singulars), (second, [d2] * p)):
        cols = len(task[0])
        raw_kernel = [F((j + 1) * (-1) ** j * 7) for j in range(cols)]
        raw = [[task[i][j] / diags[i] + kernel[i] * raw_kernel[j] for j in range(cols)] for i in range(5)] + [raw_kernel]
        scaled = [row[:] for row in task[:5]] + [[x / large for x in raw_kernel]]
        assert product(weight, raw) == task and product(gauge, scaled) == raw
        assert max(abs(x) for row in scaled for x in row) <= 1
        assert product(decoded_weight, scaled) == task
        # Adjacent signed Bernoulli rounding has variance |x| - x^2.
        total_variance = sum(abs(x) * (1 - abs(x)) for row in scaled[:5] for x in row)
        floor = sum(d - d * d for d in norms)
        assert total_variance - floor == entry_sum(task) - sum(norms)
    print("One shared rectangular gauge realizes both costs with nonzero original kernel rows")


def check_supplement():
    repeated = 0
    for k in (1, 2, 5):
        for d1, d2 in ((F(1), F(1)), (F(1, 4), F(3, 5)), (F(2, 3), F(2, 3))):
            a, b = d1 * d1, d2 * d2
            for base, delta1, delta2 in [(0, a, b), (F(1, 4), F(1, 9), F(1, 9))]:
                h1, h2 = zeros(2 * k, 2 * k), zeros(2 * k, 2 * k)
                for j in range(0, 2 * k, 2):
                    h1[j][j] = base + delta1
                    h1[j + 1][j + 1] = base
                    for x in (j, j + 1):
                        for y in (j, j + 1):
                            h2[x][y] = delta2 / 2 + base * (x == y)
                xy, yx = product(h1, h2), product(h2, h1)
                comm = [[x - y for x, y in zip(left, right)] for left, right in zip(xy, yx)]
                singular_sq = (delta1 * delta2 / 2) ** 2
                gram = product(transpose(comm), comm)
                assert all(z == singular_sq * (i == j) for i, row in enumerate(gram) for j, z in enumerate(row))
                assert frobenius_squared(comm) == 2 * k * singular_sq
                repeated += 1
    rng = Random(20817)
    tails = 0
    for r in range(2, 8):
        for q in range(1, r + 1):
            for _ in range(5):
                gram = zeros(r, r)
                for i in range(q):
                    gram[i][i] = F(rng.randrange(1, 8), 8)
                for _ in range(6):
                    i, j = rng.sample(range(r), 2)
                    c, s = rotation(rng.choice((F(1, 5), F(1, 3), F(-1, 2))))
                    turn_rows(gram, i, j, c, s)
                    turn_cols(gram, i, j, c, s)
                diag = sorted((gram[i][i] for i in range(r)), reverse=True)
                off2 = frobenius_squared(gram) - sum(x * x for x in diag)
                assert off2 >= sum(x * x for x in diag[q:]) + sum(diag[q:]) ** 2 / q
                tails += 1
            if q == r - 1:
                proj = [[F(i == j) - F(1, r) for j in range(r)] for i in range(r)]
                assert product(proj, proj) == proj
                off2 = sum(z * z for i, row in enumerate(proj) for j, z in enumerate(row) if i != j)
                assert proj[-1][-1] ** 2 == F(q, q + 1) * off2
    print(f"Repeated-plane and shifted-Gram commutators: {repeated}; diagonal tail checks: {tails}, 6 attaining projectors")


if __name__ == "__main__":
    check_knots_and_arcs()
    check_mixed_orientations()
    check_wide_interior()
    check_mixtures()
    check_reflections()
    check_small_gap_deletions()
    check_weighted_deletions()
    check_decoder()
    check_supplement()
