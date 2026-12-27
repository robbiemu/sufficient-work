"""Independent exact checks on the previous width, endpoint and chart claims."""

from fractions import Fraction as F
from math import factorial, isqrt
from random import Random

from frame_check import dot, entry_sum, eye, multiply, rotation, transpose, turn_cols, turn_rows


def null_vector(matrix):
    work = [row[:] for row in matrix]
    n = len(work[0])
    pivots = []
    for j in range(n):
        h = len(pivots)
        pivot = next((i for i in range(h, len(work)) if work[i][j]), None)
        if pivot is None:
            continue
        work[h], work[pivot] = work[pivot], work[h]
        scale = work[h][j]
        work[h] = [x / scale for x in work[h]]
        for i, row in enumerate(work):
            if i != h:
                scale = row[j]
                work[i] = [x - scale * y for x, y in zip(row, work[h])]
        pivots.append(j)
    free = next(j for j in range(n) if j not in pivots)
    vector = [F(j == free) for j in range(n)]
    for i, j in enumerate(pivots):
        vector[j] = -work[i][free]
    assert all(dot(row, vector) == 0 for row in matrix)
    return vector


def reflect(matrix, u):
    assert dot(u, u) == 1 and all(not dot(row, u) for row in matrix)
    pivot = max(range(len(u)), key=lambda j: abs(u[j]))
    if u[pivot] < 0:
        u = [-x for x in u]
    normal = [x + (j == pivot) for j, x in enumerate(u)]
    after = [[x - row[pivot] * y / (1 + u[pivot]) for x, y in zip(row, normal)]
             for row in matrix]
    assert all(row[pivot] == 0 for row in after)
    assert all(sum(map(abs, row)) <= sum(map(abs, raw)) for row, raw in zip(after, matrix))
    assert multiply(after, transpose(after)) == multiply(matrix, transpose(matrix))
    return after


def weighted_rows():
    rng = Random(183704)
    easy = hard = 0
    for n in (4, 5, 6, 9):
        for attempt in range(50):
            v = [rng.randint(-4, 4) for _ in range(n)]
            v[0] += 27 if attempt % 2 else 5
            vv = dot(v, v)
            # Independent Householder samples of an orthogonal pair.
            u = [F(i == 0) - F(2 * x * v[0], vv) for i, x in enumerate(v)]
            z = [F(i == 1) - F(2 * x * v[1], vv) for i, x in enumerate(v)]
            assert dot(u, u) == dot(z, z) == 1 and dot(u, z) == 0
            gap = sum(map(abs, z)) - 1
            a = max(map(abs, u))
            mass = sum(abs(x) * y * y for x, y in zip(u, z)) / a
            assert gap >= 0 and (gap + mass) ** 2 >= 2 * mass ** 2
            easy += (1 + gap) ** 2 >= 2
            hard += (1 + gap) ** 2 < 2
    u = [F(1, 2)] * 4
    after = reflect([[F(1), -F(1), F(0), F(0)]], u)
    assert entry_sum(after) == 2 and sum(u) == 1 + 2 * max(u)
    # For the five-dimensional constant vector, ||u||1 - 2 max|u| = 3/sqrt(5) > 1.
    assert 3 ** 2 > 5
    print(f'Weighted row bound: {hard} below sqrt(2), {easy} at or above; '
          'rank-three reflection equality; uniform five-coordinate boundary')


def low_cost_deletions():
    total = reflected = 0
    for p in (4, 5, 8):
        for excess_width in (1, 2, 4):
            n = p + excess_width
            matrix = eye(p + 1, n, p)
            c, s = (F(4, 5), F(3, 5)) if p == 4 else (F(12, 13), F(5, 13))
            turn_rows(matrix, 0, 1, c, s)
            for j in range(n):
                turn_cols(matrix, j, (j + 1) % n, *rotation(F(1, 1000 * p + j)))
            turn_rows(matrix, p - 1, p, *rotation(F(-1, 1200 * p)))
            assert all(any(col) for col in transpose(matrix))
            delta = entry_sum(matrix) - p
            term = F(3 * p - 1, p - 1) - 2 * delta
            assert term > 0 and (term + delta) ** 2 < 2 * term ** 2
            assert (1 + delta) ** 2 > 2
            q = [dot(col, col) for col in transpose(matrix)]
            pick = sorted(range(n), key=q.__getitem__, reverse=True)[:p + 1]
            cutoff, tail = q[pick[-1]], p - sum(q[j] for j in pick)
            assert delta < 1 and delta ** 2 * cutoff >= ((1 - delta) * cutoff + tail) ** 2
            restricted = [[row[j] for j in pick] for row in matrix]
            w = null_vector(restricted)
            difference = sum(map(abs, w)) - 2 * max(map(abs, w))
            assert difference <= 0 or difference ** 2 <= dot(w, w)
            if excess_width == 1:
                square = dot(w, w)
                norm = F(isqrt(square.numerator), isqrt(square.denominator))
                assert norm * norm == square
                reflect(restricted, [x / norm for x in w])
                reflected += 1
            total += 1
    print(f'{total} nonzero-column matrices above the first gap and below D_p; '
          f'{reflected} full exact Gram/row-cost reflection replays')


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]]


def chart_terms(t):
    rows = ([0, 0, F(21, 4)], [1, 3, 4], [5, -4, 4])
    signs = ([0, 1, 1], [-1, 0, -1], [1, 1, 1])
    d, dp = 1 + t * t, 2 * t
    z, zp = [1 - t * t, 2 * t, 0], [-2 * t, 2, 0]
    v, vp = cross(rows[1], z), cross(rows[1], zp)
    w = cross(z, v)
    wp = [x + y for x, y in zip(cross(zp, v), cross(z, vp))]

    def signed(coeff, axis):
        return sum(s * dot(row, axis) for row, s in zip(rows, coeff))

    if abs(t) <= F(1, 100):
        for axis, col_signs in zip((z, v, w), signs):
            assert [(dot(row, axis) > 0) - (dot(row, axis) < 0) for row in rows] == col_signs
    a, ap = signed(signs[0], z), signed(signs[0], zp)
    b = d * signed(signs[1], v) + signed(signs[2], w)
    bp = dp * signed(signs[1], v) + d * signed(signs[1], vp) + signed(signs[2], wp)
    q, qp = dot(v, v), 2 * dot(v, vp)
    # Differentiate A/d and (B/d) as rational functions before isolating the radical.
    first_derivative = (ap - a * dp / d) / d
    numerator_derivative = (bp - b * dp / d) / d
    residual = numerator_derivative * q - b * qp / (2 * d)
    squared = 4 * d ** 4 * (first_derivative ** 2 * q ** 3 - residual ** 2)
    return a, b, q, squared


def first_coefficients(values):
    # Exact first three Taylor coefficients of a polynomial of degree at most four.
    m2, m1, zero, p1, p2 = values
    return zero, (m2 - 8 * m1 + 8 * p1 - p2) / 12, (-m2 + 16*m1 - 30*zero + 16*p1 - p2) / 24


def degree_example():
    values = [chart_terms(F(i))[-1] for i in range(-10, 11)]
    for _ in range(16):
        values = [b - a for a, b in zip(values, values[1:])]
    leading = -7040000
    assert values == [leading * factorial(16)] * 5
    samples = [chart_terms(F(i)) for i in range(-2, 3)]
    a, b, q = [first_coefficients([row[j] for row in samples]) for j in range(3)]
    s0 = F(5)
    assert s0 * s0 == q[0]
    s1 = q[1] / (2 * s0)
    s2 = (q[2] - s1 * s1) / (2 * s0)
    h0 = b[0] / s0
    h1 = (b[1] - h0 * s1) / s0
    h2 = (b[2] - h0 * s2 - h1 * s1) / s0
    constant = a[0] + h0
    assert (constant, a[1] + h1, 2 * (a[2] + h2 - constant)) == (F(99, 4), 0, -F(464, 25))
    for t in (-F(1, 100), F(1, 100)):
        a, b, q, _ = chart_terms(t)
        difference = (1 + t*t) * constant - a
        assert b > 0 and difference > 0 and difference * difference * q > b * b
    print('Five shifted sixteenth differences give leading coefficient -7040000; '
          'signed cost jet (99/4, 0, -464/25 second derivative); strict decrease on both sides')


def endpoint():
    amplitudes = [F(1, 4), F(1, 2), F(3, 4)]
    projected = [[F(3, 5), F(4, 5), F(0)], [F(0), F(0), F(1)]]
    pi_e = multiply(transpose(projected), projected)
    assert multiply(pi_e, pi_e) == pi_e
    weighted = sum(pi_e[i][i] * x for i, x in enumerate(amplitudes))
    assert weighted == F(29, 25) and weighted > 2 * min(amplitudes)
    assert pi_e[0][1] * (amplitudes[1] ** 2 - amplitudes[0] ** 2) != 0
    second_amp = F(2, 3)
    z = [[F(3, 5), 0], [0, 1], [F(4, 5), 0]]
    cases = 0
    for c, s in ((F(3, 5), F(4, 5)), (F(4, 5), F(3, 5))):
        v = [[c * x, c * y] for x, y in transpose(projected)] + [[s, 0], [0, s]]
        c2 = [[second_amp * x for x in row] for row in multiply(v, transpose(z))]
        axes = transpose(v) + [[-F(4, 5), F(3, 5), 0, 0, 0],
                               [-s * F(3, 5), -s * F(4, 5), 0, c, 0], [0, 0, -s, 0, c]]
        assert multiply(axes, transpose(axes)) == eye(5, 5, 5)
        sqrt_m = [[c*x for x in row] for row in pi_e]
        sqrt_rest = [[F(i == j)+(s-1)*pi_e[i][j] for j in range(3)] for i in range(3)]
        m = multiply(sqrt_m, sqrt_m)
        assert all(m[i][j] == c * c * pi_e[i][j] for i in range(3) for j in range(3))
        rest = multiply(sqrt_rest, sqrt_rest)
        assert all(m[i][j] + rest[i][j] == (i == j) for i in range(3) for j in range(3))
        beta = c + s - 1
        assert beta * weighted == F(58, 125)
        assert beta * (weighted - 2 * min(amplitudes)) == F(33, 125)
        floor1 = sum(x - x*x for x in amplitudes)
        assert floor1 + beta * weighted == F(1089, 1000)
        for t in (F(0), F(1, 9), -F(2, 7)):
            local = [row[:] for row in axes]
            turn_rows(local, 0, 1, *rotation(t))
            turn_rows(local, 2, 4, *rotation(-t))
            first = [[row[j] * amplitudes[j] for j in range(3)] + [F(0)] for row in local]
            turn_cols(first, 0, 3, *rotation(t))
            turn_cols(first, 0, 1, *rotation(2 * t))
            assert entry_sum(first) - sum(amplitudes) >= beta * weighted
            raw_second = multiply(local, c2)
            q1, q2 = [[x / second_amp for x in row] for row in raw_second[:2]]
            q3 = cross(q1, q2)
            assert multiply([q1, q2, q3], transpose([q1, q2, q3])) == eye(3, 3, 3)
            decoded_second = multiply(raw_second, transpose([q1, q2, q3]))
            assert entry_sum(decoded_second) == 2 * second_amp
            cases += 1
    print(f'{cases} mixed-eigenspace endpoint axes, both acute-angle orders: '
          'first lower bound 1089/1000, improvement 33/125 over the coarse bound')


if __name__ == '__main__':
    weighted_rows()
    low_cost_deletions()
    degree_example()
    endpoint()
