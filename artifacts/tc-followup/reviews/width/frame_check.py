"""Independent rational and numerical checks for the orthonormal graph frame."""

from fractions import Fraction as F
from math import cos, pi, sin, sqrt
from random import Random


def eye(rows, cols, rank):
    return [[F(i == j and i < rank) for j in range(cols)] for i in range(rows)]


def transpose(matrix):
    return [list(col) for col in zip(*matrix)]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def multiply(left, right):
    columns = transpose(right)
    return [[dot(row, col) for col in columns] for row in left]


def rotation(t):
    return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)


def turn_rows(matrix, i, j, c, s):
    x, y = matrix[i], matrix[j]
    matrix[i] = [c * a + s * b for a, b in zip(x, y)]
    matrix[j] = [-s * a + c * b for a, b in zip(x, y)]


def turn_cols(matrix, i, j, c, s):
    for row in matrix:
        x, y = row[i], row[j]
        row[i], row[j] = c * x + s * y, -s * x + c * y


def entry_sum(matrix):
    return sum(abs(x) for row in matrix for x in row)


def inverse(matrix):
    n = len(matrix)
    work = [row[:] + unit for row, unit in zip(matrix, eye(n, n, n))]
    for j in range(n):
        pivot = next(i for i in range(j, n) if work[i][j])
        work[j], work[pivot] = work[pivot], work[j]
        scale = work[j][j]
        work[j] = [x / scale for x in work[j]]
        for i in range(n):
            if i != j and work[i][j]:
                scale = work[i][j]
                work[i] = [x - scale * y for x, y in zip(work[i], work[j])]
    return [row[n:] for row in work]


def inverse_root(graph, count):
    """Floating inverse square root of I+Z'Z by scaled Newton iteration."""
    gram = [[float(i == j) + sum(float(row[i]) * float(row[j]) for row in graph)
             for j in range(count)] for i in range(count)]
    scale = 1 + sum(gram[i][i] - 1 for i in range(count))
    root = [[float(i == j) / sqrt(scale) for j in range(count)] for i in range(count)]
    for _ in range(12):
        square = multiply(gram, multiply(root, root))
        step = [[(3 * (i == j) - square[i][j]) / 2 for j in range(count)]
                for i in range(count)]
        root = multiply(root, step)
    return root


def complete_frame(columns, frame, rank):
    for candidate in columns:
        if len(frame) == rank:
            break
        v = list(map(float, candidate))
        for _ in range(2):
            for q in frame:
                overlap = dot(v, q)
                v = [x - overlap * y for x, y in zip(v, q)]
        length = sqrt(dot(v, v))
        if length > 1e-9:
            frame.append([x / length for x in v])
    assert len(frame) == rank
    for i, x in enumerate(frame):
        for j, y in enumerate(frame):
            assert abs(dot(x, y) - (i == j)) < 5e-12


def check_frame(matrix, rank):
    columns = transpose(matrix)
    row_projector = multiply(matrix, columns)
    assert multiply(row_projector, matrix) == matrix
    assert sum(row_projector[i][i] for i in range(len(matrix))) == rank
    r2 = [dot(col, col) for col in columns]
    length = [sum(map(abs, col)) for col in columns]
    good = [j for j in range(len(columns)) if length[j] ** 2 < 2 * r2[j] ** 2]
    k = len(good)
    assert k <= rank
    rows = [max(range(len(matrix)), key=lambda i: abs(matrix[i][j])) for j in good]
    assert len(set(rows)) == k
    frame = []
    if k:
        signs = [1 if matrix[i][j] > 0 else -1 for i, j in zip(rows, good)]
        selected = [[row[j] * sign for j, sign in zip(good, signs)] for row in matrix]
        top = [selected[i] for i in rows]
        other_rows = [i for i in range(len(matrix)) if i not in rows]
        bottom = [selected[i] for i in other_rows]
        graph = multiply(bottom, inverse(top))
        assert multiply(graph, top) == bottom

        for i, j in enumerate(good):
            d = top[i][i]
            tail = length[j] - d
            slope2 = sum(row[i] ** 2 for row in graph)
            assert 2 * d * d > 1 and tail < d
            assert slope2 < 1 and d * d * slope2 <= tail * tail
            # Exact comparison of (1+sqrt(slope2))/sqrt(1+slope2) and l/r.
            rhs = (length[j] ** 2 - r2[j]) * (1 + slope2)
            assert rhs >= 0 and rhs ** 2 >= 4 * r2[j] ** 2 * slope2

        root = inverse_root(graph, k)
        bottom_frame = multiply([[float(x) for x in row] for row in graph], root)
        by_row = dict(zip(rows + other_rows, root + bottom_frame))
        frame = transpose([by_row[i] for i in range(len(matrix))])
        for i, v in enumerate(frame):
            slope2 = sum(float(row[i]) ** 2 for row in graph)
            assert v[rows[i]] + 2e-12 >= 1 / sqrt(1 + slope2)

    discarded = [j for j in range(len(columns)) if j not in good]
    discarded_cost = sum(length[j] for j in discarded)
    discarded_mass = sum(r2[j] for j in discarded)
    assert discarded_cost ** 2 >= 2 * discarded_mass ** 2
    assert discarded_mass == rank - sum(r2[j] for j in good)
    complete_frame(columns, frame, rank)
    gap = float(sum(length) - rank)
    for phi in (0.0, pi / 15, pi / 8, pi / 4):
        total = 0.0
        for v in frame:
            t = min(1.0, max(map(abs, v)))
            total += (cos(phi) + sin(phi) if t <= cos(phi) else t + sqrt(1 - t * t)) - 1
        assert total <= gap + 3e-8 * rank, (rank, k, phi, total, gap)
    return k, (sum(length) ** 2 < 2 * rank ** 2)


def generic_frames():
    rng = Random(7318902)
    counts = dict(total=0, empty=0, partial=0, full=0, below_cap=0)
    for p in (1, 2, 3, 4, 5, 7, 9):
        for attempt in range(10):
            m, n = p + 1 + attempt % 3, p + 1 + attempt % 4
            matrix = eye(m, n, p)
            for turn, width in ((turn_rows, m), (turn_cols, n)):
                for step in range(p + attempt % 4):
                    i, j = rng.sample(range(width), 2)
                    den = rng.choice((28, 60, 100) if attempt % 3 == 0 else (3, 5, 12))
                    turn(matrix, i, j, *rotation(F(rng.choice((-1, 1)), den)))
            if attempt % 3 == 2:
                matrix.reverse()
                for row in matrix:
                    row.reverse()
            k, below_cap = check_frame(matrix, p)
            counts['total'] += 1
            counts['empty' if k == 0 else 'full' if k == p else 'partial'] += 1
            counts['below_cap'] += below_cap
    print('Rational rotated partial isometries:', counts)
    assert all(counts.values())


def stress_examples():
    v1 = [F(i, 325) for i in (316, -12, -75)]
    v2 = [F(i, 325) for i in (-12, 309, -100)]
    assert dot(v1, v1) == dot(v2, v2) == 1 and dot(v1, v2) == 0
    witness = [[F(399, 401) * a, b, F(40, 401) * a] for a, b in zip(v1, v2)]
    assert check_frame(witness, 2) == (2, True)
    assert entry_sum(witness) - 2 == F(439, 401) * F(403, 325) + F(421, 325) - 2
    graph = multiply([witness[2][:2]], inverse([row[:2] for row in witness[:2]]))
    assert graph == [[-F(1, 4), -F(1, 3)]]

    # More than p entries can exceed 1/sqrt(2). The stricter column selection matters.
    for p in (3, 5, 8):
        projection = [[F(i == j) - F(1, p + 1) for j in range(p + 1)]
                      for i in range(p + 1)]
        assert sum(2 * x * x > 1 for row in projection for x in row) == p + 1
        assert check_frame(projection, p) == (0, False)
    assert check_frame(eye(7, 8, 5), 5) == (5, True)
    print('Worked graph slopes 1/4, 1/3; three dense-diagonal projections; padded identity')


def compare_frontier(p, c, s, first, second):
    beta = c + s - 1
    if second >= p * beta:
        return (first > 0) - (first < 0)
    j, u = divmod(second, beta)
    offset = first + 1 - (p - j - 1) * beta - s * (1 + u)
    if offset < 0:
        return -1
    value = offset ** 2 - c * c * (2 - (1 + u) ** 2)
    return (value > 0) - (value < 0)


def paired_planes():
    equalities = strict = 0
    for p in (5, 7, 9):
        for ct, st in ((F(4, 5), F(3, 5)), (F(20, 29), F(21, 29)),
                       (F(3, 5), F(4, 5))):
            c, s = max(ct, st), min(ct, st)
            beta = c + s - 1
            for mix in (False, True):
                first, second = eye(2 * p + 1, p + 2, 0), eye(2 * p + 1, p + 1, 0)
                for j in range(p):
                    first[2 * j][j], first[2 * j + 1][j] = ct, st
                    second[2 * j][j] = 1
                    t = s / (1 + c) if j < p // 2 else F(0)
                    if j == p // 2:
                        t = s / (2 * (1 + c))
                    if ct < st:
                        t = -t
                    for matrix in (first, second):
                        turn_rows(matrix, 2 * j, 2 * j + 1, *rotation(t))
                if mix:
                    for matrix in (first, second):
                        turn_rows(matrix, 0, 3, *rotation(F(1, 190)))
                        turn_rows(matrix, 2 * p - 1, 2 * p, *rotation(F(1, 170)))
                        for extra in range(len(matrix[0]) - p):
                            turn_cols(matrix, extra + 1, p + extra, *rotation(F(1, 270)))
                        assert all(any(col) for col in transpose(matrix))
                else:
                    # Start the supplied products with every private column active.
                    # Their separate inverse rotations realize these arc witnesses.
                    for matrix in (first, second):
                        supplied = [row[:] for row in matrix]
                        extras = range(len(matrix[0]) - p)
                        for extra in extras:
                            turn_cols(supplied, extra, p + extra, *rotation(F(1, 3 + extra)))
                        assert all(any(col) for col in transpose(supplied))
                        for extra in reversed(extras):
                            turn_cols(supplied, extra, p + extra, *rotation(-F(1, 3 + extra)))
                        assert supplied == matrix
                e1, e2 = entry_sum(first) - p, entry_sum(second) - p
                assert 0 < e1 < p * beta and 0 < e2 < p * beta
                sign = compare_frontier(p, c, s, e1, e2)
                assert sign == int(mix)
                if p == 5 and ct == F(4, 5) and not mix:
                    assert (e1, e2) == (F(196, 185), F(198, 185))
                # Both b and F_p(b) exceed 17/20, which is above the former D_p.
                mid = F(17, 20)
                term = F(3 * p - 1, p - 1) - 2 * mid
                assert term > 0 and (mid + term) ** 2 > 2 * term ** 2
                assert e2 > mid and compare_frontier(p, c, s, mid, e2) < 0
                equalities += not mix
                strict += mix
    print(f'Previously uncovered budgets, both widths > rank: {equalities} exact arc points, '
          f'{strict} strict mixed-coordinate checks')


if __name__ == '__main__':
    stress_examples()
    generic_frames()
    paired_planes()
