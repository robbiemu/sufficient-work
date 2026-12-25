"""Independent finite checks for the two-group centered update decision.

Run with Python 3.11, -B, and the path to trace_alignment.py as the only
argument. All arithmetic is integral or rational. See review.md for proofs of
the checks based on an auxiliary scalar and real-root signatures.
"""
from fractions import Fraction as F
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from math import lcm
from pathlib import Path
import sys


def mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def integral(values):
    scale = lcm(*(x.denominator for x in values))
    return [int(x * scale) for x in values]


def signature(matrix):
    """Real signature by congruence. Use an integer-scaled Schur complement."""
    rows = [list(row) for row in matrix]
    answer = 0
    while rows:
        size = range(len(rows))
        pivot = next((i for i in size if rows[i][i]), None)
        if pivot is None:
            pair = next(((i, j) for i in size for j in size if rows[i][j]), None)
            if not pair:
                break
            pivot, j = pair
            for k in size:
                rows[pivot][k] += rows[j][k]
            for k in size:
                rows[k][pivot] += rows[k][j]
        entry = rows[pivot][pivot]
        sign = 1 if entry > 0 else -1
        answer += sign
        rest = [i for i in size if i != pivot]
        rows = [[abs(entry) * rows[i][j] - sign * rows[pivot][i] * rows[pivot][j]
                 for j in rest] for i in rest]
    return answer


def sign_sum(p, tests):
    """For each g, sum sign(g(r)) over distinct real roots r of p."""
    p = integral(p)
    assert p[-1] > 0
    degree = len(p) - 1
    # Rescale roots by the leading coefficient so the new polynomial is monic.
    lead = p[-1]
    monic = [p[i] * lead ** (degree - 1 - i) for i in range(degree)] + [1]
    moments = [degree]
    for k in range(1, 2 * degree - 2 + max(map(len, tests))):
        value = -k * monic[degree - k] if k <= degree else 0
        moments.append(value - sum(monic[degree - j] * moments[k - j]
                                   for j in range(1, min(degree, k - 1) + 1)))
    result = []
    for g in tests:
        h = [x * lead ** (len(g) - 1 - i) for i, x in enumerate(integral(g))]
        terms = [sum(x * moments[k + i] for i, x in enumerate(h))
                 for k in range(2 * degree - 1)]
        result.append(signature([terms[j:j + degree] for j in range(degree)]))
    return result


def nonnegative(poly):
    """A polynomial tending to +infinity can only dip below 0 at a minimum."""
    p = integral(poly)
    while p and p[-1] == 0:
        p.pop()
    if len(p) < 2:
        return not p or p[0] >= 0
    if p[-1] < 0 or len(p) % 2 == 0:
        return False
    derivative = [i * x for i, x in enumerate(p) if i]
    signed, nonzero = sign_sum(derivative, [p, mul(p, p)])
    return signed == nonzero


def supports(q, p, r):
    """Decide whether some 0<t<1 has Q-P/t-R/(1-t) positive semidefinite."""
    if not any(p) or not any(r):
        a, b, d = [x - y - z for x, y, z in zip(q, p, r)]
        return a >= 0 and d >= 0 and a * d >= b * b
    # Each form is represented by (entry_11, entry_12, entry_22).
    a, b, d = [[-y, x + y - z, -x] for x, y, z in zip(q, p, r)]
    det = [x - y for x, y in zip(mul(a, d), mul(b, b))]
    trace = [x + y for x, y in zip(a, d)]
    # Count roots with h=t(1-t)>0 and trace>=0. Include a zero matrix.
    h = [0, 1, -1]
    hh = mul(h, h)
    ht, hht = mul(h, trace), mul(hh, trace)
    s1, s2, s3, s4, s5, s6 = sign_sum(
        det, [h, hh, ht, hht, mul(ht, trace), mul(hht, trace)])
    count4 = 2 * (s1 + s2) + s3 + s4 - s5 - s6
    assert 0 <= count4 <= 16 and count4 % 4 == 0
    return count4 > 0


def contrasts(n, p, q, overlap):
    """Construct the rows, without using the closed-form contrast formula."""
    first = set(range(p))
    second = set(range(overlap)) | set(range(p, p + q - overlap))
    assert len(first & second) == overlap and max(second, default=-1) < n
    x = [n * int(i in first) - p for i in range(n)]
    y = [n * int(i in second) - q for i in range(n)]
    assert sum(x) == sum(y) == 0
    return tuple(F(sum(i * j for i, j in zip(a, b)), n * n)
                 for a, b in ((x, x), (x, y), (y, y)))


def independent(N, m, k, s, t, L2, traces, c, overlaps):
    # Multiply both updates by k, keeping every comparison unchanged.
    a, b = s - F(k * m, N), t - F(k * m, N)
    if L2 == 0 or a * b <= 0:
        return False
    Q = (a * a * L2, a * b * c * L2, b * b * L2)
    blocks = [(m, s, t), (N - m, k - s, k - t)]
    P, R = [(u * T, w * c * T, v * T)
            for ((n, p, q), l, T) in zip(blocks, overlaps, traces)
            for u, w, v in [contrasts(n, p, q, l)]]
    for i in (0, 2):
        q, p, r = Q[i], P[i], R[i]
        if q <= max(p, r) or (q + p - r) ** 2 <= 4 * q * p:
            return False
    return supports(Q, P, R)


def signs(target):
    count = 0
    for poly in product(range(-3, 4), repeat=5):
        assert target.nonnegative(poly) == nonnegative(poly), poly
        count += 1
    print('Hermite critical point comparisons on [-3,3]^5:', count)
    count = 0
    eps = F(1, 10 ** 80)
    for f in ([1, 0, -2, 0, 1], [4, 0, -4, 0, 1], [0, 0, 0, 0, 1],
              mul([1, 0, 1], mul([F(2, 3), -1], [F(2, 3), -1]))):
        for delta in (-eps, 0, eps):
            p = [f[0] + delta, *f[1:]]
            assert target.nonnegative(p) == nonnegative(p) == (delta >= 0), p
            count += 1
    print('Touching zeros and perturbations by 10^-80:', count)


def enumerate_counts(target):
    profiles = [
        (0, (0, 0), F(4, 5)),
        (1, (0, 0), F(99, 100)),
        (4, (0, F(1, 3)), F(4, 5)),
        (1, (F(1, 6), F(1, 7)), F(3, 5)),
        (5, (1, 1), F(4, 5)),
        (11, (2, 1), F(9, 10)),
        (F(50, 3), (2, F(1, 2)), F(1, 2)),
    ]
    fixed = yes = unknown = known_better = 0
    for N in range(2, 8):
        for m, k in product(range(1, N), repeat=2):
            lower, upper = max(0, m + k - N), min(k, m)
            assert lower * N < m * k < upper * N
            for s, t in product(range(lower, upper + 1), repeat=2):
                lo = (max(0, s + t - m), max(0, 2 * k - s - t - N + m))
                hi = (min(s, t), k - max(s, t))
                choices = list(product(*(range(a, b + 1) for a, b in zip(lo, hi))))
                for L2, traces, c in profiles:
                    args = (N, m, k, s, t, L2, traces, c)
                    outcomes = {}
                    for overlap in choices:
                        truth = independent(*args, overlap)
                        assert target.assure(*args, overlap) == truth, (args, overlap)
                        fixed += 1
                        yes += truth
                        outcomes[overlap] = truth
                    guaranteed = all(outcomes.values())
                    assert target.assure(*args) == guaranteed, args
                    assert outcomes[lo] == guaranteed, args
                    for x, y in product(choices, repeat=2):
                        if outcomes[x] and x[0] <= y[0] and x[1] <= y[1]:
                            assert outcomes[y], (args, x, y)
                    unknown += 1
                    known_better += any(outcomes.values()) and not guaranteed
    print('Fixed overlap decisions / positive:', fixed, '/', yes)
    print('Unknown overlap decisions / sensitive to overlap:', unknown, '/', known_better)
    print('Every feasible overlap compared. Coordinate monotonicity held on the grid.')


def boundary(target):
    c, eps = F(4, 5), F(1, 10 ** 80)
    args = (5, 2, 2, 1, 1, 625, (2, 6))
    for shared, rest in [(1, [(-2, 0), (1, 0), (1, 0)]),
                         (0, [(F(-1, 2), F(3, 2)), (F(-1, 2), F(-3, 2)), (1, 0)])]:
        rows = [(25, 1), (25, -1)] + rest
        assert all(sum(col) == 0 for col in zip(*rest))
        assert sum(x * x + y * y for x, y in rest) == 6
        center = [F(sum(col), 5) for col in zip(*rows)]
        def centered(i, j):
            return tuple(F(x + y, 2) - b for x, y, b in zip(rows[i], rows[j], center))
        x, y = centered(0, 2), centered(1, 3 - shared)
        assert x == (y[0], -y[1])
        cosine = (x[0] ** 2 - x[1] ** 2) / (x[0] ** 2 + x[1] ** 2)
        assert cosine == (F(4, 5) if shared else F(28, 53))
        print('Five-row witness, overlaps', (0, shared), 'cosine', cosine)
    for c0 in (c - eps, c, c + eps):
        for overlap in ((0, 1), (0, 0)):
            expected = overlap == (0, 1) and c0 <= c
            assert target.assure(*args, c0, overlap) == independent(*args, c0, overlap) == expected
        assert not target.assure(*args, c0)
    # Both nonzero blocks reach collapse together when the sets coincide.
    for L2 in (225 - eps, 225, 225 + eps):
        same = (*args[:5], L2, (2, 6), c, (1, 1))
        assert target.assure(*same) == independent(*same) == (L2 > 225)
    # The one-sided ball simplification when the first group is the first set.
    # Here m=k=2, N=8, t=1, v1=1/8, v2=5/24, b^2=L^2/16.
    for L2 in (100 - eps, 100, 100 + eps):
        ball = (8, 2, 2, 2, 1, L2, (2, F(24, 5)), c, (1, 0))
        assert target.assure(*ball) == independent(*ball) == (L2 >= 100)
    print('Two-block tangency, exact collapse, head-group ball boundary passed.')


def asymmetric(target):
    # Two non-proportional positive definite support forms, unequal quotas.
    group1 = [(-3414, 5337)] * 2 + [(-3774, 5337), (-3678, 5409)]
    group2 = [(1034, 33)] * 2 + [(-638, -231)] + [(-286, 33)] * 5
    rows = group1 + group2
    first, second = {0, 1, 4, 5}, {0, 1, 2, 6}

    def mean(vectors):
        return tuple(F(sum(col), len(vectors)) for col in zip(*vectors))

    def diff(x, y):
        return tuple(a - b for a, b in zip(x, y))

    def norm2(v):
        return sum(x * x for x in v)

    def centered(indices):
        return diff(mean([rows[i] for i in indices]), mean(rows))

    traces = tuple(sum(norm2(diff(v, mean(group))) for v in group)
                   for group in (group1, group2))
    L2 = norm2(diff(mean(group1), mean(group2)))
    assert (traces, L2) == ((105840, 3015320), 41420925)
    x, y = centered(first), centered(second)
    assert (x, y) == ((0, 900), (-1620, 2160))
    c, eps = F(4, 5), F(1, 10 ** 80)
    dot = sum(a * b for a, b in zip(x, y))
    assert dot > 0 and dot * dot == c * c * norm2(x) * norm2(y)
    for offset in (-eps, 0, eps):
        args = (12, 4, 4, 2, 3, L2, traces, c + offset, (2, 0))
        assert target.assure(*args) == independent(*args) == (offset <= 0)
    print('Unequal-quota tangency, centered updates (0,900) and (-1620,2160):', c)


def pooled(target):
    count = 0
    for N, m, k in ((8, 3, 3), (9, 4, 4), (11, 8, 5), (12, 4, 4)):
        lower, upper = max(0, m + k - N), min(k, m)
        for s, t in product(range(lower, upper + 1), repeat=2):
            a, b = F(s, k) - F(m, N), F(t, k) - F(m, N)
            if a * b <= 0:
                continue
            lo = (max(0, s + t - m), max(0, 2 * k - s - t - N + m))
            hi = (min(s, t), k - max(s, t))
            for l1, l2 in product(*(range(i, j + 1) for i, j in zip(lo, hi))):
                p = contrasts(m, s, t, l1)
                r = contrasts(N - m, k - s, k - t, l2)
                u, w, v = [(x + y) / (k * k) for x, y in zip(p, r)]
                for T, c in product((0, F(1, 9), 1, 2), (F(1, 5), F(4, 5), F(19, 20))):
                    A, B = a * a - T * u, b * b - T * v
                    expected = min(A, B) > 0 and A * B >= (c * (a * b - T * w)) ** 2
                    blocks = [(T, u, w, v), (0, 0, 0, 0)]
                    assert target.cone(a * a, a * b, b * b, blocks, c) == expected
                    count += 1
    print('Pooled-trace formula comparisons:', count)


def interface(target):
    args = (8, 4, 2, 2, 2, 4, (F(4, 9), 0))
    assert target.assure(*args) and target.assure(*args, F(4, 5))
    assert F(0.8) > F(4, 5) and not target.assure(*args, 0.8)
    bad = [(*args, 0), (*args, 1), (*args, F(4, 5), (0, 1)),
           (8, 4, 8, 4, 4, 0, (0, 0)), (8, 4, 2, 3, 2, 4, (0, 0)),
           (8, 4, 2, 2, 2, -1, (0, 0)), (8, 4, 2, 2, 2, 4, (0, -1))]
    for case in bad:
        try:
            target.assure(*case)
        except ValueError:
            continue
        raise AssertionError(case)
    print('Invalid inputs rejected:', len(bad), '/ binary 0.8 exceeds rational 4/5')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions are required')
    path = Path(sys.argv[1])
    digest = sha256(path.read_bytes()).hexdigest()
    assert digest == '94a1293ef9f4108167808c0a40caee5e3bef838f2a5831824db63264dc259cf7'
    print('Decision source SHA-256', digest)
    spec = spec_from_file_location('trace_alignment_under_review', path)
    target = module_from_spec(spec)
    spec.loader.exec_module(target)
    signs(target)
    boundary(target)
    asymmetric(target)
    pooled(target)
    interface(target)
    enumerate_counts(target)
