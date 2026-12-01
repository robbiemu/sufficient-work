#!/usr/bin/env python3
"""Exact independent edge checks of the signed trace interval and Cayley family."""
from fractions import Fraction as F
from itertools import product


def eye(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def dot(a, b):
    return sum((x * y for x, y in zip(a, b, strict=True)), F(0))


def mv(matrix, vector):
    return [dot(row, vector) for row in matrix]


def outer_sum(vectors, weights, ridge):
    n = len(vectors[0])
    return [
        [sum(w * v[i] * v[j] for v, w in zip(vectors, weights, strict=True))
         + ridge * (i == j) for j in range(n)]
        for i in range(n)
    ]


def solve(matrix, rhs):
    rows = [list(row) + [v] for row, v in zip(matrix, rhs, strict=True)]
    for i in range(len(rows)):
        pivot = next(j for j in range(i, len(rows)) if rows[j][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        value = rows[i][i]
        rows[i] = [x / value for x in rows[i]]
        for j in range(len(rows)):
            if j != i:
                value = rows[j][i]
                rows[j] = [x - value * y for x, y in zip(rows[j], rows[i], strict=True)]
    return [row[-1] for row in rows]


def sharp_interval(t, b, lam, beta):
    H = outer_sum([t], [1], lam)
    lower = outer_sum([t], [1], lam + beta)
    high_t = solve(H, t)
    low_t = solve(lower, t)
    high_b = solve(H, b)
    low_b = solve(lower, b)
    u = dot(t, high_b)
    ell = dot(t, low_b)
    radius_sq = (dot(t, high_t) - dot(t, low_t)) * (dot(b, high_b) - dot(b, low_b)) / 4
    return (u + ell) / 2, radius_sq


def evaluate_trace(t, b, lam, directions, weights):
    gram = outer_sum([t, *directions], [F(1), *weights], lam)
    return dot(t, solve(gram, b))


def trace_cases():
    checked = 0
    beta, lam = F(2), F(3)
    for dim in (2, 3):
        t = [F(2), *([F(0)] * (dim - 1))]
        x = [F(1), *([F(0)] * (dim - 1))]
        z = [F(0), F(1), *([F(0)] * (dim - 2))]
        dirs = [list(map(F, row)) for row in product((-1, 0, 1), repeat=dim) if any(row)]
        for b in [t, [-v for v in t], z, [F(0)] * dim, [t[i] + z[i] for i in range(dim)]]:
            center, radius_sq = sharp_interval(t, b, lam, beta)
            for first, second in product(dirs, repeat=2):
                # Each of the two future terms has an individually fixed squared norm.
                weights = [F(1, 3) / dot(first, first), F(5, 3) / dot(second, second)]
                actual = evaluate_trace(t, b, lam, [first, second], weights)
                assert (actual - center) ** 2 <= radius_sq
                checked += 1
        center, radius_sq = sharp_interval(t, t, lam, beta)
        ends = [evaluate_trace(t, t, lam, [d], [beta]) for d in (x, z)]
        assert ends[0] < center < ends[1]
        assert all((v - center) ** 2 == radius_sq for v in ends)

    t, b = [F(2), F(0)], [F(8, 5), F(1)]
    center, radius_sq = sharp_interval(t, b, lam, beta)
    radius = F(26, 315)
    assert radius ** 2 == radius_sq
    eigen_locations = []
    for endpoint in (center - radius, center + radius):
        # Compute the rank-one completion direction from the generalized Rayleigh
        # equation in the original sample basis. No square root of U-L is used.
        U = outer_sum([t], [1], lam)
        Ut, Ub = solve(U, t), solve(U, b)
        multiplier = dot(t, Ub) - endpoint
        norm = [(1 + beta / (lam + dot(t, t))), 1 + beta / lam]
        pencil = [
            [beta * (Ut[i] * Ub[j] + Ub[i] * Ut[j]) / 2
             - multiplier * norm[i] * (i == j) for j in range(2)]
            for i in range(2)
        ]
        first = next(row for row in pencil if any(row))
        direction = [-first[1], first[0]]
        assert mv(pencil, direction) == [0, 0]
        action = evaluate_trace(t, b, lam, [direction], [beta / dot(direction, direction)])
        assert action == endpoint
        eigen_locations.append(action)
    one = evaluate_trace([F(2)], [F(1)], lam, [[F(1)], [F(1)]], [F(1, 3), F(5, 3)])
    assert one == F(2, 9)
    zero, zero_radius = sharp_interval([F(0), F(0)], b, lam, beta)
    assert zero == zero_radius == 0
    no_future, no_future_radius = sharp_interval(t, b, lam, F(0))
    assert no_future == F(16, 35) and no_future_radius == 0
    return checked, eigen_locations


def cayley_cols(n, signs):
    A = [[F(0) for _ in range(n)] for _ in range(n)]
    for sign, (i, j) in zip(signs, ((i, j) for i in range(n) for j in range(i + 1, n)),
                            strict=True):
        A[i][j] = F(sign, 4 * n)
        A[j][i] = -A[i][j]
    unit = eye(n)
    plus = [[u + a for u, a in zip(row, diff, strict=True)] for row, diff in zip(unit, A, strict=True)]
    minus = [[u - a for u, a in zip(row, diff, strict=True)] for row, diff in zip(unit, A, strict=True)]
    # Independent implementation solves (I-eA)Q=I+eA in column orientation.
    return [solve(minus, col) for col in zip(*plus, strict=True)]


def integer_code(value):
    return max(-3, min(3, round(value)))


def sample_path(cols, weights, lam):
    residual = [F(0)] * len(cols[0])
    codes, conditionals = [], []
    for j, column in enumerate(cols):
        suffix = cols[j:]
        system = outer_sum(suffix, [F(1)] * len(suffix), lam)
        value = weights[j] - dot(column, solve(system, residual))
        q = integer_code(value)
        residual = [r + (q - weights[j]) * x for r, x in zip(residual, column, strict=True)]
        codes.append(q)
        conditionals.append(value)
    return codes, conditionals


def cayley_cases():
    paths = adversarial_codes = 0
    for n in (2, 3, 4):
        bits = n * (n - 1) // 2
        for signs in product((-1, 1), repeat=bits):
            Q = cayley_cols(n, signs)
            cols = [*Q, *eye(n), [F(0)] * n]
            assert outer_sum(cols, [F(1)] * len(cols), F(0)) == [[2 * x for x in v] for v in eye(n)]
            decoded = []
            for lam in (F(1, 17), F(1), F(4)):
                eta = min(F(1, 4), lam / 4)
                decoded.clear()
                for row in range(n):
                    w = [eta * (j == row) for j in range(n)] + [F(1, 2)] * n + [F(3)]
                    codes, values = sample_path(cols, w, lam)
                    assert codes[:n] == [0] * n
                    for j in range(n):
                        assert values[n+j] == F(1, 2) + eta * Q[row][j] / (lam + 1)
                        target = F(1, 2) + eta * Q[row][j]
                        gap = abs(Q[row][j])
                        if j > row:
                            assert gap >= F(1, 3 * n)
                            decoded.append(1 if codes[n+j] else -1)
                        for alternative in range(-3, 4):
                            difference = (alternative - target)**2 - (codes[n+j] - target)**2
                            assert difference >= 0
                            if (alternative >= 1) != (codes[n+j] >= 1):
                                assert difference >= 2 * eta * gap
                            adversarial_codes += 1
                    paths += 1
                assert decoded == [-sign for sign in signs]

    # If a decoder can alter the prefix, crossing a tail code need not increase loss.
    Q = cayley_cols(2, (1,))
    assert Q[0] == [F(63, 65), F(-16, 65)]
    w = [F(1, 4), F(0), F(1, 2), F(1, 2), F(3)]
    cols = [*Q, *eye(2), [F(0), F(0)]]
    exact, _ = sample_path(cols, w, F(1))
    alternative = [1, 0, 0, 1, 3]
    assert exact == [0, 0, 1, 0, 3]

    def loss(codes):
        residual = mv(list(zip(*cols, strict=True)), [q - z for q, z in zip(codes, w, strict=True)])
        return dot(residual, residual)

    assert loss(alternative) < loss(exact)
    return paths, adversarial_codes, loss(exact), loss(alternative)


if __name__ == "__main__":
    count, endpoints = trace_cases()
    paths, alternatives, reference, changed_prefix = cayley_cases()
    print(f"{count} exact fixed-length two-term trace completions; noncollinear endpoints {endpoints}")
    print(f"{paths} independent sample-space Cayley paths, {alternatives} integer alternatives")
    print(f"changed-prefix counterexample: loss {reference} drops to {changed_prefix}")
