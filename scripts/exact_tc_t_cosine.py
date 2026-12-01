"""Rational replay of the cosine screening formulas. Uses only the standard library."""

import itertools
import json
import random
from fractions import Fraction as Q
from math import isqrt

from centered_bounds import all_set_bounds, supports


def dot(x, y):
    assert len(x) == len(y)
    return sum((a * b for a, b in zip(x, y)), Q(0))


def norm2(x):
    return dot(x, x)


def scale(factor, x):
    return tuple(factor * a for a in x)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def outer(u, v):
    return tuple(scale(a, v) for a in u)


def flat(matrix):
    return tuple(a for row in matrix for a in row)


def matvec(matrix, vector):
    return tuple(dot(row, vector) for row in matrix)


def signed_square(x, d2):
    assert d2 > 0
    return x * abs(x) / d2


def rational_sqrt(x):
    x = Q(x)
    if x < 0:
        raise ValueError("Negative radicand")
    a = isqrt(x.numerator)
    b = isqrt(x.denominator)
    assert Q(a * a, b * b) == x, "Replay clipping fixtures use rational breakpoints"
    return Q(a, b)


def solve_consistent(matrix, target):
    """One rational solution of a consistent, possibly singular system."""
    rows = [[Q(a) for a in row] + [Q(b)] for row, b in zip(matrix, target)]
    width = len(matrix[0]) if rows else 0
    pivot_cols = []
    for col in range(width):
        rank = len(pivot_cols)
        pivot = next((i for i in range(rank, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[pivot], rows[rank] = rows[rank], rows[pivot]
        rows[rank] = list(scale(1 / rows[rank][col], rows[rank]))
        for i in range(len(rows)):
            if i != rank:
                rows[i] = list(add(rows[i], scale(-rows[i][col], rows[rank])))
        pivot_cols.append(col)
    assert all(not row[-1] for row in rows[len(pivot_cols):])
    solution = [Q(0)] * width
    for position, col in enumerate(pivot_cols):
        solution[col] = rows[position][-1]
    assert matvec(matrix, solution) == tuple(target)
    return tuple(solution)


def row_span_projection(rows, mean_row):
    """Exact projection via a Gram solve and independently via orthogonalization."""
    if not rows:
        return scale(0, mean_row), Q(0)
    gram = tuple(matvec(rows, row) for row in rows)
    injection = matvec(rows, mean_row)
    weights = solve_consistent(gram, injection)
    projector = tuple(dot(weights, col) for col in zip(*rows))
    basis = []
    for row in rows:
        vector = tuple(row)
        for u in basis:
            vector = add(vector, scale(-dot(vector, u) / norm2(u), u))
        if norm2(vector):
            basis.append(vector)
    basis_energy = sum((dot(mean_row, u) ** 2 / norm2(u) for u in basis), Q(0))
    energy = dot(injection, weights)
    assert energy == basis_energy == norm2(projector) == dot(projector, mean_row)
    return projector, energy


def token_projection_replay():
    rng = random.Random(8675309)
    tokens = ((Q(1), Q(0), Q(1)), (Q(2), Q(0), Q(2)),
              (Q(0), Q(1), Q(1)), (Q(1), Q(1), Q(2)))
    mean = ((Q(1), Q(2), Q(3)), (Q(-2), Q(1), Q(0)), (Q(2), Q(0), Q(1)))
    masks = ((0, 1), (1, 2, 3), ())
    projected = []
    energies = []
    for row, active in zip(mean, masks):
        p, energy = row_span_projection(tuple(tokens[i] for i in active), row)
        projected.append(p)
        energies.append(energy)
    beta2 = sum(energies, Q(0))
    assert beta2 == Q(38, 3) and beta2 < norm2(flat(mean))
    for _ in range(256):
        gradient = []
        for active in masks:
            coefs = [Q(rng.randrange(-3, 4)) for _ in active]
            gradient.append(tuple(sum((a * tokens[i][j] for a, i in zip(coefs, active)), Q(0))
                                  for j in range(len(tokens[0]))))
        r = dot(flat(gradient), flat(mean))
        assert r == dot(flat(gradient), flat(projected))
        assert r * r <= norm2(flat(gradient)) * beta2
    # A multiple of the projected mean attains the Cauchy floor for either sign.
    for r in map(Q, (-5, 0, 7)):
        minimizer = scale(r / beta2, flat(projected))
        assert dot(minimizer, flat(mean)) == r
        assert norm2(minimizer) == r * r / beta2
    return {"draws": 256, "row_projection_energies": energies, "beta_squared": beta2}


def get_one_sided(scores, floors, norms, k):
    """Solve top-k with a full-norm oracle and one-sided magnitude bounds."""
    n = len(scores)
    if k == n:
        return set(range(n)), set()
    pos = [i for i, q in enumerate(scores) if q > 0]
    zero = [i for i, q in enumerate(scores) if not q]
    neg = [i for i, q in enumerate(scores) if q < 0]
    if len(pos) <= k <= len(pos) + len(zero):
        return set(pos + zero[:k - len(pos)]), set()
    if k < len(pos):
        pool, count, priority = pos, k, -1
    else:
        pool, count, priority = neg, n - k, 1
    upper = {i: (scores[i] ** 2 / floors[i], priority * i) for i in pool}
    true = {i: (scores[i] ** 2 / norms[i], priority * i) for i in pool}
    queried = []
    for i in sorted(pool, key=upper.__getitem__, reverse=True):
        if len(queried) >= count:
            kth = sorted((true[j] for j in queried), reverse=True)[count - 1]
            if upper[i] < kth:
                break
        queried.append(i)
    winning = set(sorted(queried, key=true.__getitem__, reverse=True)[:count])
    theta = min(true[i] for i in winning)
    assert set(queried) == {i for i in pool if upper[i] >= theta}
    if priority == 1:
        winning = set(range(n)) - winning
    return winning, set(queried)


def signed_query_replay():
    rng = random.Random(1701)
    instances = 0
    for n in range(2, 12):
        for _ in range(60):
            q = [Q(rng.randrange(-2, 3)) for _ in range(n)]
            floor = [Q(rng.randrange(1, 4)) for _ in range(n)]
            norm = [f + rng.randrange(4) for f in floor]
            keys = [(signed_square(a, v), -i) for i, (a, v) in enumerate(zip(q, norm))]
            for k in range(1, n):
                answer, _ = get_one_sided(q, floor, norm, k)
                assert answer == set(sorted(range(n), key=keys.__getitem__, reverse=True)[:k])
                instances += 1
    # Positive always beats zero and zero always beats negative under unbounded norms.
    assert get_one_sided([Q(1), Q(0), Q(-1)], [Q(1)] * 3, [Q(10**12)] * 3, 2)[1] == set()
    assert get_one_sided([Q(1), Q(0), Q(-1)], [Q(1)] * 3, [Q(10**12)] * 3, 3) == (
        {0, 1, 2}, set()
    )
    return {"cases": instances}


def finite_certificate_replay():
    rng = random.Random(5040)
    cases = 0
    names = range(6)
    subsets = [set(s) for length in range(7) for s in itertools.combinations(names, length)]
    for _ in range(100):
        lo = [(rng.randrange(-2, 3), -i) for i in names]
        hi = [(l + rng.randrange(4), priority) for l, priority in lo]
        true = [(rng.randrange(l, u + 1), p) for (l, p), (u, _) in zip(lo, hi)]
        order = sorted(names, key=true.__getitem__, reverse=True)
        for k in range(1, len(order)):
            top, out = order[:k], order[k:]
            forced = {i for i in top if lo[i] < true[out[0]]}
            forced.update(j for j in out if hi[j] > true[top[-1]])
            edges = [(i, j) for i in top for j in out if i not in forced
                     and j not in forced and lo[i] < hi[j]]
            # Compare every certificate, not just the cardinality of an optimum.
            for probes in subsets:
                direct = all((true[i] if i in probes else lo[i]) >
                             (true[j] if j in probes else hi[j]) for i in top for j in out)
                cover = forced <= probes and all(i in probes or j in probes for i, j in edges)
                assert direct == cover
                cases += 1
    return {"transcripts": cases}


def upper_envelope(a, h2, beta, cap, epsilon=Q(0)):
    """Maximum using signed squared scores, with an endpoint flag and a witness radius."""
    if not h2:
        assert a == 0
        if cap == 0:
            return Q(0), True, Q(0)
        if not epsilon:
            return beta * beta, True, Q(1) if cap is None else cap
        radius = epsilon if cap is None else min(epsilon, cap)
        return (beta * radius / epsilon) ** 2, True, radius
    threshold = rational_sqrt(epsilon * epsilon - h2) if epsilon * epsilon > h2 else Q(0)

    def evaluate(r):
        return signed_square(a + beta * r, max(h2 + r * r, epsilon * epsilon))

    if cap is not None and cap <= threshold:
        return evaluate(cap), True, cap
    if a > 0:
        radius = max(threshold, beta * h2 / a)
        if cap is not None:
            radius = min(cap, radius)
        return evaluate(radius), True, radius
    if cap is not None:
        return evaluate(cap), True, cap
    if not a and not beta:
        return Q(0), True, threshold
    return beta * beta, False, None


def joint_envelope_replay():
    cases = 0
    for a, h, beta, cap in itertools.product(map(Q, range(-3, 4)), map(Q, range(1, 4)),
                                              map(Q, range(4)), (Q(0), Q(1, 2), Q(1), Q(4), None)):
        for epsilon in (Q(0), h, h * Q(5, 3)):
            upper, closed, winner = upper_envelope(a, h * h, beta, cap, epsilon)
            bound = 60 if cap is None else cap
            radii = [Q(i, 48) * bound for i in range(49)]
            if winner is not None:
                radii.append(winner)
            for r in radii:
                squared = signed_square(a + beta * r, max(h * h + r * r, epsilon * epsilon))
                assert squared <= upper if closed else squared < upper
            if winner is not None:
                assert signed_square(a + beta * winner, max(h * h + winner * winner,
                                                             epsilon * epsilon)) == upper
            cases += 1
    assert upper_envelope(Q(1), Q(1), Q(1), Q(2)) == (Q(2), True, Q(1))
    assert upper_envelope(Q(1), Q(1), Q(1), Q(3), Q(5, 3)) == (Q(49, 25), True, Q(4, 3))
    assert upper_envelope(Q(0), Q(0), Q(3), Q(2), Q(4)) == (Q(9, 4), True, Q(2))
    assert upper_envelope(Q(0), Q(0), Q(2), Q(2)) == (Q(4), True, Q(2))
    assert upper_envelope(0, 0, 1, 0) == (Q(0), True, Q(0))
    assert upper_envelope(Q(0), Q(1), Q(3), None) == (Q(9), False, None)
    assert upper_envelope(Q(0), Q(1), Q(0), None) == (Q(0), True, Q(0))
    assert upper_envelope(Q(-4), Q(1), Q(0), None) == (Q(0), False, None)
    # m_R=(1,2), m_U=1. Exact winner score^2=4, independent bound^2=9 and
    # global Cauchy bound^2=6, whereas joint upper is 2.
    assert Q(2) < Q(4) < min(Q(9), Q(6))
    return {"signed_finite_unbounded_clipped_cases": cases,
            "outside_upper_sq": Q(2), "exact_winner_sq": Q(4),
            "independent_global_clamped_upper_sq": Q(6)}


def box_envelope(a, h2, betas, caps):
    """Signed squared supremum for finite per-block caps and h>0."""
    max_numerator = a + dot(betas, caps)
    if max_numerator <= 0:
        return signed_square(max_numerator, h2 + norm2(caps)), tuple(caps)
    breaks = sorted({Q(0)} | {r / b for b, r in zip(betas, caps) if b})
    candidates = set(breaks)
    for lower, upper in zip(breaks, breaks[1:]):
        point = (lower + upper) / 2
        saturated = [i for i, (b, r) in enumerate(zip(betas, caps)) if b and r / b <= point]
        fixed_dot = a + sum((betas[i] * caps[i] for i in saturated), Q(0))
        fixed_norm = h2 + sum((caps[i] * caps[i] for i in saturated), Q(0))
        if fixed_dot > 0 and lower <= fixed_norm / fixed_dot <= upper:
            candidates.add(fixed_norm / fixed_dot)
    best = None
    for point in candidates:
        radii = tuple(min(c, point * b) for b, c in zip(betas, caps))
        value = signed_square(a + dot(betas, radii), h2 + norm2(radii))
        if best is None or value > best[0]:
            best = value, radii
    return best


def box_envelope_replay():
    rng = random.Random(1103)
    cases = 0
    for _ in range(250):
        a, h2 = Q(rng.randrange(-15, 6)), Q(rng.randrange(1, 7))
        betas = tuple(Q(rng.randrange(4)) for _ in range(3))
        caps = tuple(Q(rng.randrange(5)) for _ in range(3))
        best, radii = box_envelope(a, h2, betas, caps)
        assert best == signed_square(a + dot(betas, radii), h2 + norm2(radii))
        for fractions in itertools.product((Q(0), Q(1, 3), Q(1)), repeat=3):
            trial = tuple(c * f for c, f in zip(caps, fractions))
            assert best >= signed_square(a + dot(betas, trial), h2 + norm2(trial))
        cases += 1
    return {"three_block_cases": cases}


def logistic_rows(hidden, readout, inputs):
    """Binary label 1 with logit log(2), so the loss derivative is exactly -1/3."""
    rows = []
    for x in inputs:
        pre = matvec(hidden, x)
        assert all(v != 0 for v in pre)
        h = tuple(max(z, Q(0)) for z in pre)
        gate = tuple(z > 0 for z in pre)
        delta = Q(-1, 3)
        head = scale(delta, (*h, Q(1)))
        cotangent = tuple(delta * w * active for w, active in zip(readout, gate))
        body = outer(cotangent, (*x, Q(1)))
        rows.append((tuple(x), pre, gate, h, head, body))
    return rows


def observations(row, validation):
    x, pre, gate, h, head, body = row
    _, _, _, _, mean_head, mean_body = validation
    aug = (*x, Q(1))
    injection = tuple(z * flag for z, flag in zip(matvec(mean_body, aug), gate))
    projected = norm2(injection) / norm2(aug)
    q_head, residual = dot(head, mean_head), dot(flat(body), flat(mean_body))
    return {"pre": pre, "activation": h, "head": head, "injection": injection,
            "projected_beta2": projected, "head_dot": q_head, "residual": residual,
            "q": q_head + residual, "head_norm2": norm2(head)}


def norm_obstruction():
    common = (1, 2, 1)
    left = (-1, 1, -1)
    right = (-1, -1, 2)
    hidden = (common, common, left, left, right, right)
    inputs = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    data = []
    for t, s in ((0, 3), (3, 0)):
        readout = (1, -1, t, -t, s, -s)
        rows = logistic_rows(hidden, readout, inputs)
        assert all(dot(readout, row[3]) == 0 for row in rows)
        assert norm2(readout) == 20
        public = [observations(row, rows[0]) for row in rows]
        scales = [Q(9) * (norm2(r[4]) + norm2(flat(r[5]))) for r in rows]
        p = public[1:]
        assert [9 * row["q"] for row in p] == [7, 5]
        assert [9 * row["head_dot"] for row in p] == [5, 3]
        assert [9 * row["head_norm2"] for row in p] == [11, 11]
        assert [9 * row["residual"] for row in p] == [2, 2]
        assert [9 * row["projected_beta2"] for row in p] == [1, 1]
        assert scales == [7, 15 + 4 * t * t, 15 + 4 * s * s]
        cos2 = [(9 * row["q"]) ** 2 / (scales[0] * n) for row, n in zip(p, scales[1:])]
        data.append((public, rows[0][4:], scales[1:], cos2))
    assert data[0][:2] == data[1][:2]
    assert data[0][3][0] > data[0][3][1] and data[1][3][0] < data[1][3][1]
    return {"head_dot_scaled": [5, 3], "jvp_dot_scaled": [7, 5],
            "norm_sq_scaled": [x[2] for x in data], "cosine_squared": [x[3] for x in data]}


def projection_separation():
    hidden = ((1, 0, 0), (1, 0, 0))
    readout = (1, 1)
    n, k = 17, 4
    magnitudes = [1] * k + list(range(2, n - k + 2))
    inputs = [(1, 0, 0)] + [(1, t, t) for t in magnitudes]
    rows = logistic_rows(hidden, readout, inputs)
    assert all(dot(readout, row[3]) == 2 for row in rows)
    mean = rows[0]
    q, raw, projected, exact = [], [], [], []
    for t, row in zip(magnitudes, rows[1:]):
        obs = observations(row, mean)
        q.append(9 * obs["q"])
        h2, r = 9 * obs["head_norm2"], 9 * obs["residual"]
        plain_beta2 = 9 * norm2(flat(mean[5]))
        proj_beta2 = 9 * obs["projected_beta2"]
        raw.append(h2 + r * r / plain_beta2)
        projected.append(h2 + r * r / proj_beta2)
        exact.append(9 * (norm2(row[4]) + norm2(flat(row[5]))))
        assert q[-1] == 7 and h2 == 3 and r == 4 and raw[-1] == 7
        assert proj_beta2 == Q(4, 1 + t * t)
        assert projected[-1] == exact[-1] == 7 + 4 * t * t
    ranking_raw, calls_raw = get_one_sided(q, raw, exact, k)
    ranking_projected, calls_projected = get_one_sided(q, projected, exact, k)
    assert ranking_raw == ranking_projected == set(range(k))
    assert len(calls_raw) == n and len(calls_projected) == k
    return {"n": n, "k": k, "raw_queries": len(calls_raw),
            "projected_queries": len(calls_projected), "projected_and_ceiling_queries": 0,
            "inside_cosine_sq": Q(7, 11), "best_outside_cosine_sq": Q(7, 23)}


def centered_vector(vectors, chosen):
    n, k = len(vectors), len(chosen)
    return tuple(sum((v[j] for i, v in enumerate(vectors) if i in chosen), Q(0)) / k -
                 sum((v[j] for v in vectors), Q(0)) / n for j in range(len(vectors[0])))


def fixed_centered_replay():
    rng = random.Random(99991)
    directions = ((Q(1), Q(0)), (Q(0), Q(-1)), (Q(3, 5), Q(4, 5)), (Q(-4, 5), Q(3, 5)))
    samples, attained = 0, 0
    for n in range(2, 9):
        for _ in range(32):
            k = rng.randrange(1, n)
            p = [tuple(Q(rng.randrange(-6, 7)) for _ in range(2)) for _ in range(n)]
            radii = [Q(rng.randrange(4)) for _ in range(n)]
            names = set(range(n))
            selected = set(rng.sample(sorted(names), k))
            full = set(rng.sample(sorted(names), k))
            common, missing, joining, outside = (selected & full, selected - full, full - selected,
                                                 names - selected - full)
            rm, rp = (sum((radii[i] for i in ids), Q(0)) for ids in (missing, joining))
            t, v = Q(1, 2 * k), Q(1, n)
            c, u = t - v, 2 * t - v
            cap = u * sum((radii[i] for i in common), Q(0)) + v * sum((radii[i] for i in outside), Q(0))
            ps, pf = (centered_vector(p, ids) for ids in (selected, full))
            star_a = norm2(scale(Q(1, 2), add(ps, pf))) + max(0, abs(c * (rm - rp)) - cap) ** 2
            star_b = norm2(scale(Q(1, 2), add(ps, scale(-1, pf)))) + (t * (rm + rp)) ** 2
            dot_min = star_a - star_b
            w = max(-cap, min(cap, -c * (rm - rp)))
            w_fraction = w / cap if cap else Q(0)
            extremizer = [(radii[i] * (1 if i in missing else -1 if i in joining else
                           w_fraction if i in common else -w_fraction), Q(0)) for i in range(n)]
            for iteration in range(13):
                z = extremizer if iteration == 0 else [
                    scale(r * Q(rng.randrange(5), 4), rng.choice(directions)) for r in radii]
                g = [(*known, *unknown) for known, unknown in zip(p, z)]
                ds, df = (centered_vector(g, ids) for ids in (selected, full))
                product = dot(ds, df)
                assert product >= dot_min
                if not iteration:
                    assert product == dot_min
                    attained += 1
                if dot_min > 0:
                    assert product ** 2 / (norm2(ds) * norm2(df)) >= (dot_min / (star_a + star_b)) ** 2
                samples += 1
    return {"exact_extremizers": attained, "fixed_set_cases_checked": samples}


def centered_sweep_replay():
    rng = random.Random(67013)
    scalar_support_cases = 0
    for n in range(2, 9):
        for _ in range(15):
            lo = [Q(rng.randrange(-3, 4)) for _ in range(n)]
            hi = [a + Q(rng.randrange(4)) for a in lo]
            weights = [[Q(rng.randrange(-4, 5)) for _ in range(n)] for _ in range(3)]
            k = rng.randrange(1, n)
            names = set(range(n))
            exposed = set()
            for theta, optima in supports(lo, hi, k, weights):
                forced = {i for i in names if (lo[i], -i) >= theta}
                eligible = {i for i in names if (hi[i], -i) >= theta}
                options = [tuple(sorted((*forced, *s))) for s in
                           itertools.combinations(eligible - forced, k - len(forced))]
                assert options
                for objective, value in zip(weights, optima):
                    assert max(sum(objective[i] for i in option) for option in options) == value
                    scalar_support_cases += 1
                exposed.update(options)
            direct = {f for f in itertools.combinations(sorted(names), k)
                      if all((hi[i], -i) > (lo[j], -j) for i in f for j in names - set(f))}
            assert exposed == direct
    lo, hi = [Q(4, 5), Q(4, 5), Q(-1)], [Q(1), Q(1), Q(-16, 916)]
    p = (Q(2), Q(2), Q(-4))
    checked = all_set_bounds(lo, hi, {0}, Q(4), [2 * x for x in p], [Q(1), Q(1), Q(30)],
                             [abs(x - 2) for x in p])
    assert checked[:2] == (Q(3), Q(3, 5))

    # These two admissible updates are orthogonal despite their large integer coordinates.
    x = 2**53 + 1
    boundary = all_set_bounds([0, 1, -1], [0, 1, 0], {0}, x*x,
                              [x*x, x*x, -2*x*x], [x, x, 0], [0, 0, 3*x])
    assert isinstance(boundary[0], Q) and boundary == (0, -1, 1)
    return {"threshold_objective_checks": scalar_support_cases, "three_row_dot_lower": checked[0],
            "three_row_cosine_lower": checked[1], "separate_centered_cauchy_dot_lower": -117,
            "orthogonal_integer_dot_lower": boundary[0]}


def strict_centered_witness():
    direction = (Q(1), Q(-1, 12), Q(0))
    projection = ((Q(10), Q(3), Q(0)), (Q(10), Q(-3), Q(0)), (Q(-20), Q(0), Q(0)))
    radii = (Q(4), Q(4), Q(30))
    numerators = [dot(row, direction) for row in projection]
    assert numerators == [Q(39, 4), Q(41, 4), Q(-20)]
    head_order = sorted(range(3), key=lambda i: (signed_square(projection[i][0], projection[i][0] ** 2),
                                                 -i), reverse=True)
    assert head_order[:1] == [0]
    actual = []
    for residual in ((Q(4), Q(-4), Q(0)), (Q(0), Q(4), Q(0))):
        gradients = [add(p, (0, 0, z)) for p, z in zip(projection, residual)]
        assert [dot(row, direction) for row in gradients] == numerators
        scores = [signed_square(q, norm2(row)) for q, row in zip(numerators, gradients)]
        winner = max(range(3), key=scores.__getitem__)
        assert scores.count(scores[winner]) == 1
        ds, df = (centered_vector(gradients, {i}) for i in (head_order[0], winner))
        product = dot(ds, df)
        actual.append((winner + 1, scores[:2], product, product ** 2 / (norm2(ds) * norm2(df))))
    assert actual[0] == (2, [Q(1521, 2000), Q(1681, 2000)], Q(75), Q(9, 25))
    assert actual[1][0] == 1 and actual[1][1] == [Q(1521, 1744), Q(1681, 2000)]
    endpoints = [sorted((signed_square(q, norm2(p)), signed_square(q, norm2(p) + r * r)))
                 for p, r, q in zip(projection, radii, numerators)]
    e = [dot(projection[0], p) for p in projection]
    # Row 3 cannot qualify. A rational ceiling suffices for its distance sqrt(909).
    distances = [Q(0), Q(6), Q(31)]
    assert all(d * d >= norm2(add(p, scale(-1, projection[0]))) for d, p in zip(distances, projection))
    lower, upper = zip(*endpoints)
    bound = all_set_bounds(lower, upper, {0}, norm2(projection[0]), e, radii, distances)
    assert bound[:2] == (Q(75), Q(3, 5))
    return {"head_winner": head_order[0] + 1, "strict_full_winners": [x[0] for x in actual],
            "first_completion_centered_dot": actual[0][2], "all_sets_cosine_lower": bound[1],
            "matched_attaining_cosine_squared": actual[0][3],
            "separate_centered_cauchy_dot_lower": e[1] - 14 ** 2}


if __name__ == "__main__":
    results = {"joint_envelope": joint_envelope_replay(), "block_caps": box_envelope_replay(),
               "token_projector": token_projection_replay(), "obstruction": norm_obstruction(),
               "separation": projection_separation(), "signed_queries": signed_query_replay(),
               "finite_optimal_certificates": finite_certificate_replay(),
               "centered_alignment": fixed_centered_replay(),
               "all_possible_top_sets": centered_sweep_replay(),
               "strict_centered_obstruction": strict_centered_witness()}
    print(json.dumps(results, indent=2, default=str))
