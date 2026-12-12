"""Exhaustive finite-mark checks for finite-marks.md, from the repository root."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import floor, prod
import json

from check import log_two_bounds, root_bounds, scaled_interval, weight_bounds

HEAD_LEVELS = {
    (0, 0): (F(1, 3), F(5, 8), F(1, 80)),
    (0, 1): (F(2, 3), F(7, 9), F(4, 9)),
    (1, 0): (F(7, 9), F(1, 20), F(9, 20)),
    (1, 1): (F(9, 10), F(2, 5), F(2, 3)),
}


def next_requests(transcript):
    if not transcript:
        return ((0, 0),)
    _, first = transcript[0]
    first_hits = dict(first)[0, 0]
    if len(transcript) == 1:
        if not first_hits:
            return ()
        return ((0, 1), (1, 0)) if 0 in first_hits else ((1, 0),)
    if len(transcript) == 2:
        second = dict(transcript[1][1])
        other_hits = second[1, 0]
        requested = []
        if (0, 1) not in second and 1 not in other_hits:
            requested.append((0, 1))
        if 2 not in other_hits:
            requested.append((1, 1))
        return tuple(requested)
    return ()


def dyadic_cap(probability, n):
    cap = F(1, 1 << n.bit_length())
    while cap < probability:
        cap *= 2
    return cap


def stopped_laws():
    m = 8
    n = 3
    rows = range(n)
    iq = {pair: tuple(floor(m * p) for p in probs)
          for pair, probs in HEAD_LEVELS.items()}
    cap = {pair: tuple(floor(m * dyadic_cap(p, n)) for p in probs)
           for pair, probs in HEAD_LEVELS.items()}

    def new_cutoffs(old, requested):
        return tuple(max(old[i], *(cap[pair][i] for pair in requested)) for i in rows)

    def observation(known, additions, requested):
        reports = []
        for pair in requested:
            hits = tuple(i for i in rows if known[i] and known[i] <= iq[pair][i])
            reports.append((pair, hits))
        return tuple(additions), tuple(reports)

    direct = Counter()
    for tape in product(range(1, m + 1), repeat=n):
        transcript = ()
        old = (0,) * n
        while requested := next_requests(transcript):
            new = new_cutoffs(old, requested)
            additions = [i for i in rows if old[i] < tape[i] <= new[i]]
            result = observation(tape, additions, requested)
            transcript += (result,)
            old = new
        direct[transcript] += F(1, m**n)

    progressive = Counter()

    def visit(transcript, old, known, mass):
        requested = next_requests(transcript)
        if not requested:
            progressive[transcript] += mass
            return
        new = new_cutoffs(old, requested)
        options = []
        for i in rows:
            if known[i] or old[i] == new[i]:
                options.append([(known[i], F(1))])
                continue
            survivors = m - old[i]
            choices = [(j, F(1, survivors)) for j in range(old[i] + 1, new[i] + 1)]
            if new[i] != m:
                choices.append((0, F(m - new[i], survivors)))
            options.append(choices)
        for draw in product(*options):
            installed = tuple(j for j, _ in draw)
            additions = [i for i in rows if not known[i] and installed[i]]
            result = observation(installed, additions, requested)
            visit(transcript + (result,), new, installed, mass * prod(p for _, p in draw))

    visit((), (0,) * n, (0,) * n, F(1))
    assert direct == progressive and sum(direct.values()) == 1
    schedules = {tuple(tuple(pair for pair, _ in reports) for _, reports in transcript)
                 for transcript in direct}
    distinct_hits = F(0)
    proposals = F(0)
    for transcript, mass in direct.items():
        added = [row for new, _ in transcript for row in new]
        assert len(added) == len(set(added))
        reached = {row for _, reports in transcript for _, hits in reports for row in hits}
        assert reached.issubset(added)
        proposals += mass * len(added)
        distinct_hits += mass * len(reached)
    assert len(schedules) >= 4 and proposals > distinct_hits
    return {"tapes": m**n, "transcripts": len(direct), "schedules": len(schedules),
            "expected_proposals": str(proposals), "expected_distinct_true_ids": str(distinct_hits)}


def rounded_caps_and_moments():
    checks = 0
    u = F(4, 3)
    for m in (1, 2, 4, 8, 16):
        for n in range(1, m + 1):
            gamma = F(1, 1 << n.bit_length())
            eta = gamma + F(3, m)
            assert n * eta <= 4
            for a in range(66):
                prob = F(a, 65)
                for proposed in {prob, min(1, 3 * prob + gamma), dyadic_cap(prob, n)}:
                    p = F(floor(m * prob), m)
                    c = F(floor(m * proposed), m)
                    assert p <= c <= 3 * p + eta
                    moment = p * u**-7 + (c - p) * u + (1 - c)
                    assert moment <= 1 + eta / 3
                    checks += 1
    return checks


def log_rational(x, bits):
    exponent = x.numerator.bit_length() - x.denominator.bit_length()
    mantissa = x / F(2)**exponent
    if mantissa < 1:
        exponent -= 1
        mantissa *= 2
    assert 1 <= mantissa < 2
    z = (mantissa - 1) / (mantissa + 1)
    total, power, odd = F(0), z, 1
    while True:
        tail = 2 * power / (odd * (1 - z*z))
        if tail <= F(1, 1 << bits):
            break
        total += 2 * power / odd
        power *= z*z
        odd += 2
    base = scaled_interval(log_two_bounds(bits + abs(exponent).bit_length() + 1), exponent)
    return base[0] + total, base[1] + total + tail


def default_comparisons():
    # Compare a fourth power of a bounded exponential against an exact rational.
    # Independently bound the log to place deficits on both sides of the threshold.
    grid = 1 << 101
    checks, max_bits = 0, 0
    for b, mark in ((3, 1), (3, 7), (3, 8), (53, 1), (53, (1 << 53) - 1)):
        m = 1 << b
        mark_log = log_rational(F(mark, m), 155)
        for j in (0, 1, 31, 160):
            alpha4 = F(mark**4, (1 << j) * m**4)
            if alpha4 == 1:
                assert mark == m and j == 0
                for deficit in (F(0), F(1, grid)):
                    lo, hi = weight_bounds(deficit, 150)
                    assert (lo == hi == 1) if deficit == 0 else hi < 1
                    checks += 1
                continue
            shift = scaled_interval(log_two_bounds(155), F(-j, 4))
            tlo, thi = -mark_log[1] - shift[1], -mark_log[0] - shift[0]
            rlo, rhi = root_bounds(155)
            lower, upper = tlo * rlo, thi * rhi
            assert floor(lower * grid) == floor(upper * grid)
            near = floor(lower * grid)
            for num, expected in ((near, True), (near + 1, False)):
                delta = F(num, grid)
                bits = 12
                while True:
                    lo, hi = weight_bounds(delta, bits)
                    if lo**4 > alpha4 or hi**4 < alpha4:
                        assert (lo**4 > alpha4) == expected
                        break
                    bits *= 2
                max_bits = max(max_bits, bits)
                checks += 1
    return {"decisions": checks, "largest_grid_bits": 53,
            "deficit_grid_bits": 101, "largest_exp_precision": max_bits}


def finite_ht():
    weights = (F(1), F(5, 8), F(1, 40), F(3, 4))
    values = (F(1), F(-1), F(1, 2), F(0))
    tau = F(3, 2)
    d = sum(weights)
    o = sum(w*v for w, v in zip(weights, values)) / d
    rms2 = sum(w*v*v for w, v in zip(weights, values)) / d
    pool = range(3)
    rows = range(4)
    tapes = 0
    biases = []
    for m in (4, 8, 16):
        q = tuple(F(floor(m * weights[i]/tau), m) for i in pool)
        losses = [weights[i] - tau*q[i] for i in pool] + [F(0)]
        omega = sum(losses) / d
        assert all(0 <= losses[i] <= min(weights[i], tau/m) for i in rows)
        expect_d = d - sum(losses)
        expect_y = -sum(t * (v - o) for t, v in zip(losses, values))
        assert abs(expect_y)**2 <= omega * d*d * rms2
        esum = ysum = var = centered_var = F(0)
        count = m**len(pool)
        for marks in product(range(1, m + 1), repeat=len(pool)):
            coeff = [tau if F(j, m) <= weights[i]/tau else 0 for i, j in enumerate(marks)]
            coeff.append(weights[-1])
            dhat = sum(coeff)
            y = sum(c * (v - o) for c, v in zip(coeff, values))
            esum += dhat
            ysum += y
            var += (dhat - expect_d)**2
            centered_var += (y - expect_y)**2
        assert esum/count == expect_d and ysum/count == expect_y
        assert var/count <= tau*d and centered_var/count <= tau*d*rms2
        biases.append(str(omega))
        tapes += count
    omega_max = F(33, 16 * (1 << 18))
    zeta = F(1, 1 << 10)
    sqrt_upper = F(1, 350)
    assert sqrt_upper**2 > omega_max and sqrt_upper**2 > F(1, 1 << 17)
    r_sent = ((F(1, 75) + sqrt_upper + zeta + zeta**2)
              / (F(3, 4) - omega_max - zeta**2))
    output_bound = 2 * r_sent + sqrt_upper
    failure_bound = (16 + 75**2) * omega_max
    assert output_bound < F(49, 1000) and failure_bound < F(45, 1000)
    return {"tapes": tapes, "positive_mass_bias_fractions": biases,
            "group_failure_bound": str(failure_bound), "group_failure_upper": "0.045",
            "relative_fp32_error_bound": str(output_bound), "relative_fp32_error_upper": "0.049"}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertion-enabled Python is required")
    print(json.dumps({"stopped_finite_law": stopped_laws(), "cap_moments": rounded_caps_and_moments(),
                      "default_grid_comparisons": default_comparisons(),
                      "biased_ht_moments": finite_ht()}, sort_keys=True, indent=2))
