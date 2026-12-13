"""Independent exact fixtures for the rational and finite-mark review."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, groupby, product
from math import ceil, floor, isqrt, prod
from pathlib import Path
import json
import sys


def face_checks():
    # Prescribing h at four affine-independent vertices gives all affine queries.
    # Interior barycentric coordinates are strictly positive on the chosen face.
    cases = Counter()
    for values in product((-1, 0, 1), repeat=4):
        for size in range(1, 5):
            for face in combinations(range(4), size):
                val = [values[j] for j in face]
                neg, pos = min(val) < 0, max(val) > 0
                if neg and pos:
                    weights = [F(1, val.count(x)) for x in val]
                    assert all(w > 0 for w in weights)
                    assert sum(w*x for w, x in zip(weights, val)) == 0
                    # An interior zero really can have a negative and positive neighbor.
                    for replacement in (F(1, 2), F(2)):
                        changed = [w*replacement if x > 0 else w for w, x in zip(weights, val)]
                        actual = sum(w*x for w, x in zip(changed, val))
                        assert (actual > 0) == (replacement > 1)
                    cases["split"] += 1
                elif neg:
                    assert all(x <= 0 for x in val) and any(x < 0 for x in val)
                    cases["reject_with_zero_in_closure" if 0 in val else "reject"] += 1
                else:
                    assert all(x >= 0 for x in val)
                    cases["whole_face_in_cut_plane" if not pos else "accept"] += 1
    return dict(cases)


def max_check():
    # Two consecutive continued-fraction convergents, encoded with different scale
    # factors, plus a signed rational offset and a duplicate maximum.
    prev, curr = 0, 1
    for _ in range(182):
        prev, curr = curr, prev + curr
    neighbors = sorted((F(prev, curr), F(curr, prev + curr)))
    assert neighbors[1] - neighbors[0] == F(1, curr * (prev + curr))
    raw = [((s*x.numerator, s*x.denominator), (-j, 17*j))
           for s, x, j in ((1, neighbors[1], 1), (37, neighbors[0], 2),
                           (11, neighbors[1], 5), (19, F(-23, 41), 3))]
    q = (F(3, 67), F(7, 2**83 + 1))
    dots = [sum(v * F(*c) for v, c in zip(q, row)) for row in raw]
    b = max(abs(a).bit_length() for row in raw for c in row for a in c)
    b += max(abs(a).bit_length() for v in q for a in v.as_integer_ratio())
    d = len(q)
    exp = b + (d-1).bit_length() + 1
    low, high = F(-(1 << exp)), F(1 << exp)
    calls = exp + 2 + 2*d*b

    def eligible(row, t):
        # A homogeneous integer comparison per row, independent of Fraction dot().
        (u, v), (z, s) = row
        (a, b0), (c, d0) = (v.as_integer_ratio() for v in q)
        k, l = t.as_integer_ratio()
        return (a*u*d0*s + c*z*b0*v)*l >= k*b0*d0*v*s

    for _ in range(calls):
        t = (low+high)/2
        if any(eligible(row, t) for row in raw):
            low = t
        else:
            high = t
    winners = [i for i, row in enumerate(raw) if eligible(row, low)]
    assert high-low == F(1, 2**(2*d*b+1))
    assert winners == [i for i, value in enumerate(dots) if value == max(dots)] == [0, 2]
    assert all(eligible(row, max(dots)) == (i in winners) for i, row in enumerate(raw))
    return {"dimension": d, "binary_count_queries": calls, "maximizing_ids": winners,
            "runner_up_gap_denominator_bits": (dots[0]-dots[1]).denominator.bit_length()}


@cache
def weight(deficit):
    """Rational outward bounds from e^(x/16)'s positive series and reciprocation."""
    if deficit == 0:
        return F(1), F(1)
    unit = 1 << 85
    root = isqrt(128*unit**2)
    lo, hi = F(deficit*unit, 16*(root+1)), F(deficit*unit, 16*root)
    assert 0 < lo <= hi < 1

    def partial(y):
        term = total = F(1)
        for j in range(1, 31):
            term *= y/j
            total += term
        return total, term*y/31

    lo_sum, _ = partial(lo)
    hi_sum, first_omitted = partial(hi)
    grid = 1 << 70
    lower = F(floor(grid/(hi_sum + 2*first_omitted)**16), grid)
    upper = F(ceil(grid/lo_sum**16), grid)
    return lower, upper


def cutoff_tables():
    # m=n=4 gives a tail cap of 1/8 rounded down to 0, including positive weights.
    n = m = 4
    keys = (0, 0, 2, 4)
    levels = ((1, -2), (2, -1))
    lnunit_lo, lnunit_hi = F(196, 25), F(157, 20)
    assert weight(lnunit_lo)[0] > F(1, 2) > weight(lnunit_hi)[1]
    caps, hits = {}, {}
    for h, q in enumerate((8, -8)):
        dots = [q*x for x in keys]
        for j, e in enumerate(levels[h]):
            cuts = [max(dots)+(e-i)*(lnunit_lo if e >= i else lnunit_hi)
                    for i in range(n.bit_length()+1)]
            assert max(abs(e-i) for i in range(len(cuts)))*(lnunit_hi-lnunit_lo) < F(1, 16)
            caps[h, j], hits[h, j] = [], []
            for row, val in enumerate(dots):
                k = next((k for k, t in enumerate(cuts) if val >= t), len(cuts))
                cap = F(2)**(-max(0, k-1))
                cutoff = floor(m*cap)
                if j:
                    cutoff = max(cutoff, caps[h, j-1][row])
                lo, hi = weight(max(dots)-val)
                true_lo, true_hi = [floor(m*min(F(1), w/F(2)**e)) for w in (lo, hi)]
                assert true_lo == true_hi <= cutoff
                caps[h, j].append(cutoff)
                hits[h, j].append(true_lo)
    assert 0 in caps[0, 0] and caps[1, 0][:2] == [2, 2]
    return caps, hits


def stopped_law():
    caps, hits = cutoff_tables()
    m = 4
    ids = range(4)

    def requests(history):
        if not history:
            return ((0, 0),)
        if len(history) == 1 and history[0][1][0]:
            return ((1, 0),)
        if len(history) == 2:
            return ((0, 1), (1, 1)) if 0 in history[1][1][0] else ((0, 1),)
        return ()

    def observation(added, marks, actions):
        reports = tuple(tuple(i for i in ids if 0 < marks[i] <= hits[pair][i])
                        for pair in actions)
        return tuple(sorted(added)), reports

    def raised(old, actions):
        return tuple(max([old[i]] + [caps[pair][i] for pair in actions]) for i in ids)

    direct = Counter()
    for tape in product(range(1, m+1), repeat=4):
        history, old = (), (0,)*4
        while actions := requests(history):
            new = raised(old, actions)
            added = [i for i in ids if old[i] < tape[i] <= new[i]]
            history += (observation(added, tape, actions),)
            old = new
        direct[history] += F(1, m**4)

    def gap_outcomes(rows, s, t):
        if not rows or s == t:
            yield (), F(1)
            return
        survive = F(m-t, m-s)
        if survive:
            yield (), survive**len(rows)
        for skipped, row in enumerate(rows):
            entry = survive**skipped * (1-survive)
            if not entry:
                break
            for tail, mass in gap_outcomes(rows[skipped+1:], s, t):
                for mark in range(s+1, t+1):
                    yield ((row, mark),) + tail, entry * mass/(t-s)

    progressive = Counter()

    def visit(old, marks, history, mass):
        actions = requests(history)
        if not actions:
            progressive[history] += mass
            return
        new = raised(old, actions)
        # Adjacent equal-bound spans can contain two identical keys with different marks.
        spans = []
        for (s, t), group in groupby(ids, key=lambda i: (old[i], new[i])):
            ranks = tuple(i for i in group if marks[i] == 0)
            spans.append(list(gap_outcomes(ranks, s, t)))
        for pattern in product(*spans):
            added = dict(pair for updates, _ in pattern for pair in updates)
            updated = tuple(added.get(i, marks[i]) for i in ids)
            obs = observation(added, updated, actions)
            visit(new, updated, history + (obs,), mass * prod(p for _, p in pattern))

    visit((0,)*4, (0,)*4, (), F(1))
    assert direct == progressive and sum(direct.values()) == 1
    assert {len(h) for h in direct} == {1, 3}
    expected = {}
    for label, count in (("proposals", lambda h: sum(len(part[0]) for part in h)),
                         ("distinct_hits", lambda h: len({i for _, reports in h for r in reports for i in r}))):
        expected[label] = str(sum(count(h)*mass for h, mass in direct.items()))
    return {"tapes": m**4, "joint_stopped_transcripts": len(direct), "expected": expected,
            "integer_caps": [v for v in caps.values()], "finite_hit_cutoffs": [v for v in hits.values()]}


def fp32_value(word):
    exponent = (word >> 23) & 255
    assert exponent < 255
    fraction = word & ((1 << 23)-1)
    units = fraction if exponent == 0 else ((1 << 23)+fraction) << (exponent-1)
    return F(-units if word >> 31 else units, 1 << 149)


def rounding(convert):
    pairs = (0, 1, 2, 0x007ffffe, 0x007fffff, 0x00800000, 0x3f7fffff,
             0x3f800000, 0x7f7effff)
    checks = 0
    for left in pairs:
        a, b = fp32_value(left), fp32_value(left+1)
        midpoint = (a+b)/2
        perturb = (b-a)/2**180
        for x, rank in ((midpoint-perturb, left), (midpoint, left+(left % 2)),
                        (midpoint+perturb, left+1)):
            for sign in (-1, 1):
                word = convert(sign*x.numerator, x.denominator)
                assert word == (rank | (1 << 31) if sign < 0 and rank else rank)
                checks += 1
    for rank in (0x7f7f0000, 0xff7f0000):
        x = fp32_value(rank)
        assert convert(x.numerator, x.denominator) == rank
        checks += 1
    assert convert(-1, 2**150) == convert(1, 2**150) == 0
    assert (F(1, 2**150)**2) / (F(1, 2**133)**2/2**17) == F(1, 2**17)
    return {"nearest_cases": checks, "negative_half_subnormal_word": "00000000",
            "sharp_squared_relative_rounding_error": "1/131072"}


def paid_ht(convert):
    m = 4
    deficits = (0, 138, 144, 161)
    values = ((0, 0), (1, -2), (-2, 1), (1024, 0))
    weights = [weight(x) for x in deficits]
    dlo, dhi = [sum(w[j] for w in weights) for j in (0, 1)]
    # D<=U<33D/32 and 1<D<64/33 force the actual paid power of two.
    assert 1 < dlo <= dhi < F(64, 33)
    tau = F(2, 1 << 18)
    probs = []
    for lo, hi in weights[1:]:
        assert hi < tau
        assert floor(m*lo/tau) == floor(m*hi/tau)
        probs.append(F(floor(m*lo/tau), m))
    assert probs == [F(1, 2), F(1, 4), F(0)]
    population = [(1,) + v for v in values]
    outcomes = []
    for marks in product(range(1, m+1), repeat=3):
        coeff = [1] + [tau if j <= m*p else F(0) for j, p in zip(marks, probs)]
        outcomes.append(tuple(sum(z*row[j] for z, row in zip(coeff, population))
                              for j in range(3)))
    mean = [sum(x[j] for x in outcomes)/len(outcomes) for j in range(3)]
    assert mean == [population[0][j]+sum(tau*p*v[j] for p, v in zip(probs, population[1:]))
                    for j in range(3)]
    cov = [[sum((x[j]-mean[j])*(x[k]-mean[k]) for x in outcomes)/len(outcomes)
            for k in range(3)] for j in range(3)]
    assert all(cov[j][k] == sum(tau**2*p*(1-p)*v[j]*v[k]
                                for p, v in zip(probs, population[1:]))
               for j in range(3) for k in range(3))
    assert 0 < dlo-mean[0] < dhi-mean[0] <= 3*tau/m

    def norm2(v):
        return sum(x*x for x in v)

    dense = []
    for j in range(2):
        terms = [sorted((lo*v[j], hi*v[j])) for (lo, hi), v in zip(weights, values)]
        nums = [sum(x[k] for x in terms) for k in (0, 1)]
        ends = [p/q for p in nums for q in (dlo, dhi)]
        dense.append((min(ends), max(ends)))
    rms2_lo = sum(lo*norm2(v) for (lo, _), v in zip(weights, values))/dhi
    bias2_hi = sum(max(abs(mean[j+1]-mean[0]*c) for c in interval)**2
                   for j, interval in enumerate(dense))
    assert bias2_hi <= ((dlo-mean[0])/dhi) * dlo**2 * rms2_lo
    assert cov[0][0] <= tau*dlo
    cent_var_hi = sum(tau**2*p*(1-p)*sum(max(abs(v[j]-o) for o in interval)**2
                                           for j, interval in enumerate(dense))
                      for p, v in zip(probs, values[1:]))
    assert cent_var_hi <= tau*dlo*rms2_lo
    worst = F(0)
    for den, *num in outcomes:
        ratios = [x/den for x in num]
        words = [fp32_value(convert(v.numerator, v.denominator)) for v in ratios]
        err2 = sum(max(abs(value-c) for c in interval)**2
                   for value, interval in zip(words, dense))
        worst = max(worst, err2/rms2_lo)
    ppm = isqrt(floor(worst*10**12)) + 1
    assert F(ppm, 10**6) < F(49, 1000)
    return {"tapes": len(outcomes), "actual_paid_threshold": str(tau),
            "pool_hit_probabilities": list(map(str, probs)), "covariance_entries": 9,
            "downward_mass_bias_proved": True, "all_tape_relative_error_upper_ppm": ppm}


def constants():
    omega = F(33, 16*2**18)
    zeta = F(1, 1024)
    margin = F(1, 350)
    assert margin**2 > max(omega, F(1, 2**17))
    finite = 2*(F(1, 75)+margin+zeta+zeta**2)/(F(3, 4)-omega-zeta**2)+margin
    continuous = 2*(F(1, 64)+zeta+zeta**2)/(F(3, 4)-zeta**2)+margin
    eps = F(1, 2**23)
    assert F(1, 2800)**2 > eps
    deterministic = 2*(F(1, 64)+F(1, 2800))/(1-F(1, 64)-eps)+margin
    finite_fail = (16+75**2)*omega
    cont_fail = (16+64**2)*omega
    assert finite_fail == F(186153, 4194304) < F(45, 1000) and finite < F(49, 1000)
    assert cont_fail == F(8481, 262144) < F(1, 20) and continuous < F(48, 1000)
    assert deterministic < F(36, 1000)
    return {"finite_error_upper": str(finite), "finite_failure_upper": str(finite_fail),
            "continuous_error_upper": str(continuous), "continuous_failure_upper": str(cont_fail),
            "deterministic_error_upper": str(deterministic)}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    component = Path("artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/dyadic")
    sys.path.insert(0, str(component.resolve()))
    from terminal import fp32_word

    print(json.dumps({"relative_open_faces": face_checks(), "rational_maximum": max_check(),
                      "physical_finite_sampler": stopped_law(), "paid_finite_ht": paid_ht(fp32_word),
                      "fp32": rounding(fp32_word), "group_constants": constants()},
                     sort_keys=True, indent=2))
