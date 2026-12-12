"""Independent physical-score, finite-atom and native-word fixtures. Standard library only."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import isqrt
import json


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


def mul_interval(interval, scalar):
    a, b = (x*scalar for x in interval)
    return min(a, b), max(a, b)


def exact_floor(interval):
    low, high = map(floor, interval)
    assert low == high
    return low


def dyadic_hull(interval, bits):
    scale = 1 << bits
    return F(floor(interval[0]*scale), scale), F(ceil(interval[1]*scale), scale)


PRECISION = 288
UNIT = 1 << PRECISION
ROOT_INTEGER = isqrt(128*UNIT*UNIT)
ROOT = (F(ROOT_INTEGER, UNIT), F(ROOT_INTEGER+1, UNIT))
assert ROOT[0]**2 < 128 < ROOT[1]**2


def ln2_interval():
    # log 2 = 2 atanh(1/3). Bound the omitted positive terms by a geometric series.
    terms = 112
    z = F(1, 3)
    lower = 2*sum(z**(2*i+1)/(2*i+1) for i in range(terms))
    upper = lower + 2*z**(2*terms+1)/((2*terms+1)*(1-z*z))
    return dyadic_hull((lower, upper), PRECISION)


LOG2 = ln2_interval()
ROOT_LOG2 = (ROOT[0]*LOG2[0], ROOT[1]*LOG2[1])


def negative_exp(deficit):
    """Enclose exp(-deficit/sqrt(128)) without a floating-point operation."""
    assert deficit >= 0
    if deficit == 0:
        return F(1), F(1)
    low, high = deficit/ROOT[1], deficit/ROOT[0]
    shift = 0
    while high > F(1, 2):
        low /= 2
        high /= 2
        shift += 1
    low, high = dyadic_hull((low, high), PRECISION)

    def partial(x, degree):
        term = F(1)
        total = F(1)
        for k in range(1, degree+1):
            term *= -x/k
            total += term
        return total

    lower, upper = dyadic_hull((partial(high, 61), partial(low, 60)), PRECISION)
    for _ in range(shift):
        lower, upper = dyadic_hull((lower*lower, upper*upper), PRECISION)
    assert 0 <= lower <= upper <= 1
    return lower, upper


def at_least(interval, value):
    if interval[0] >= value:
        return True
    assert interval[1] < value
    return False


def max_witness_fixture():
    # Two adjacent distinct scores have Farey-neighbor key denominators and share a
    # further query denominator. A returned span begins with an intentional false slot.
    a = (1 << 77) + 29
    keys = tuple(map(F, (F(-3, 7), F(1, a+1), F(-1, 3), F(1, a), F(1, a), 0)))
    query = F(1, (1 << 63)+9)
    physical = [query*key for key in keys]
    perm = (0, 3, 2, 4, 5, 1)
    groups = [perm[i:i+2] for i in (0, 2, 4)]
    bounds = (max(max(abs(k.numerator).bit_length(), k.denominator.bit_length()) for k in keys)
              + max(query.numerator.bit_length(), query.denominator.bit_length()))
    radius = 1 << (bounds + 8)
    steps = (2*radius).bit_length() + 2*128*bounds
    left, right, den = -radius, radius, 1

    def oracle(num, divisor):
        for group in groups:
            for i in group:
                if physical[i].numerator*divisor >= physical[i].denominator*num:
                    return group[0], i
        return None

    for _ in range(steps):
        middle = left+right
        den *= 2
        if oracle(middle, den) is None:
            left, right = 2*left, middle
        else:
            left, right = middle, 2*right
    assert (right-left)*(1 << (2*128*bounds)) < den
    first_slot, witness = oracle(left, den)
    result = query*keys[witness]
    assert result == max(physical) and physical[first_slot] < result
    gap = result - max(score for score in physical if score < result)
    assert gap == F(1, (a+1)*a*query.denominator) and gap < F(1, 2**216)
    return {"b_K_plus_b_Q": bounds, "closed_emptiness_probes": steps,
            "source_witness": witness, "false_first_slot_id": first_slot,
            "tied_maximizers": physical.count(result), "gap": str(gap)}


def envelope(scores, exponent, perm):
    n = len(perm)
    levels = n.bit_length()
    gamma = F(1, 1 << levels)
    cap = [gamma]*n
    events = defaultdict(list)
    false_spans = 0
    for k in range(levels+1):
        shift = exact_floor(mul_interval(ROOT_LOG2, exponent-k))
        threshold = max(scores) + shift
        actual = {i for i in range(n) if scores[i] >= threshold}
        value = min(F(1), F(2, 1 << k))
        # The group boundary may change with the cut. Every group still has <=2 slots.
        boundaries = sorted({0, n, *range((k+abs(exponent)) % 2, n, 2)})
        allowed = set()
        for left, right in zip(boundaries, boundaries[1:]):
            ids = set(perm[left:right])
            if ids & actual:
                allowed.update(ids)
                false_spans += bool(ids - actual)
                events[left].append((k, +1))
                events[right].append((k, -1))
                for i in ids:
                    cap[i] = max(cap[i], value)
        assert actual <= allowed and len(allowed) <= 2*len(actual)
    active = [0]*(levels+1)
    volume = F(0)
    endpoints = sorted({0, n, *events})
    for left, right in zip(endpoints, endpoints[1:]):
        for k, change in events[left]:
            active[k] += change
        assert all(x in (0, 1) for x in active)
        c = max([gamma, *(min(F(1), F(2, 1 << k))
                          for k in range(levels+1) if active[k])])
        assert all(cap[i] == c for i in perm[left:right])
        volume += (right-left)*c
    assert volume == sum(cap)
    return volume, cap, false_spans


def ceiling_power(x):
    exponent = x.numerator.bit_length() - x.denominator.bit_length()
    if F(2)**exponent < x:
        exponent += 1
    assert x <= F(2)**exponent < 2*x
    return exponent


@cache
def f32_magnitude(word):
    fraction = word & ((1 << 23)-1)
    exponent = word >> 23
    if exponent == 0:
        return F(fraction, 1 << 149)
    return ((1 << 23)+fraction) * F(2)**(exponent-150)


def fp32(x):
    lo, hi = 0, 0x7f7fffff
    assert abs(x) <= f32_magnitude(hi)
    while lo < hi:
        mid = (lo+hi+1)//2
        if f32_magnitude(mid) <= abs(x):
            lo = mid
        else:
            hi = mid-1
    best = lo
    if best != 0x7f7fffff:
        distances = (abs(x)-f32_magnitude(best), f32_magnitude(best+1)-abs(x))
        if distances[1] < distances[0] or (distances[0] == distances[1] and best % 2):
            best += 1
    return best | (0x80000000 if x < 0 and best else 0)


def decode(word):
    value = f32_magnitude(word & 0x7fffffff)
    return -value if word >> 31 else value


def issue(weights, tau, window, hits, values):
    p = len(values).bit_length() + 21
    coefficients = []
    for i, (lo, hi) in enumerate(weights):
        a = F(floor(lo*(1 << p)), 1 << p)
        assert 0 <= a <= lo <= hi <= a + F(2, 1 << p)
        if i in window:
            coefficients.append(a)
        elif hits & (1 << i):
            coefficients.append(max(a, tau))
        else:
            coefficients.append(F(0))
    denominator = sum(coefficients)
    if not denominator:
        return (0,)*len(values[0])
    return tuple(fp32(sum(a*v[j] for a, v in zip(coefficients, values))/denominator)
                 for j in range(len(values[0])))


def rms_error_squared(words, weights, values):
    # Compute rigorous bounds on ||Dx-N||^2 / (D sum_i w_i ||v_i||^2).
    x = list(map(decode, words))
    err_min = F(0)
    err_max = F(0)
    for j in range(len(x)):
        residuals = [mul_interval(w, x[j]-v[j]) for w, v in zip(weights, values)]
        lo = sum(a for a, _ in residuals)
        hi = sum(b for _, b in residuals)
        err_min += max(0, lo, -hi)**2
        err_max += max(abs(lo), abs(hi))**2
    energy = [sum(a*a for a in v) for v in values]
    elo = sum(lo*e for (lo, _), e in zip(weights, energy))
    ehi = sum(hi*e for (_, hi), e in zip(weights, energy))
    if not ehi:
        assert err_max == 0
        return F(0), F(0)
    return (err_min/(ehi*sum(hi for _, hi in weights)),
            err_max/(elo*sum(lo for lo, _ in weights)))


def two_heads():
    d0 = (0, F(36, 7), 14, 185, 185, 200, 220, 500)
    d1 = (180, 10, F(67, 3), 190, 0, 174, 260, 178)
    deficits = (d0, d1)
    tiny = F(1, 1 << 133)
    values = [(a, b*tiny) for a, b in
              ((0, 1), (1, -3), (-2, 2), (256, -128),
               (-1, -1), (-64, 1), (128, 1), (-128, 50))]
    window = {0, 4}
    perm = (7, 2, 4, 6, 0, 5, 1, 3)
    n = len(values)
    modulus = n
    k0 = len(deficits) * 2**18
    allowance = 32  # toy factor 2 <= 2r at r=2, A=16r
    kprime = (allowance+1)*k0
    weights = []
    taus = []
    upper_masses = []
    false_spans = 0
    truth = []
    for deficits_h in deficits:
        scores = tuple(-F(x) for x in deficits_h)
        w = tuple(negative_exp(F(x)) for x in deficits_h)
        upper, _, fp = envelope(scores, 0, perm)
        false_spans += fp
        assert sum(hi for _, hi in w) <= upper <= 1+allowance*sum(lo for lo, _ in w)
        ell = ceiling_power(upper/kprime)
        tau = F(2)**ell
        assert sum(hi for _, hi in w)/kprime <= tau < 2*sum(lo for lo, _ in w)/k0
        _, caps, fp = envelope(scores, ell, perm)
        false_spans += fp
        assert all(min(1, hi/tau) <= c for (_, hi), c in zip(w, caps))
        truth.append([{j for j in range(1, modulus+1)
                       if at_least(interval, tau*F(j, modulus))} for interval in w])
        taus.append(tau)
        upper_masses.append(upper)
        weights.append(w)

    pool = [i for i in range(n) if i not in window]
    counts = Counter()
    for marks in product(range(1, modulus+1), repeat=len(pool)):
        masks = tuple(sum(1 << i for i, j in zip(pool, marks) if j in per_row[i])
                      for per_row in truth)
        counts[masks] += 1
    assert sum(counts.values()) == modulus**len(pool)
    max_upper = F(0)
    word_sets = [set() for _ in deficits]
    for masks in counts:
        for h, mask in enumerate(masks):
            words = issue(weights[h], taus[h], window, mask, values)
            lower, upper = rms_error_squared(words, weights[h], values)
            assert 0 <= lower <= upper < F(1, 400)
            max_upper = max(max_upper, upper)
            assert 0 < (words[1] & 0x7fffffff) < (1 << 23)
            word_sets[h].add(words)
    assert false_spans > 0 and len(counts) > 4
    return {"window": sorted(window), "complete_iid_integer_tapes": sum(counts.values()),
            "distinct_joint_hit_sets": len(counts), "joint_outcomes_exceeding_five_percent": 0,
            "worst_proven_squared_normalized_error_ceiling_in_1e_minus_12": ceil(max_upper*10**12),
            "coarse_upper_masses": list(map(str, upper_masses)), "thresholds": list(map(str, taus)),
            "finite_hit_counts_out_of_8": [[len(t[i]) for i in pool] for t in truth],
            "distinct_issued_word_pairs_per_head": list(map(len, word_sets)),
            "all_second_coordinates_are_nonzero_fp32_subnormals": True,
            "emitted_spans_including_a_false_row": false_spans}


def rare_error():
    # One maximizing window row, one very light pool row, v=(0,1).
    weights = ((F(1), F(1)), negative_exp(F(300)))
    values = ((F(0),), (F(1),))
    V, _, _ = envelope((F(0), F(-300)), 0, (0, 1))
    tau = F(2)**ceiling_power(V/((32+1)*2**18))
    modulus = 1 << 24
    cut = exact_floor(mul_interval(weights[1], modulus/tau))
    assert 0 < cut < modulus and F(cut, modulus) < F(1, 20)
    outcomes = []
    for hit in (False, True):
        words = issue(weights, tau, {0}, 2 if hit else 0, values)
        lower, upper = rms_error_squared(words, weights, values)
        if hit:
            assert lower > F(1, 400)
        else:
            assert upper < F(1, 400)
        outcomes.append({"hit": hit, "word": f"{words[0]:08x}",
                         "squared_normalized_error_lower_1e_minus_12": floor(lower*10**12),
                         "squared_normalized_error_upper_1e_minus_12": ceil(upper*10**12)})
    return {"cap_mass_at_one": str(V), "threshold": str(tau), "grid": modulus,
            "bad_marks": cut, "exact_group_failure_probability": str(F(cut, modulus)),
            "outcomes": outcomes}


def atoms_and_words():
    cases = 0
    for bits in (41, 100, 153):
        for grid_index in (1, 7, 137, 160):
            # With J/M=1/4 the default-grid boundary deficit is this multiple
            # of sqrt(128)*log(2). Place rational physical dots one grid unit apart.
            factor = F(8+grid_index, 4)
            scale = 1 << bits
            boundary = mul_interval(ROOT_LOG2, factor)
            left_integer = exact_floor(mul_interval(boundary, scale))
            for sign in (0, 1):
                deficit = F(left_integer+sign, scale)
                assert (deficit <= boundary[0]) if sign == 0 else (deficit > boundary[1])
                # Check the same physical atom independently in its quartic form using
                # the directed exponential. The exact threshold power is rational.
                w_lo, w_hi = negative_exp(deficit)
                assert at_least((w_lo**4, w_hi**4), F(1, 1 << (8+grid_index))) == (sign == 0)
                cases += 1
    # An exact atom for an ordinary rational threshold, followed by a miss.
    assert at_least((F(1), F(1)), F(3, 8)*F(8, 3))
    assert not at_least((F(1), F(1)), F(4, 8)*F(8, 3))
    word_cases = {F(0): 0, F(1, 1 << 150): 0, F(-1, 1 << 150): 0,
                  F(3, 1 << 150): 2, F(-3, 1 << 150): 0x80000002,
                  F(1)+F(1, 1 << 24): 0x3f800000,
                  F(1)+F(3, 1 << 24): 0x3f800002}
    assert all(fp32(x) == expected for x, expected in word_cases.items())
    assert issue(((F(1), F(1)),), F(2), set(), 0, ((F(1),),)) == (0,)
    assert rms_error_squared((0,), ((F(1), F(1)),), ((F(0),),)) == (0, 0)
    flat_n = 2*(32+1)*2**18
    assert F(2)**ceiling_power(F(flat_n, (32+1)*2**18)) == 2
    return {"default_grid_two_sided_comparisons": cases,
            "default_max_dyadic_precision": 153, "ordinary_atom_decisions": 2,
            "fp32_rounding_cases": len(word_cases),
            "flat_zero_branch": {"all_equal_nonzero_values": True, "tau": 2,
                                 "rows": flat_n, "all_miss_probability": f"2^(-{flat_n})"}}


def global_constants():
    eta = F(1, 1 << 10)
    omega = F(1, 1 << 17)
    sqrt_upper = F(1, 360)
    assert sqrt_upper**2 > omega
    cont = 2*(F(1, 64)+eta+eta**2)/(F(3, 4)-eta**2)+sqrt_upper
    finite = 2*(F(1, 75)+sqrt_upper+eta+eta**2)/(F(3, 4)-omega-eta**2)+sqrt_upper
    probability = (F(2*(16+64**2), 1 << 18), F(2*(16+75**2), 1 << 18))
    assert max(cont, finite, *probability) < F(1, 20)
    return {"continuous_error_upper": str(cont), "finite_error_upper": str(finite),
            "continuous_failure_upper": str(probability[0]),
            "finite_failure_upper": str(probability[1])}


if __name__ == "__main__":
    print(json.dumps({"paid_maximum": max_witness_fixture(), "paid_two_head": two_heads(),
                      "rare_finite_failure": rare_error(), "atoms_and_words": atoms_and_words(),
                      "global_constants": global_constants()}, indent=2, sort_keys=True))
