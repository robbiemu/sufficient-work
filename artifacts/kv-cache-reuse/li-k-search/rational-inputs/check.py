"""Finite rational fixtures for the arguments in proof.md, from the repository root."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import ceil, floor, isqrt, lcm, prod
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "canonical"))
from check_geometry import accepted_spans, build_box_tree, dot, log_two_bounds
sys.path.insert(0, str(HERE.parents[1] / "rolling-pilots/length-scaled-regions/dyadic"))
from terminal import _slow_coefficient, fp32_word

D = 128


def width(x):
    return max(1, abs(x.numerator).bit_length(), x.denominator.bit_length())


def dyadic_bounds(lo, hi, bits):
    unit = 1 << bits
    return F(floor(lo * unit), unit), F(ceil(hi * unit), unit)


@cache
def root_bounds(bits):
    unit = 1 << bits
    base = isqrt(D * unit * unit)
    return F(base, unit), F(base + (base * base != D * unit * unit), unit)


@cache
def log2_bounds(bits):
    """Use log(2) = sum_{k>=1} 2^-k/k and its positive tail."""
    m = bits + 3
    value = sum((F(1, j << j) for j in range(1, m + 1)), F(0))
    return dyadic_bounds(value, value + F(1, (m + 1) << m), bits + 2)


@cache
def log_dot_unit(bits):
    rlo, rhi = root_bounds(bits)
    llo, lhi = log2_bounds(bits)
    return rlo * llo, rhi * lhi


def scaled_interval(interval, scale):
    left, right = (z * scale for z in interval)
    return min(left, right), max(left, right)


def physical_cut(maximum, exponent, band):
    bits = 8
    while True:
        lo, hi = scaled_interval(log_dot_unit(bits), exponent - band)
        if hi - lo <= F(1, 32):
            offset = F(floor(64 * lo), 64)
            assert F(0) <= hi - offset <= F(1, 16)
            return maximum + offset
        bits *= 2


class CheckedFixture:
    def __init__(self, keys):
        self.keys = keys
        self.dimension = len(keys[0])
        self.permutation = tuple(sorted(range(len(keys)), key=keys.__getitem__))
        self.root = build_box_tree(keys, self.permutation, 0, len(keys))
        self.key_width = max(width(x) for row in keys for x in row)

    def spans(self, q, cut, reference):
        spans = list(accepted_spans(self.root, q, cut))
        found = [self.permutation[slot] for a, b in spans for slot in range(a, b)]
        assert sorted(found) == [i for i, value in enumerate(reference) if value >= cut]
        return spans

    def maximum(self, q):
        reference = [dot(q, key) for key in self.keys]
        b = self.key_width + max(map(width, q))
        radius_exponent = b + (self.dimension - 1).bit_length() + 1
        radius = 1 << radius_exponent
        lower, upper = F(-radius), F(radius)
        steps = 1 + (1 + radius_exponent) + 2 * self.dimension * b
        for _ in range(steps):
            middle = (lower + upper) / 2
            if self.spans(q, middle, reference):
                lower = middle
            else:
                upper = middle
        assert upper - lower == F(1, 1 << (2 * self.dimension * b + 1))
        witnesses = self.spans(q, lower, reference)
        witness = self.permutation[witnesses[0][0]]
        value = dot(q, self.keys[witness])
        assert value == max(reference) and lower <= value < upper
        assert sum(b - a for a, b in witnesses) == reference.count(value)
        return value, steps, reference


def specialized_predicate_checks():
    """Evaluate one fixed polynomial including zeros on unreduced positive-denominator encodings."""
    terms = [(2, (2, 1, 0)), (-3, (0, 2, 1)), (1, (1, 0, 2))]
    degrees = tuple(max(exps[i] for _, exps in terms) for i in range(3))
    signs = Counter()
    inputs = [(0, 9), (7, 14), (-15, 21), (1, 1), (3 << 155, 5 << 155)]
    for encoded in product(inputs, repeat=3):
        exact = sum(c * prod(F(u, v)**e for (u, v), e in zip(encoded, exps))
                    for c, exps in terms)
        cleared = sum(c * prod(u**e * v**(degree - e)
                               for (u, v), e, degree in zip(encoded, exps, degrees))
                      for c, exps in terms)
        common = prod(v**degree for (_, v), degree in zip(encoded, degrees))
        assert common > 0 and exact * common == cleared
        signs[(cleared > 0) - (cleared < 0)] += 1
    assert len(signs) == 3
    return dict(sorted(signs.items()))


def open_cell_checks():
    # P + t V for t in an open interval of its affine line. None denotes infinity.
    # V = 0 is a point cell, including an entire cell in the query plane.
    cells = [((F(0), F(0)), (F(1), F(0)), (None, F(0)), [-3, -1]),
             ((F(0), F(0)), (F(1), F(0)), (F(0), None), [1, 3]),
             ((F(1, 3), F(-2, 3)), (F(2), F(1)), (F(-1), F(1)), [F(-1,2), 0, F(1,2)]),
             ((F(1, 3), F(-2, 3)), (F(0), F(0)), (None, None), [0]),
             ((F(1), F(2)), (F(-1), F(1)), (None, None), [-5, 0, 5])]
    queries = [((F(a), F(b)), F(t)) for a, b in [(1,0),(-1,0),(0,0),(1,-2)]
               for t in [-1, 0, F(5,3), 2]]
    cases = Counter()
    for origin, direction, (left, right), assigned in cells:
        for q, cut in queries:
            intercept, slope = dot(q,origin)-cut, dot(q,direction)
            if slope == 0:
                neg, pos = intercept < 0, intercept > 0
            else:
                lower, upper = (left,right) if slope > 0 else (right,left)
                neg = lower is None or intercept+slope*lower < 0
                pos = upper is None or intercept+slope*upper > 0
            signs = [intercept+slope*t for t in assigned]
            if not neg:
                assert min(signs) >= 0
                action = "zero_cell" if not pos else "accept"
            elif not pos:
                assert max(signs) < 0
                action = "reject"
            else:
                assert slope != 0
                root = -intercept/slope
                assert (left is None or left < root) and (right is None or root < right)
                action = "split"
            cases[action] += 1
    assert all(cases[key] for key in ("accept", "reject", "split", "zero_cell"))
    return dict(sorted(cases.items()))


def maximum_checks():
    m = (1 << 139) + 63
    close = ((F(1, m + 1), F(0)), (F(1, m), F(0)), (F(2, 2*m), F(0)))
    assert close[1][0] - close[0][0] == F(1, m * (m + 1))
    close_tree = CheckedFixture(close)
    calls = [close_tree.maximum(q)[1] for q in [(F(1, 3), F(0)),
                                                (F(-1, 3), F(0)),
                                                (F(0), F(0))]]
    tiny_tree = CheckedFixture(((F(0), F(1)), (F(1), F(-1)), (F(1), F(0))))
    q = (F((1 << 513) + 23, 67), F(1, (1 << 373) + 3))
    _, future, _ = tiny_tree.maximum(q)
    dense = ((F(5, 29), F(-6, 31)), (F(-9, 37), F(4, 43)), (F(4, 47), F(9, 53)))
    wide = CheckedFixture(dense)
    _, ordinary, values = wide.maximum((F(2, 7), F(13, 11)))
    return {"two_dimensional_dot_denominators": [v.denominator for v in values],
            "close_distinct_dot_gap_denominator_bits": (3*m*(m+1)).bit_length(),
            "count_probes_close_tied_zero_and_ordinary": calls + [ordinary],
            "future_query_bits": max(map(width, q)), "stored_width_at_future_query": tiny_tree.key_width,
            "future_query_count_probes": future, "witness_span_calls": len(calls) + 2}


def heavy(deficit, u, v):
    assert deficit >= 0 and v > 0
    if u >= 0:
        return u == 0 and deficit == 0, 0
    r, s = deficit.as_integer_ratio()
    a, b = D * u*u * s*s, v*v * r*r
    bits = 8
    while True:
        lo, hi = log2_bounds(bits)
        if a * lo * lo > b:
            return True, bits
        if a * hi * hi < b:
            return False, bits
        bits *= 2


def heavy_checks():
    # Independent atanh series bounds locate the target strictly between two fine rationals.
    targets = [(-j, 4) for j in range(1, 161)]
    targets.append((-(1 << 135) - 3, (1 << 138) + 11))
    deepest, decisions = 0, 0
    for u, v in targets:
        for grid_bits in (11, 71, 159):
            bits = grid_bits + 24
            while True:
                llo, lhi = log_two_bounds(bits)
                rlo, rhi = root_bounds(bits)
                low, high = -F(u, v) * rlo * llo, -F(u, v) * rhi * lhi
                a = floor((1 << grid_bits) * low)
                if a == floor((1 << grid_bits) * high):
                    break
                bits *= 2
            grid = 1 << grid_bits
            for delta, result in [(F(a, grid), True), (F(a + 1, grid), False)]:
                answer, precision = heavy(delta, u, v)
                assert answer == result
                deepest = max(deepest, precision)
                decisions += 1
    for deficit, u, expected in [(F(0), 0, True), (F(1, 10**42), 0, False),
                                  (F(0), 1, False), (F(0), -160, True)]:
        assert heavy(deficit, u, 4)[0] == expected
        decisions += 1
    return {"decisions": decisions, "default_levels": 161, "largest_input_grid_bits": 159,
            "largest_doubling_precision": deepest, "extra_binary_exponent_width": 139}


def cap_checks():
    keys = ((F(4, 7), F(3, 5)), (F(4, 7), F(3, 5)), (F(1, 9), F(2, 27)),
            (F(-109, 13), F(5, 29)), (F(2, 3), F(-91, 19)),
            (F(-(1 << 256), 7), F(-12, 11)), (F(9, 73), F(13, 71)),
            (F(-2), F(-3)), (F(5, 17), F(19, 79)))
    tree = CheckedFixture(keys)
    heads = [(F(3, 11), F(7, 13)), (F(-5, 17), F(4, 23))]
    exponents = [(F(5, 3), F(0), F(-3, 4)), (F(2), F(-1, 2), F(-5, 2))]
    n = len(keys)
    L = n.bit_length()
    window = {3, 8}
    events = defaultdict(Counter)
    events[0]
    events[n]
    for row in window:
        slot = tree.permutation.index(row)
        events[slot]
        events[slot + 1]
    records = []
    nspans = 0
    for h, q in enumerate(heads):
        maximum, _, raw = tree.maximum(q)
        records.append((maximum, raw))
        for j, exp in enumerate(exponents[h]):
            cuts = [physical_cut(maximum, exp, k) for k in range(L + 1)]
            assert all(a > b for a, b in zip(cuts, cuts[1:]))
            for k, cut in enumerate(cuts):
                for a, b in tree.spans(q, cut, raw):
                    events[a][h,j,k] += 1
                    events[b][h,j,k] -= 1
                    nspans += 1
    pieces = []
    row_labels = {}
    tail = 0
    worst_log = F(0)
    active = Counter()
    clo, chi = log_dot_unit(520)
    for left, right in zip(sorted(events), sorted(events)[1:]):
        active.update(events[left])
        assert all(x in (0, 1) for x in active.values())
        rows = tree.permutation[left:right]
        if window.intersection(rows):
            assert len(rows) == 1
            continue
        pieces.append(rows)
        for row in rows:
            row_labels[row] = frozenset(tag for tag, flag in active.items() if flag)
        for h, (maximum, raw) in enumerate(records):
            cap_index = L
            for j, exp in enumerate(exponents[h]):
                signs = [active[h,j,k] for k in range(L + 1)]
                assert signs == sorted(signs)
                first = next((k for k,f in enumerate(signs) if f), None)
                cap_index = min(cap_index, max(0, first-1) if first is not None else L)
                for row in rows:
                    u = raw[row] - maximum
                    lo, hi = u / clo - exp, u / chi - exp
                    worst_log = min(worst_log, hi)
                    if cap_index:
                        assert hi <= -cap_index
                    if cap_index < L:
                        assert min(F(0), lo) >= -cap_index - F(3, 2)
                    if first is None:
                        tail += 1
    assert {i for piece in pieces for i in piece} == set(range(n)) - window
    assert row_labels[0] == row_labels[1] and tree.permutation.index(0) != tree.permutation.index(1)
    assert worst_log < -(1 << 247) and tail > 0
    # A very long integer part must also be priced when computing a constant-error cut.
    for exponent in [F((1 << 404)+13, 19), F(-(1 << 404)-7, 23)]:
        cut = physical_cut(F(23, 59), exponent, L)
        lo, hi = scaled_interval(log_dot_unit(540), exponent - L)
        assert F(23, 59) + hi - F(1, 16) <= cut <= F(23, 59) + lo
    return {"cap_passes": len(heads) * 3 * (L+1), "pre_refinement_spans": nspans,
            "pool_pieces": len(pieces), "tail_row_levels": tail,
            "certified_log2_probability_below": "-2^247", "wide_offset_tests": 2}


def exp_minus(x, bits):
    """Outward bounds on exp(-x) by alternating Taylor bounds and dyadic squares."""
    assert x >= 0
    if x == 0:
        return F(1), F(1)
    if x >= bits + 3:
        return F(0), F(1, 1 << (bits + 3))
    squarings = max(0, ceil(x).bit_length())
    y = x / (1 << squarings)
    work = bits + squarings + 8
    term = total = F(1)
    index = 0
    while True:
        index += 1
        term *= -y / index
        total += term
        if index % 2 and -term <= F(1, 1 << work):
            lo, hi = dyadic_bounds(total, total - term, work)
            break
    for _ in range(squarings):
        lo, hi = dyadic_bounds(lo**2, hi**2, work)
    return max(F(0), lo), min(F(1), hi)


def weight_bounds(deficit, bits=86):
    root_lo, root_hi = root_bounds(bits + width(deficit) + 4)
    return exp_minus(deficit/root_lo,bits)[0], exp_minus(deficit/root_hi,bits)[1]


def rational_threshold_checks():
    # Independent log construction for rationals in [1/2, 1], using -log(tau)=2 atanh(z).
    cases, max_work = 0, 0
    for tau in (F(7,11), F(31,37), F((1 << 137)-1, (1 << 137)+1)):
        z = (1-tau)/(1+tau)
        partial, power = F(0), z
        for j in range(78):
            partial += 2*power/(2*j+1)
            power *= z*z
        tail = 2*power/(157*(1-z*z))
        rlo, rhi = root_bounds(245)
        lo, hi = partial*rlo, (partial+tail)*rhi
        grid = 1 << 163
        assert floor(lo*grid) == floor(hi*grid)
        i = floor(lo*grid)
        for numerator, result in ((i,True),(i+1,False)):
            delta = F(numerator,grid)
            bits = 12
            while True:
                lower, upper = weight_bounds(delta,bits)
                if lower > tau or upper < tau:
                    assert (lower > tau) == result
                    break
                bits *= 2
            cases += 1
            max_work = max(max_work,bits)
    return {"two_sided_rational_threshold_decisions": cases, "deficit_grid_bits": 163,
            "largest_weight_precision": max_work}


def ceiling_power_of_two(value):
    candidate = F(2)**(value.numerator.bit_length()-value.denominator.bit_length())
    return candidate if candidate >= value else 2*candidate


def fp32_value(word):
    exp, mantissa = divmod(word & 0x7fffffff, 1 << 23)
    value = F(mantissa if exp == 0 else (mantissa + (1 << 23)) << (exp-1), 1 << 149)
    return -value if word >> 31 else value


def bin_and_native_checks():
    eps = F(1, (1 << 171) + 9)
    n = 11
    p = n.bit_length() + 24
    J = 96 * p
    h = F(1, 8)
    deficits = [F(0), F(0), h-eps, h, h+eps, 2*h, J*h-eps, J*h, J*h+eps, F(1,97), 2*h+eps]
    maximum = F(4, 7)
    keys = tuple((maximum-delta, F(0)) for delta in deficits)
    values = [(F((-1)**i), F((i % 3)-1, 1 << 133)) for i in range(n)]
    tree = CheckedFixture(keys)
    q = (F(1), F(0))
    paid_max, _, ref = tree.maximum(q)
    assert paid_max == maximum
    previous = set()
    coefficients = [F(0) for _ in keys]
    bins = []
    for j in range(J):
        spans = tree.spans(q, paid_max-(j+1)*h, ref)
        contained = {tree.permutation[s] for a, b in spans for s in range(a, b)}
        rows = contained - previous
        previous = contained
        if not rows:
            continue
        assert rows == {i for i,x in enumerate(deficits)
                        if (x <= h if j == 0 else j*h < x <= (j+1)*h)}
        coeff = F(_slow_coefficient(-(j+1) * (1 << 263),p),1 << p)
        bins.append((j, sorted(rows)))
        for i in rows:
            coefficients[i] = coeff
    assert previous == set(range(n))-{8}
    assert dict(bins)[0] == [0,1,2,3,9] and dict(bins)[J-1] == [6,7]
    ws = [weight_bounds(delta) for delta in deficits]
    B = sum(coefficients)
    dlow, dhigh = (sum(pair[t] for pair in ws) for t in (0,1))
    for (wlo, whi), coeff in zip(ws,coefficients):
        assert coeff <= wlo and whi-coeff <= wlo/64 + F(2,1 << p)
    U = B / (1-F(1,64)-F(1,1 << 23))
    assert B <= dlow and U >= dhigh and U < F(33,32)*dlow
    k = 1 << 18
    threshold = ceiling_power_of_two(U/k)
    for power in [-83, 0, 59]:
        assert ceiling_power_of_two(F(2)**power) == F(2)**power
    assert dhigh/k <= threshold < F(33,16)*dlow/k

    def checked_words(coeffs, relative_error):
        mass = sum(coeffs)
        words = []
        error_sq = F(0)
        rms_sq_lo = sum(lo*sum(z*z for z in row) for (lo,_),row in zip(ws, values)) / dhigh
        for j in range(2):
            y = sum(c*row[j] for c,row in zip(coeffs, values)) / mass
            word = fp32_word(y.numerator,y.denominator)
            words.append(f"{word:08x}")
            x = fp32_value(word)
            intervals = [scaled_interval(w,row[j]) for w,row in zip(ws,values)]
            lowsum, hisum = (sum(pair[t] for pair in intervals) for t in (0,1))
            candidates = [a/b for a in (lowsum,hisum) for b in (dlow,dhigh)]
            error_sq += max(abs(x-min(candidates)),abs(x-max(candidates)))**2
        assert error_sq <= relative_error**2*rms_sq_lo
        return words

    deterministic = checked_words(coefficients,F(36,1000))
    window = {1,8}
    sample = []
    coefficients = [F(0) for _ in keys]
    p1 = n.bit_length()+21
    for i,(wlo,whi) in enumerate(ws):
        mark = F(1,1 << 55) if i == 6 else F(1,2)
        if i not in window:
            if mark <= min(1,wlo/threshold):
                sample.append(i)
            else:
                assert mark > min(1,whi/threshold)
                continue
        z = F(floor(wlo*(1 << p1)),1 << p1)
        assert z <= wlo and whi-z <= F(2,1 << p1)
        coefficients[i] = z if i in window else max(z,threshold)
    assert 6 in sample and 7 not in sample and coefficients[8] == 0
    sampled = checked_words(coefficients,F(1,20))
    return {"rational_boundary_bins": bins, "cumulative_queries": J, "omitted_bin_ids": [8],
            "paid_sample_threshold": str(threshold), "deterministic_fp32_words": deterministic,
            "one_sample_fixture_ids": sample, "one_sample_fixture_fp32_words": sampled}



def bounded_stream_checks():
    n = 1024
    L = n.bit_length()
    keys = [F(1,i) for i in range(1,n+1)]
    denominator = lcm(*(k.denominator for k in keys))
    assert len(set(keys)) == n and denominator >= 2**n // (n+1)
    assert F(16)**2 >= D  # 16/sqrt(d) >= 1 > log(2).
    upper = 1 + F(n-1,1 << L)
    assert upper < 2
    return {"prefix": n, "distinct": len(set(keys)), "maximum_coordinate_width": max(map(width,keys)),
            "common_denominator_bits": denominator.bit_length(),
            "sparse_query_integer": 32*(L+40), "all_level_expected_union_upper": str(upper)}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertion-enabled Python is required")
    print(json.dumps({"rational_polynomial_signs": specialized_predicate_checks(), "maximum": maximum_checks(),
                      "caps": cap_checks(), "heavy": heavy_checks(), "rational_thresholds": rational_threshold_checks(),
                      "open_cells": open_cell_checks(), "bins": bin_and_native_checks(),
                      "bounded_stream": bounded_stream_checks()},indent=2,sort_keys=True))
