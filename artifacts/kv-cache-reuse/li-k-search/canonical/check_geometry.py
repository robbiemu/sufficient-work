"""Finite rational checks of band placement, address spans and Li heavy cutoffs.

The two-coordinate tree in this fixture uses coordinate boxes so that its
canonical intervals can be checked against a direct scan. The asymptotic
128-coordinate traversal and its cost bound are in the linked checked proof.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from hashlib import sha256
from math import floor, isqrt
import json


@cache
def log_two_bounds(bits):
    """Enclose 2 atanh(1/3) by an exact partial sum and a geometric tail."""
    z = Fraction(1, 3)
    power = z
    partial = Fraction(0)
    odd = 1
    while True:
        tail = 2 * power / (odd * (1 - z * z))
        if tail <= Fraction(1, 1 << bits):
            return partial, partial + tail
        partial += 2 * power / odd
        power *= z * z
        odd += 2


@cache
def score_unit_times_log_two(bits):
    scale = 1 << bits
    a = isqrt(128 * scale * scale)
    root_lo, root_hi = Fraction(a, scale), Fraction(a + 1, scale)
    assert root_lo**2 <= 128 < root_hi**2
    log_lo, log_hi = log_two_bounds(bits)
    return (1 << 266) * root_lo * log_lo, (1 << 266) * root_hi * log_hi


def scale_interval(endpoints, x):
    a, b = endpoints
    return (a * x, b * x) if x >= 0 else (b * x, a * x)


def band_cut(amax, base_two_exponent, k):
    x = base_two_exponent - k
    bits = abs(x.numerator).bit_length() + x.denominator.bit_length() + 30
    lower, upper = scale_interval(score_unit_times_log_two(bits), x)
    # C > 2^269. The floor subtracts less than one further dot unit.
    assert upper - lower <= 1 << (269 - 4)
    return amax + floor(lower)


def default_heavy_cutoffs():
    bounds = score_unit_times_log_two(360)
    cuts = [0]
    for j in range(1, 161):
        lo, hi = scale_interval(bounds, Fraction(j, 4))
        assert floor(lo) == floor(hi)
        cuts.append(floor(lo))
    assert cuts == sorted(set(cuts))
    return cuts


def dot(q, key):
    return sum(a * b for a, b in zip(q, key))


@dataclass
class Node:
    begin: int
    end: int
    bounds: tuple
    children: tuple


def build_box_tree(keys, perm, begin, end):
    columns = zip(*(keys[i] for i in perm[begin:end]))
    bounds = tuple((min(column), max(column)) for column in columns)
    children = ()
    if end - begin > 1:
        middle = (begin + end) // 2
        children = (
            build_box_tree(keys, perm, begin, middle),
            build_box_tree(keys, perm, middle, end),
        )
    return Node(begin, end, bounds, children)


def accepted_spans(node, q, cut):
    terms = [(a * low, a * high) for a, (low, high) in zip(q, node.bounds)]
    if sum(min(pair) for pair in terms) >= cut:
        yield node.begin, node.end
    elif sum(max(pair) for pair in terms) >= cut:
        assert node.children
        for child in node.children:
            yield from accepted_spans(child, q, cut)


def check_geometry():
    stride = default_heavy_cutoffs()[4]
    keys = (
        (0, 0), (-stride, -stride), (-stride - 1, -2 * stride),
        (-2 * stride, 1 - stride), (-5 * stride, -3 * stride),
        (-(1 << 540), 0), (0, -(1 << 700)), (-3 * stride, -6 * stride),
        (-stride, -stride), (3 - 4 * stride, -3 * stride), (-stride + 1, 0),
        (-(1 << 440), -(1 << 410)), (0, -stride),
    )
    perm = (5, 11, 4, 7, 9, 3, 2, 1, 8, 10, 12, 0, 6)
    n = len(perm)
    assert sorted(perm) == list(range(n)) == list(range(len(keys)))
    reverse = {row: slot for slot, row in enumerate(perm)}
    window = {2, n - 2}
    qvecs = ((1, 0), (0, 1), (1, -1))
    exponents = (
        (Fraction(5, 4), Fraction(0), Fraction(-3, 4)),
        (Fraction(1), Fraction(0), Fraction(-2)),
        (Fraction(3, 2), Fraction(1, 3), Fraction(-5, 4)),
    )
    raw_dots = [[dot(q, key) for key in keys] for q in qvecs]
    depth = n.bit_length()
    tree = build_box_tree(keys, perm, 0, n)
    cuts = {}
    events = defaultdict(Counter)
    events[0]
    events[n]
    for row in window:
        slot = reverse[row]
        events[slot]
        events[slot + 1]
    emitted = 0
    max_accepted_span = 0
    for h, qvec in enumerate(qvecs):
        amax = max(raw_dots[h])
        for j, exponent in enumerate(exponents[h]):
            previous = None
            for k in range(depth + 1):
                tag = (h, j, k)
                cut = band_cut(amax, exponent, k)
                assert previous is None or cut < previous
                previous = cuts[tag] = cut
                intervals = list(accepted_spans(tree, qvec, cut))
                reported = {perm[s] for a, b in intervals for s in range(a, b)}
                assert reported == {i for i, d in enumerate(raw_dots[h]) if d >= cut}
                for a, b in intervals:
                    events[a][tag] += 1
                    events[b][tag] -= 1
                    max_accepted_span = max(max_accepted_span, b - a)
                emitted += len(intervals)

    # Independent high-precision log2 probability enclosures. Since
    # A_i - max A <= 0, division by the positive lower endpoint gives
    # the lower bound for the quotient.
    c_lo, c_hi = score_unit_times_log_two(1200)
    active = Counter()
    levels = len(exponents[0])
    intervals = []
    tail_rows = set()
    worst_upper_exponent = Fraction(0)
    endpoints = sorted(events)
    for left, right in zip(endpoints, endpoints[1:]):
        active.update(events[left])
        assert all(x in (0, 1) for x in active.values())
        rows = perm[left:right]
        if any(row in window for row in rows):
            assert len(rows) == 1
            continue
        intervals.append(rows)
        for h in range(len(qvecs)):
            amax = max(raw_dots[h])
            run_cap_exponent = depth
            for j in range(levels):
                flags = [active[h, j, k] for k in range(depth + 1)]
                assert flags == sorted(flags)
                # Earliest passed cut k=0 gives cap 1. In the band
                # k>=1 the upper probability is 2^(-(k-1)).
                first = next((k for k, flag in enumerate(flags) if flag), None)
                cap_exponent = depth if first is None else max(0, first - 1)
                run_cap_exponent = min(run_cap_exponent, cap_exponent)
                for row in rows:
                    d = raw_dots[h][row] - amax
                    y_lo = d / c_lo - exponents[h][j]
                    y_hi = d / c_hi - exponents[h][j]
                    worst_upper_exponent = min(worst_upper_exponent, y_hi)
                    if run_cap_exponent:
                        assert y_hi <= -run_cap_exponent
                    if run_cap_exponent < depth:
                        # 2^(3/2) < 3, so this certifies c <= 3p.
                        assert min(Fraction(0), y_lo) >= -run_cap_exponent - Fraction(3, 2)
                    if first is None:
                        tail_rows.add((h, j, row))
    active.update(events[n])
    assert all(x == 0 for x in active.values())
    assert set(row for span in intervals for row in span) == set(range(n)) - window
    assert tail_rows and worst_upper_exponent < -(1 << 400)
    assert max_accepted_span > 1
    assert any(set(span) == {1, 8} for span in intervals)
    return {
        "rows": n,
        "heads": len(qvecs),
        "levels": levels,
        "boundary_passes": len(cuts),
        "accepted_spans_before_overlay": emitted,
        "largest_accepted_span": max_accepted_span,
        "pool_spans_after_overlay": len(intervals),
        "largest_pool_span_after_overlay": max(map(len, intervals)),
        "tail_row_head_levels": len(tail_rows),
        "attained_log2_probability_below": "-2^400",
    }


if __name__ == "__main__":
    table = default_heavy_cutoffs()
    result = check_geometry()
    table_bytes = "\n".join(map(str, table)).encode("ascii")
    result["default_heavy_cutoffs"] = len(table)
    result["cutoff_table_sha256"] = sha256(table_bytes).hexdigest()
    print(json.dumps(result, sort_keys=True, indent=2))
