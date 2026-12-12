"""Adversarial reproduction of the canonical threshold sampler's components."""

from bisect import bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path
import json
import sys

from stopped import check as check_stops


HERE = Path(__file__).resolve().parent
LI = HERE.parents[1]
BASE_GEOMETRY = LI.parent / "rolling-pilots/length-scaled-regions/paid-query"
sys.path.insert(0, str(BASE_GEOMETRY))
sys.path.insert(0, str(LI / "prototype"))
from geometry import attempt, witness
from gaps import gap, power_bounds


def log_two(terms=640):
    # Integrate the geometric series for 1/(1-x) between 0 and 1/2.
    lower = sum(Fraction(1, k << k) for k in range(1, terms+1))
    return lower, lower + Fraction(1, (terms+1) << terms)


def check_heavy_table(log_bounds):
    precision = 480
    denominator = 1 << precision
    integer = isqrt(2*denominator**2)
    sqrt_lo, sqrt_hi = Fraction(integer, denominator), Fraction(integer+1, denominator)
    assert sqrt_lo**2 <= 2 < sqrt_hi**2
    log_lo, log_hi = log_bounds
    cuts = [0]
    clearance = 1
    for j in range(1, 161):
        # C=(2**269)*sqrt(2). The heavy boundary is C*j*log(2)/4.
        lo = (j << 267) * sqrt_lo * log_lo
        hi = (j << 267) * sqrt_hi * log_hi
        integer_cut = int(lo)
        assert integer_cut == int(hi)
        clearance = min(clearance, lo-integer_cut, integer_cut+1-hi)
        cuts.append(integer_cut)
    digest = sha256("\n".join(map(str, cuts)).encode("ascii")).hexdigest()
    assert digest == "f8506d89258416853406af466262cf0601ea7352bcd981384d9a26e5ad1b9a17"
    # q=(64,0,...), one pool key=(-8,0,...), and zero keys elsewhere.
    assert 32*sqrt_lo > 53*log_hi
    return dict(cuts=len(cuts), table_sha256=digest,
                min_clearance_lower_millionths=int(clearance*10**6),
                default_grid_hash_misses_positive_probability=True)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


@dataclass
class Node:
    first: int
    last: int
    common: tuple
    axes: tuple
    sample: tuple
    points: tuple
    children: tuple


def check_forest():
    # Every large root has just one varying coordinate. Each has duplicated
    # extremes, plus interior keys which the checked sample can leave mixed.
    keys = [(x, 1) for x in (-7, 7, -7, 1, 7, -7, 7, 7, -7, 3, 7, -7, -7, 7, -7, 7)]
    keys += [(2, y) for y in (-5, 5, -5, 2, 5, -5, 5, 5)]
    keys += [(1, -3), (2, -3), (-7, 1)]
    order = []
    visits = Counter()

    def build(ids):
        first = len(order)
        base = keys[ids[0]]
        axes = tuple(k for k in range(2) if any(keys[i][k] != base[k] for i in ids))
        common = tuple(0 if k in axes else base[k] for k in range(2))
        if not axes or len(ids) <= 3:
            order.extend(ids)
            return Node(first, len(order), common, axes, (), (), ())
        reduced = [tuple(keys[i][k] for k in axes) for i in ids]
        result = attempt(Counter(reduced), (min(reduced), max(reduced)))
        assert result is not None
        sample, points, signatures = result
        classes = defaultdict(list)
        for i, key in zip(ids, reduced):
            classes[signatures[key]].append(i)
        children = []
        for signature, group in sorted(classes.items()):
            half = len(group)//2
            parts = (group[:half], group[half:]) if 2*len(group) > len(ids)+1 else (group,)
            for part in parts:
                children.append((signature, build(part)))
        return Node(first, len(order), common, axes, sample, points, tuple(children))

    blocks = [(0, 16), (16, 24), (24, 26), (26, 27)]
    roots = [build(list(range(a, b))) for a, b in blocks]
    n = len(keys)
    assert sorted(order) == list(range(n)) and order != list(range(n))
    reverse = {row: slot for slot, row in enumerate(order)}

    def accepted(node, query, cut):
        if not node.children:
            if not node.axes:
                if dot(node.common, query) >= cut:
                    yield node.first, node.last
                return
            visits["raw_row_tests"] += node.last-node.first
            for slot in range(node.first, node.last):
                if dot(keys[order[slot]], query) >= cut:
                    yield slot, slot+1
            return
        target = cut-dot(node.common, query)
        chosen = witness(tuple(query[k] for k in node.axes), target, node.sample, node.points)
        for signs, child in node.children:
            selected = [signs[i] for i in chosen]
            assert any(selected)
            if min(selected) >= 0:
                yield child.first, child.last
            elif max(selected) > 0:
                visits["mixed_children"] += 1
                yield from accepted(child, query, cut)

    queries = ((1, 0), (0, 1), (3, -2), (-3, 2), (-1, -1), (0, 0), (1 << 410, -1))
    passes = []
    endpoints = defaultdict(Counter)
    blocks_ends = {0, n, *(b for _, b in blocks)}
    span_count = 0
    max_accepted = 0
    for query in queries:
        dots = [dot(query, key) for key in keys]
        for cut in sorted({v+d for v in dots for d in (-1, 0, 1)}):
            spans = [iv for root in roots for iv in accepted(root, query, cut)]
            addressed = [order[s] for lo, hi in spans for s in range(lo, hi)]
            truth = {i for i, score in enumerate(dots) if score >= cut}
            assert set(addressed) == truth and len(addressed) == len(truth)
            tag = len(passes)
            passes.append(truth)
            for a, b in spans:
                endpoints[a][tag] += 1
                endpoints[b][tag] -= 1
                max_accepted = max(max_accepted, b-a)
            span_count += len(spans)
    assert visits["mixed_children"] and visits["raw_row_tests"] and max_accepted >= 7
    overlay_sizes = []
    windows = (set(), set(range(n)), {0, 9, 16, 23, 24, 26}, {1, 2, 5, 15, 17})
    for window in windows:
        points = set(endpoints) | blocks_ends
        for row in window:
            points.update((reverse[row], reverse[row]+1))
        pieces = sorted(points)
        flags = Counter()
        pool = set()
        count = 0
        for lo, hi in zip(pieces, pieces[1:]):
            flags.update(endpoints[lo])
            assert all(v in (0, 1) for v in flags.values())
            for tag, truth in enumerate(passes):
                assert all(bool(flags[tag]) == (order[s] in truth) for s in range(lo, hi))
            if order[lo] in window:
                assert hi == lo+1
                continue
            assert not (set(order[lo:hi]) & window)
            pool.update(order[lo:hi])
            count += 1
        assert pool == set(range(n))-window
        assert count <= 2*span_count+len(blocks_ends)+2*len(window)
        overlay_sizes.append(count)
    return dict(roots=len(roots), rows=n, paid_predicates=len(passes), emitted=span_count,
                longest_accept=max_accepted, pool_piece_counts=overlay_sizes, **visits)


def select_unseen(rank, length, old):
    """Return the zero-based slot of the one-based complementary rank."""
    lo, hi = 0, length-1
    while lo < hi:
        mid = (lo+hi)//2
        if mid+1-bisect_right(old, mid) >= rank:
            hi = mid
        else:
            lo = mid+1
    return lo


def check_ranks():
    old_lists = 0
    comparisons = 0
    for length in range(1, 13):
        for subset in range(1 << length):
            old = [i for i in range(length) if subset >> i & 1]
            expected = [i for i in range(length) if not (subset >> i & 1)]
            assert [select_unseen(r+1, length, old) for r in range(len(expected))] == expected
            old_lists += 1
            comparisons += len(expected)
    return dict(old_slot_lists=old_lists, matched_rank_selections=comparisons)


class RationalMark:
    def __init__(self, value):
        self.value = value

    def prefix(self, bits):
        return (self.value.numerator << bits)//self.value.denominator


def check_gaps(log_bounds):
    enclosures = 0
    for v in (Fraction(0), Fraction(1, 97), Fraction(2, 3), Fraction(96, 97), Fraction(1)):
        for j in range(48):
            for b in (1, 2, 5, 11, 29):
                lo, hi = power_bounds(v, j, b)
                assert 0 <= lo <= v**j * (1 << b) <= hi <= 1 << b
                width_bound = 3*j-2 if j else 0
                assert hi-lo <= width_bound
                enclosures += 1
    checks = 0
    peak = 0
    eps = Fraction(1, 1 << 337)
    for p in (Fraction(1, 3), Fraction(1, 2), Fraction(5, 7), Fraction(1, 2**25+1)):
        v = 1-p
        for j in (1, 2, 31, 63, 64):
            assert v**j + eps < v**(j-1) and v**j - eps > v**(j+1)
            for side in (-1, 1):
                bill = Counter()
                value = v**j + side*eps
                found = gap(p, 64, uniform=RationalMark(value), bill=bill)
                assert found == (j if side < 0 else j-1)
                peak = max(peak, bill["peak_precision_bits"])
                checks += 1
    assert peak > 320

    population = 1 << 384
    p = Fraction(1, population)
    # log(1/(1-p)) lies between its two-term logarithm series and that series
    # plus the explicitly bounded tail. This identifies the median gap even
    # though the exact power's denominator could have 2**384 exponents.
    d_lo = p+p*p/2
    d_hi = d_lo+p**3/(3*(1-p))
    lower, upper = log_bounds
    rank = int(lower/d_hi)
    assert rank == int(upper/d_lo)
    bill = Counter()
    returned = gap(p, population, uniform=RationalMark(Fraction(1, 2)), bill=bill)
    assert returned == rank
    return dict(outward_power_checks=enclosures, near_boundary_decisions=checks,
                near_boundary_peak_bits=peak, huge_population_bits=population.bit_length(),
                huge_median_gap=str(rank), huge_precision_bits=bill["peak_precision_bits"],
                huge_integer_multiplies=bill["integer_multiplies"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    logs = log_two()
    result = dict(checked_forest=check_forest(), complement_ranks=check_ranks(),
                  gap_inverse=check_gaps(logs), heavy_table=check_heavy_table(logs),
                  stopped_law=check_stops())
    print(json.dumps(result, sort_keys=True, indent=2))
