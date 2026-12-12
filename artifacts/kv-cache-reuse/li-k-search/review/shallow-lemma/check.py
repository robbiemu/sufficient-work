"""Exact finite checks for the representative and shallow-gate lemmas."""

from fractions import Fraction
from itertools import accumulate, product
import json


def quotas(sizes, length):
    total = sum(sizes)
    result = [length * size // total for size in sizes]
    needed = length - sum(result)
    positive = [i for i, size in enumerate(sizes) if length * size % total]
    for i in positive[:needed]:
        result[i] += 1
    assert sum(result) == length
    assert all(abs(q * total - length * s) < total and q <= s
               for q, s in zip(result, sizes))
    return result


def exhaustive_rounding():
    sizes = (1, 2, 3, 4)
    total = sum(sizes)
    start = list(accumulate((0,) + sizes))[:-1]
    masks = [((1 << s) - 1) << x for s, x in zip(sizes, start)]
    cases = allocations = empty = 0
    for length in range(1, total):
        options = [range(length * s // total, (length * s + total - 1) // total + 1)
                   for s in sizes]
        for counts in product(*options):
            if sum(counts) != length:
                continue
            allocations += 1
            empty += 0 in counts
            selected = sum(((1 << q) - 1) << x for q, x in zip(counts, start))
            variation = sum(abs(q * total - length * s) for q, s in zip(counts, sizes))
            for pattern in range(1 << total):
                mixed = sum(s for s, mask in zip(sizes, masks)
                            if 0 < (pattern & mask) < mask)
                discrepancy = abs((selected & pattern).bit_count() * total
                                  - pattern.bit_count() * length)
                assert discrepancy <= mixed * length + variation
                cases += 1
    return {"allocations": allocations, "allocations_with_zero_quota": empty,
            "allocation_range_pairs": cases}


def truncated_line_tree(rows, depth, raw_limit):
    internal, groups = [], []

    def descend(points, path):
        if len(points) <= raw_limit:
            groups.extend(((p,), path) for p in points)
            return
        if len(path) == depth:
            groups.append((points, path))
            return
        capacity = len(points) // 8
        assert capacity >= 2
        left = capacity // 2
        right = capacity - left
        outside = points[:left] + points[-right:]
        middle = points[left:-right]
        chunks = [middle[:1]] + [middle[j:j + capacity]
                                 for j in range(1, len(middle), capacity)]
        # Work on the relative line. Only the exceptional group has no cell.
        children = [(None, outside)] + [((12 * c[0] - 4, 12 * c[-1] + 4), c)
                                         for c in chunks]
        internal.append((points, children))
        for cell, child in children:
            descend(child, path + (cell,))

    descend(rows, ())
    assert sorted(p for group, _ in groups for p in group) == list(rows)
    return internal, groups


def largest_interval_union(weights, max_intervals):
    # Best sum over at most k disjoint intervals of an ordered finite ground set.
    ending = [-1 - sum(abs(w) for w in weights)] * (max_intervals + 1)
    best = [0] * (max_intervals + 1)
    for weight in weights:
        for k in range(max_intervals, 0, -1):
            ending[k] = max(ending[k] + weight, best[k - 1] + weight)
            best[k] = max(best[k], ending[k])
    return best[-1]


def check_interval_optimization():
    checked = 0
    for weights in product((-1, 0, 1), repeat=5):
        # Brute-force every binary membership vector and count its one-runs.
        options = []
        for bits in product((0, 1), repeat=len(weights)):
            runs = sum(b and (i == 0 or not bits[i - 1]) for i, b in enumerate(bits))
            options.append((runs, sum(w * b for w, b in zip(weights, bits))))
        for k in (1, 2, 3):
            assert largest_interval_union(weights, k) == max(v for n, v in options if n <= k)
            checked += 1
    return checked


def relative_open_cells():
    cells = [(None, None), (None, 0), (0, None), (-2, 1), (0, 0), (2, 2)]
    counts = {"accept": 0, "reject": 0, "split": 0, "identically_zero": 0}
    for (lo, hi), slope, intercept in product(cells, range(-3, 4), range(-4, 5)):
        if not slope or lo == hi and lo is not None:
            value = slope * (lo or 0) + intercept
            signs = {(value > 0) - (value < 0)}
        else:
            root = Fraction(-intercept, slope)
            below = lo is None or lo < root
            above = hi is None or hi > root
            signs = ({-1 if slope > 0 else 1} if below else set())
            if above:
                signs.add(1 if slope > 0 else -1)
            if below and above:
                signs.add(0)
        if 0 in signs and len(signs) > 1:
            assert signs == {-1, 0, 1}
        if -1 not in signs:
            assert all(s >= 0 for s in signs)
            counts["accept"] += 1
        elif 1 not in signs:
            assert signs == {-1}
            counts["reject"] += 1
        else:
            counts["split"] += 1
        counts["identically_zero"] += signs == {0}
    # Replacing the open ray by its closure would make that rejection incorrect:
    # f(x)=-x on [0,+infinity) has no positive side, but row x=0 qualifies.
    closed_ray_rows = (0, 1)
    assert not any(-x > 0 for x in closed_ray_rows)
    assert any(-x < 0 for x in closed_ray_rows) and any(-x >= 0 for x in closed_ray_rows)
    return counts


def line_fixture():
    m, length, r, dimension = 512, 384, 3, 2
    depth = 2
    rows = tuple(range(m))
    internal, groups = truncated_line_tree(rows, depth, raw_limit=3)
    sizes = [len(group) for group, _ in groups]
    allocation = quotas(sizes, length)
    sample = {p for (group, _), q in zip(groups, allocation) for p in group[:q]}
    assert len(sample) == length
    critical = {12 * i for i in rows}
    for points, children in internal:
        for cell, child in children:
            assert 8 * len(child) <= len(points)
            if cell is not None:
                critical.update(cell)
    critical = sorted(critical)
    cuts = set(critical) | {(a + b) // 2 for a, b in zip(critical, critical[1:])}
    cuts.update([critical[0] - 1, critical[-1] + 1])
    worst_mixed = worst_uncertain = dense = sparse = threshold_ties = 0

    def uncertain(cell, cut):
        return cell is None or cell[0] < cut < cell[1]

    for cut in cuts:
        for points, children in internal:
            active = [child for cell, child in children if uncertain(cell, cut)]
            assert len(active) <= 2 and 2 * sum(map(len, active)) <= len(points)
        mixed = active_mass = 0
        for group, path in groups:
            entire_path = all(uncertain(cell, cut) for cell in path)
            if len(path) == depth and entire_path:
                active_mass += len(group)
            if len(group) > 1 and 12 * group[0] <= cut <= 12 * group[-1]:
                assert len(path) == depth and entire_path
                mixed += len(group)
        assert mixed <= active_mass and active_mass * 2**depth <= m
        worst_mixed = max(worst_mixed, mixed)
        worst_uncertain = max(worst_uncertain, active_mass)
        for orient in (1, -1):
            s = sum(orient * (12 * i - cut) >= 0 for i in sample)
            population = sum(orient * (12 * i - cut) >= 0 for i in rows)
            if s * r > length:
                dense += 1
                assert 4 * r * population > 3 * m
            else:
                sparse += 1
                strict = sum(orient * (12 * i - cut) > 0 for i in sample)
                assert strict * r <= length
                threshold_ties += s * r == length and strict < s

    # On a line, a Boolean function of a affine ternary signs has at most a+1
    # true intervals. The integer DP maximizes over that entire larger family.
    forms = r * (2 * dimension + 1)
    signed = [m * (i in sample) - length for i in rows]
    largest = max(largest_interval_union(signed, forms + 1),
                  largest_interval_union([-w for w in signed], forms + 1))
    bound = Fraction(largest, length * m)
    assert bound <= Fraction(1, 4 * r)
    assert threshold_ties > 0
    return {"rows": m, "sample": length, "final_groups": len(groups),
            "raw_singletons_before_depth": sum(len(path) < depth for _, path in groups),
            "oriented_cut_traces": 2 * len(cuts), "largest_mixed_mass": str(Fraction(worst_mixed, m)),
            "largest_entirely_uncertain_mass": str(Fraction(worst_uncertain, m)),
            "dense_traces": dense, "sparse_traces": sparse,
            "exact_shallow_threshold_with_tied_sample": threshold_ties,
            "boolean_affine_forms": forms, "union_interval_limit": forms + 1,
            "maximum_interval_union_discrepancy": str(bound)}


def exceptional_and_witness():
    # Repeated physical keys, distinct after the ID lift. The strict range
    # x>0 has 33 rows. The closed range -x>=0 has 35 rows, all on its boundary.
    m, length, r = 68, 64, 4
    keys = [1] * 33 + [0] * 35
    sample = tuple(range(32)) + tuple(range(33, 65))
    ordinary = [2 if x else 1 for x in keys]
    assert len(set(zip(keys, range(m)))) == m
    assert Fraction(m - length, m) <= Fraction(1, 4 * r)
    sample_cap, full_cap, exceptional_cap = 2 * length // r, (2 * m + r - 1) // r, (m + r - 1) // r
    assert max(sum(ordinary[i] == j for i in sample) for j in (1, 2)) == sample_cap
    worst = Fraction(0)
    for mask in range(1 << r):
        labels = {j + 1 for j in range(r) if mask & (1 << j)}
        pop = sum(j in labels for j in ordinary)
        empirical = sum(ordinary[i] in labels for i in sample)
        worst = max(worst, abs(Fraction(pop, m) - Fraction(empirical, length)))
        assert pop <= len(labels) * full_cap + exceptional_cap
    required = sum(max(0, ordinary.count(j) - full_cap) for j in (1, 2))
    assert required == 1 and required <= exceptional_cap
    witness = next(i for i in sample if -keys[i] >= 0)
    assert sum(-keys[i] >= 0 for i in sample) * r > length
    assert -keys[witness] == 0 and -keys[0] < 0
    return {"sample": length, "population": m, "maximum_subunion_discrepancy": str(worst),
            "all_ranges_total_variation": str(Fraction(m - length, m)),
            "ordinary_capacity": full_cap, "unavoidable_exceptional_rows": required,
            "closed_boundary_hits": keys.count(0), "closed_boundary_sample_hits": 32,
            "dense_span_first_slot_is_a_true_witness": False, "sample_witness_is_a_tie": True}


if __name__ == "__main__":
    print(json.dumps({"interval_optimization_crosschecks": check_interval_optimization(),
                      "line_fixture": line_fixture(), "quota_exhaustion": exhaustive_rounding(),
                      "relative_open_cells": relative_open_cells(),
                      "transfer_and_witness": exceptional_and_witness()}, indent=2, sort_keys=True))
