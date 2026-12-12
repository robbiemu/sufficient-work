"""Exact small examples for the shallow-superset and stopped-sampling proof."""

import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import prod


def ranges_from_sizes(sizes):
    first = 0
    for size in sizes:
        yield range(first, first + size)
        first += size


def sign(value):
    return int(value > 0) - int(value < 0)


def quota_check():
    groups = list(ranges_from_sizes([7, 3, 12, 4, 11, 6, 10, 5]))
    n = sum(map(len, groups))
    size = 31
    quotas = [size * len(group) // n for group in groups]
    extra = size - sum(quotas)
    fractional = [j for j, group in enumerate(groups) if size * len(group) % n]
    for j in fractional[:extra]:
        quotas[j] += 1
    chosen = {i for group, count in zip(groups, quotas) for i in group[:count]}
    assert len(chosen) == size
    weight_error = sum(
        abs(F(len(group), n) - F(count, size)) for group, count in zip(groups, quotas)
    )
    assert weight_error <= F(len(groups), size)
    # Repeated physical coordinates and zero signs are both present.
    points = [(i // 3, (i // 5) % 6) for i in range(n)]
    forms = [(1, 0, -x) for x in (0, 3, 6, 9, 12, 15, 18)]
    forms += [(0, 1, -y) for y in (1, 2, 4)]
    forms += [(1, -2, -x) for x in (0, 3, 6)]
    pairs = 0
    boolean_ranges = 0
    maximum = F(0)
    for pair in combinations_with_replacement(forms, 2):
        labels = [
            tuple(sign(a * x + b * y + c) for a, b, c in pair) for x, y in points
        ]
        atoms = sorted(set(labels))
        full = Counter(labels)
        sample = Counter(labels[i] for i in chosen)
        mixed = sum(
            len(group) for group in groups if len({labels[i] for i in group}) > 1
        )
        for mask in range(1 << len(atoms)):
            selected = [atom for j, atom in enumerate(atoms) if mask & (1 << j)]
            error = abs(
                F(sum(sample[a] for a in selected), size)
                - F(sum(full[a] for a in selected), n)
            )
            maximum = max(maximum, error)
            assert error <= F(mixed, n) + weight_error
            boolean_ranges += 1
        pairs += 1
    return {
        "population": n, "sample": size, "groups": len(groups),
        "quotas": quotas, "affine_pairs": pairs, "boolean_ranges": boolean_ranges,
        "maximum_absolute_error": str(maximum),
    }


class ToyTree:
    """A directly stored one-dimensional partition used only for the fixtures."""

    def __init__(self, ordered, start, stop):
        self.start = start
        self.stop = stop
        self.low = ordered[start][0]
        self.high = ordered[stop - 1][0]
        length = stop - start
        self.children = []
        self.sample_slots = []
        if length <= 12:
            return
        self.sample_slots = [
            start + (2 * j + 1) * length // 24 for j in range(12)
        ]
        boundaries = [start + j * length // 4 for j in range(5)]
        self.children = [
            ToyTree(ordered, left, right)
            for left, right in zip(boundaries, boundaries[1:])
        ]

    def search(self, ordered, direction, threshold, spans, witnesses):
        def matches(slot):
            point, _ = ordered[slot]
            return direction * point >= threshold

        def emit(left, right, witness):
            spans.append((left, right))
            witnesses.append(ordered[witness][1])

        if not self.children:
            for slot in range(self.start, self.stop):
                if matches(slot):
                    emit(slot, slot + 1, slot)
            return
        sample_hits = [slot for slot in self.sample_slots if matches(slot)]
        if 4 * len(sample_hits) > len(self.sample_slots):
            emit(self.start, self.stop, sample_hits[0])
            return
        for child in self.children:
            signs = [direction * point >= threshold for point in (child.low, child.high)]
            if all(signs):
                emit(child.start, child.stop, child.start)
            elif any(signs):
                child.search(ordered, direction, threshold, spans, witnesses)


def toy_search(tree, ordered, direction, threshold):
    spans, witnesses = [], []
    tree.search(ordered, direction, threshold, spans, witnesses)
    for (left, right), (next_left, _) in zip(spans, spans[1:]):
        assert left < right <= next_left
    ids = {ordered[i][1] for left, right in spans for i in range(left, right)}
    return ids, witnesses


def geometry_check():
    queries = 0
    bisections = 0
    false_positive_queries = 0
    largest_inflation = F(0)
    for n in (1, 12, 13, 31, 32, 64, 79):
        ordered = sorted((F((19 * i) % 31 - 15, 3), i) for i in range(n))
        tree = ToyTree(ordered, 0, n)
        values = sorted({point for point, _ in ordered})
        cuts = {values[0] - 1, values[-1] + 1, F(0), *values}
        cuts.update((a + b) / 2 for a, b in zip(values, values[1:]))
        points = dict((i, point) for point, i in ordered)
        for direction, threshold in product((-1, 0, 1), sorted(cuts)):
            actual = {i for point, i in ordered if direction * point >= threshold}
            allowed, witnesses = toy_search(tree, ordered, direction, threshold)
            assert actual <= allowed and len(allowed) <= 8 * len(actual)
            assert bool(witnesses) == bool(actual) and set(witnesses) <= actual
            if actual:
                largest_inflation = max(largest_inflation, F(len(allowed), len(actual)))
            if allowed != actual:
                false_positive_queries += 1
            queries += 1
        for direction in (-1, 0, 1):
            lo, hi = F(-8), F(8)
            while hi - lo >= F(1, 3):
                middle = (hi + lo) / 2
                allowed, _ = toy_search(tree, ordered, direction, middle)
                if allowed:
                    lo = middle
                else:
                    hi = middle
            _, witnesses = toy_search(tree, ordered, direction, lo)
            assert direction * points[witnesses[0]] == max(direction * x for x in values)
            bisections += 1
    assert false_positive_queries > 0
    return {
        "prefixes": 7, "closed_queries": queries, "queries_with_false_positives":
        false_positive_queries, "largest_cardinality_ratio": str(largest_inflation),
        "maxima_from_witnesses": bisections,
    }


def caps_for(p):
    n = len(p)
    levels = n.bit_length()
    gamma = F(1, 2**levels)
    caps = [gamma] * n
    for k in range(levels + 1):
        threshold = F(1, 2**k)
        true = {i for i, prob in enumerate(p) if prob >= threshold}
        # Each contiguous two-row group is emitted whenever it contains a true row.
        allowed = {i for i in range(n) if i in true or (i ^ 1) in true}
        assert true <= allowed and len(allowed) <= 2 * len(true)
        for i in allowed:
            caps[i] = max(caps[i], min(F(1), 2 * threshold))
    assert all(pi <= ci for pi, ci in zip(p, caps))
    assert sum(caps) <= 1 + 16 * sum(p)
    return tuple(caps)


def mark_bands(cuts, lo=F(0), hi=F(1)):
    ends = sorted({lo, hi, *(x for x in cuts if lo < x < hi)})
    return [(right, right - left) for left, right in zip(ends, ends[1:])]


def second_requests(first_hits):
    a, b = first_hits
    return tuple(([1] if a else []) + ([3] if not b else []))


def hit_lists(marks, probabilities, requests):
    return tuple(
        tuple(i for i, mark in enumerate(marks)
              if mark is not None and mark <= probabilities[j][i])
        for j in requests
    )


def complete_law(probabilities, caps, modulus):
    n = len(probabilities[0])
    first = (0, 2)
    law = defaultdict(F)
    options = []
    for i in range(n):
        cuts = [row[i] for row in (*probabilities, *caps)]
        if modulus:
            options.append([(F(j, modulus), F(1, modulus)) for j in range(1, modulus + 1)])
        else:
            options.append(mark_bands(cuts))
    for outcome in product(*options):
        marks = tuple(mark for mark, _ in outcome)
        mass = prod(prob for _, prob in outcome)
        first_hits = hit_lists(marks, probabilities, first)
        first_proposed = tuple(
            i for i in range(n) if any(marks[i] <= caps[j][i] for j in first)
        )
        second = second_requests(first_hits)
        next_proposed = tuple(
            i for i in range(n) if i not in first_proposed and
            any(marks[i] <= caps[j][i] for j in second)
        )
        key = (first_proposed, first_hits, second, next_proposed,
               hit_lists(marks, probabilities, second))
        law[key] += mass
    return dict(law)


def lazy_stage(probabilities, caps, requests, earlier):
    per_row = []
    for i, (old_mark, old_cap) in enumerate(earlier):
        cap = max([old_cap, *(caps[j][i] for j in requests)])
        if old_mark is not None or cap == old_cap:
            per_row.append([((old_mark, cap), False, F(1))])
            continue
        choices = []
        if cap < 1:
            choices.append(((None, cap), False, (1 - cap) / (1 - old_cap)))
        cuts = [row[i] for row in probabilities]
        for mark, width in mark_bands(cuts, old_cap, cap):
            choices.append(((mark, cap), True, width / (1 - old_cap)))
        assert sum(weight for _, _, weight in choices) == 1
        per_row.append(choices)
    for batch in product(*per_row):
        state = tuple(item for item, _, _ in batch)
        proposed = tuple(i for i, (_, new, _) in enumerate(batch) if new)
        hits = hit_lists([mark for mark, _ in state], probabilities, requests)
        yield state, proposed, hits, prod(weight for _, _, weight in batch)


def stopped_check(modulus):
    # The fourth row is window-only. Its cap may inflate the third pool row.
    a = (F(1, 4), F(1, 64), F(1, 32), F(1, 8))
    b = (F(1, 32), F(1, 8), F(1, 2), F(1, 16))
    full_p = (a, tuple(2 * x for x in a), b, tuple(2 * x for x in b))
    full_c = tuple(caps_for(row) for row in full_p)

    def pool_rows(table):
        if modulus:
            return tuple(tuple(F(int(modulus*x), modulus) for x in row[:3]) for row in table)
        return tuple(row[:3] for row in table)

    p, c = pool_rows(full_p), pool_rows(full_c)
    direct = complete_law(p, c, modulus)
    lazy = defaultdict(F)
    initial = ((None, F(0)),) * 3
    for state, first_batch, first_hits, first_mass in lazy_stage(p, c, (0, 2), initial):
        second = second_requests(first_hits)
        for _, new_batch, second_hits, next_mass in lazy_stage(p, c, second, state):
            key = (first_batch, first_hits, second, new_batch, second_hits)
            lazy[key] += first_mass * next_mass
    assert direct == dict(lazy) and sum(direct.values()) == 1
    proposals, hits = F(0), F(0)
    choices = set()
    for (first_batch, first_hits, reached, new_batch, second_hits), mass in direct.items():
        choices.add(reached)
        proposals += mass * (len(first_batch) + len(new_batch))
        hits += mass * len(set().union(*first_hits, *second_hits))
    assert len(choices) == 4 and proposals > hits
    # A deliberately loose nonuniform cap still obeys the aggregate moment bound.
    aggregate_a = 16
    x = 1 + F(1, 4 * aggregate_a)
    slope = 1 + 4 * aggregate_a
    assert x**(1-slope) < F(1, 2)
    for pj, cj in zip(p, c):
        terms = [
            (1-ci) + (ci-pi)*x + pi*x**(1-slope) for pi, ci in zip(pj, cj)
        ]
        assert all(term > 0 for term in terms)
        centered = (x-1)*sum(cj) + (x**(1-slope)-x)*sum(pj)
        assert sum(term-1 for term in terms) == centered
        assert centered <= F(1, 4) + F(1, 4*aggregate_a) + (F(1, 4) if modulus else 0)
    return {
        "transcripts": len(direct), "second_stage_schedules": len(choices),
        "total_mass": "1", "expected_proposals": str(proposals),
        "expected_distinct_hits": str(hits),
    }


def boundary_checks():
    deficient = 1 - (1-F(1,2))*(1-F(1,4))*(1-F(1,4))
    assert deficient == F(23,32) < F(3,4)
    loose_ratios = []
    for depth in (8, 32, 128):
        p = (F(1), F(1, 2**depth))
        c = caps_for(p)
        assert c == (1, 1)
        loose_ratios.append(str(c[1]/p[1]))
    tests = 0
    for heads, a in product((1, 2, 17), (2, 16, 240)):
        k0 = heads * 2**18
        kprime = (a + 1) * k0
        for mass in (F(1), F(7, 4), F(1025), F(2**30+1)):
            for upper in (mass, (a*mass+1 + mass)/2, a*mass+1):
                goal = upper / kprime
                exponent = goal.numerator.bit_length() - goal.denominator.bit_length()
                tau = F(2)**exponent
                if tau < goal:
                    tau *= 2
                assert goal <= tau < 2*goal
                assert mass/kprime <= tau < 2*mass/k0
                assert mass/tau <= kprime
                tests += 1
    continuous = F(2*(16+4096), 2**18)
    finite = F(2*(16+75**2), 2**18)
    assert continuous < F(1,20) and finite < F(45,1000)
    return {
        "unshifted_union": str(deficient), "required_probability": "3/4",
        "cap_to_true_ratios": loose_ratios, "threshold_cases": tests,
        "continuous_group_failure_upper": str(continuous),
        "finite_group_failure_upper": str(finite),
    }


if __name__ == "__main__":
    receipt = {
        "quota_sample": quota_check(), "geometry": geometry_check(),
        "continuous_stopped_law": stopped_check(None), "finite_8_stopped_law": stopped_check(8),
        "boundaries": boundary_checks(),
    }
    print(json.dumps(receipt, indent=2, sort_keys=True))
