"""Independent checks for the partition review. Run this file with Python 3."""

from collections import Counter
from ctypes import CDLL, c_char_p, c_void_p
from ctypes.util import find_library
from dataclasses import dataclass
from functools import cache
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path


def check_selected_ray():
    """Run the six SMT-LIB counterexample searches through the Z3 C API."""
    z3 = CDLL(find_library("z3") or "libz3.so")
    signatures = [
        ("Z3_mk_config", [], c_void_p),
        ("Z3_mk_context", [c_void_p], c_void_p),
        ("Z3_eval_smtlib2_string", [c_void_p, c_char_p], c_char_p),
        ("Z3_get_full_version", [], c_char_p),
        ("Z3_del_context", [c_void_p], None),
        ("Z3_del_config", [c_void_p], None),
    ]
    for name, args, result in signatures:
        function = getattr(z3, name)
        function.argtypes, function.restype = args, result
    script = Path(__file__).with_name("selected-ray.smt2").read_bytes()
    config = z3.Z3_mk_config()
    context = z3.Z3_mk_context(config)
    try:
        answers = z3.Z3_eval_smtlib2_string(context, script).decode().split()
        assert answers == ["unsat"] * 6, answers
        return {"unsat": len(answers), "version": z3.Z3_get_full_version().decode()}
    finally:
        z3.Z3_del_context(context)
        z3.Z3_del_config(config)


@cache
def has_assignment(types, capacities):
    """Direct exhaustive assignment of keys. Ordinary labels are 0, 1, 2."""
    if not types:
        return True
    first = types[0]
    for label, available in enumerate(capacities):
        if available == 0 or (label < 3 and not first & (1 << label)):
            continue
        new_capacities = list(capacities)
        new_capacities[label] -= 1
        if has_assignment(types[1:], tuple(new_capacities)):
            return True
    return False


@cache
def restricted_counts(types):
    return tuple(sum(mask & ~subset == 0 for mask in types) for subset in range(8))


def check_sample_transfer():
    counts = Counter()
    for population in combinations_with_replacement(range(8), 6):
        large = restricted_counts(population)
        ordinary = has_assignment(population, (4, 4, 4))
        for sample in sorted(set(combinations(population, 3))):
            if not has_assignment(sample, (2, 2, 2)):
                continue
            if any(full > 2 * empirical + 2
                   for full, empirical in zip(large, restricted_counts(sample))):
                continue
            assert has_assignment(population, (4, 4, 4, 2))
            counts["passing_population_sample_types"] += 1
            if not ordinary and 0 not in population:
                counts["covered_population_needing_exception"] += 1
    assert counts["covered_population_needing_exception"] > 0
    assert not has_assignment((1, 1, 1, 1, 1, 2), (4, 4, 4))
    assert has_assignment((1, 1, 1, 1, 1, 2), (4, 4, 4, 2))
    return dict(counts)


def check_random_tapes():
    tapes = 0
    for size in (3, 5, 6, 8, 9, 15):
        domain = 1 << (size - 1).bit_length()
        outcomes = Counter()
        for tape in product(range(domain), repeat=4):
            outcomes[next((word for word in tape if word < size), None)] += 1
        assert len({outcomes[i] for i in range(size)}) == 1
        assert outcomes[None] == (domain - size) ** 4
        tapes += sum(outcomes.values())
    for p, q in ((3, 4), (7, 8), (255, 256)):
        for t in (1, 2, 5):
            r = 3 * 2 ** (q * t)
            k = 2 ** (p * t - 1) - 1
            assert (2 * (k + 1)) ** q * 3**p == r**p
    # Six distinct point IDs with fixed incidence types. The all-ones index
    # tape forces every capped round to reject. Search the same finite set
    # of ordered tuples that the fallback has to cover.
    population = (1, 1, 1, 1, 1, 2)
    size = len(population)
    length = 3
    words_per_index = (8 * length - 1).bit_length()
    max_rounds = (length + 3) * (size - 1).bit_length()
    all_ones = (1 << (size - 1).bit_length()) - 1
    for _ in range(max_rounds):
        assert all(all_ones >= size for _ in range(words_per_index))
    for examined, indices in enumerate(product(range(size), repeat=length), 1):
        if len(set(indices)) != length:
            continue
        types = tuple(population[i] for i in indices)
        if has_assignment(types, (2, 2, 2)) and has_assignment(population, (4, 4, 4, 2)):
            break
    else:
        raise AssertionError("The finite fallback failed to find a valid sample")
    assert indices == (0, 1, 5)
    return {"finite_index_tapes": tapes, "exact_exponent_identities": 9,
            "forced_failed_rounds": max_rounds, "fallback_tuples_examined": examined}


@dataclass
class Node:
    start: int
    end: int
    value_sum: int
    children: list
    runs: list


def build_block(rows, keys, values):
    by_key = {}
    for row in rows:
        by_key.setdefault(keys[row], []).append(row)
    permutation = []

    def build(xs):
        start = len(permutation)
        runs, children = [], []
        if len(xs) <= 3:
            for x in reversed(xs):
                begin = len(permutation)
                permutation.extend(by_key[x])
                total = sum(values[row] for row in by_key[x])
                runs.append((x, begin, len(permutation), total))
            value_sum = sum(run[3] for run in runs)
        else:
            exceptional = xs[2::5]
            ordinary = [x for i, x in enumerate(xs) if i % 5 != 2]
            groups = []
            for i in range(3):
                group = ordinary[i*len(ordinary)//3:(i+1)*len(ordinary)//3]
                if group:
                    # Doubled endpoints. The first and last intervals are rays.
                    low = None if i == 0 else 2 * group[0] - 1
                    high = None if i == 2 else 2 * group[-1] + 1
                    groups.append(((low, high), group))
            for interval, group in [groups[-1], (None, exceptional), *groups[:-1]]:
                children.append((interval, build(group)))
            value_sum = sum(node.value_sum for _, node in children)
        return Node(start, len(permutation), value_sum, children, runs)

    root = build(sorted(by_key))
    reverse = {row: index for index, row in enumerate(permutation)}
    assert set(permutation) == set(rows) and len(permutation) == len(rows)
    for row in rows:
        assert permutation[reverse[row]] == row
    return root, permutation


def has_positive(interval, slope, constant):
    if slope == 0:
        return constant > 0
    boundary = interval[1] if slope > 0 else interval[0]
    return boundary is None or slope * boundary + 2 * constant > 0


def query_block(root, qx, qy, threshold, stats):
    # The data lie on the affine line (x, 3*x-2).
    slope = 2 * (qx + 3 * qy)
    constant = 1 - 2 * (threshold + 2 * qy)
    terms = []

    def visit(node):
        for x, start, end, value_sum in node.runs:
            if slope * x + constant > 0:
                terms.append((start, end, value_sum))
        for interval, child in node.children:
            if interval is None:
                stats["exception_recursions"] += 1
                visit(child)
                continue
            positive = has_positive(interval, slope, constant)
            negative = has_positive(interval, -slope, -constant)
            assert positive or negative
            if positive and negative:
                stats["ordinary_recursions"] += 1
                visit(child)
            elif positive:
                stats["whole_children"] += 1
                terms.append((child.start, child.end, child.value_sum))
    visit(root)
    return terms


def check_forest():
    count = 159
    keys = [((i * 37) % 67) - 33 if i % 5 else 7 for i in range(count)]
    max_bf16_units = 255 * 2**253
    values = [[1, -1, max_bf16_units, -max_bf16_units, 0][i % 5]
              for i in range(count)]
    queries = list(product((-3, 0, 1), (-1, 0, 2), range(-70, 71, 7)))
    huge = 1 << 4095
    queries.extend(((huge, 0, 7 * huge), (huge, 0, 7 * huge + 1),
                    (-3 * huge, huge, -2 * huge), (-3 * huge, huge, 1 - 2 * huge)))
    forest = {}
    builds = Counter()
    stats = Counter()
    for end in range(1, count + 1):
        size = 1
        while size in forest:
            del forest[size]
            size *= 2
        start = end - size
        block = range(start, end)
        builds.update(block)
        forest[size] = (start, build_block(block, keys, values))
        if end not in (15, 31, 32, 63, 64, 95, 127, 128, 159):
            continue
        for qx, qy, threshold in queries:
            expected = [i for i in range(end)
                        if qx * keys[i] + qy * (3 * keys[i] - 2) >= threshold]
            recovered, spans = [], []
            summary = 0
            for base, (root, permutation) in sorted(forest.values()):
                for left, right, subtotal in query_block(root, qx, qy, threshold, stats):
                    assert subtotal == sum(values[i] for i in permutation[left:right])
                    spans.append((base + left, base + right))
                    recovered.extend(permutation[left:right])
                    summary += subtotal
            assert all(x[1] <= y[0] for x, y in zip(spans, spans[1:]))
            assert sorted(recovered) == expected
            assert sum(right - left for left, right in spans) == len(expected)
            assert summary == sum(values[i] for i in expected)
            stats["forest_queries"] += 1
    assert max(builds.values()) <= count.bit_length()
    assert stats["exception_recursions"] and stats["ordinary_recursions"]
    stats["max_builds_of_a_row"] = max(builds.values())
    return dict(stats)


if __name__ == "__main__":
    print(json.dumps({
        "forest": check_forest(),
        "random_and_potential": check_random_tapes(),
        "sample_transfer": check_sample_transfer(),
        "selected_ray": check_selected_ray(),
    }, indent=2, sort_keys=True))
