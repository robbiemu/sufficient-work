"""Finite checks for the allocation and address-span parts of proof.md.

Run with Python's standard library from the checkout root:

    python3 -B artifacts/kv-cache-reuse/li-k-search/partition/check.py

The small test uses explicit intervals. It exercises the allocation and query
interfaces independently of the dimension-dependent quantifier elimination.
"""

from collections import Counter, defaultdict, deque
from itertools import combinations_with_replacement, product


def transport(types, ordinary, capacities):
    """Return a label per key, or None when the capacities cannot cover them."""
    supply = Counter(types)
    source, sink = "source", "sink"
    edges = defaultdict(dict)

    def add_edge(left, right, capacity):
        edges[left][right] = capacity
        edges[right][left] = 0

    for mask, count in supply.items():
        type_node = ("type", mask)
        add_edge(source, type_node, count)
        for label in range(ordinary + 1):
            if label == ordinary or (mask >> label) & 1:
                add_edge(type_node, ("label", label), count)
    for label, capacity in enumerate(capacities):
        add_edge(("label", label), sink, capacity)

    total = 0
    while total < len(types):
        previous = {source: None}
        queue = deque([source])
        while queue and sink not in previous:
            left = queue.popleft()
            for right, available in edges[left].items():
                if available and right not in previous:
                    previous[right] = left
                    queue.append(right)
        if sink not in previous:
            return None
        path = []
        right = sink
        while right != source:
            left = previous[right]
            path.append((left, right))
            right = left
        take = min(edges[left][right] for left, right in path)
        for left, right in path:
            edges[left][right] -= take
            edges[right][left] += take
        total += take

    labels = defaultdict(list)
    for mask in supply:
        for label in range(ordinary + 1):
            count = edges[("label", label)].get(("type", mask), 0)
            labels[mask].extend([label] * count)
    return [labels[mask].pop() for mask in types]


def hall(types, ordinary, capacities):
    for subset in range(1 << ordinary):
        restricted = sum((mask & ~subset) == 0 for mask in types)
        available = capacities[ordinary] + sum(
            capacities[j] for j in range(ordinary) if (subset >> j) & 1
        )
        if restricted > available:
            return False
    return True


def check_transport():
    ordinary = 3
    tested = 0
    for size in range(5):
        for types in combinations_with_replacement(range(1 << ordinary), size):
            for capacities in product(range(3), repeat=ordinary + 1):
                assignment = transport(types, ordinary, capacities)
                assert (assignment is not None) == hall(types, ordinary, capacities)
                if assignment is not None:
                    used = Counter(assignment)
                    assert all(used[j] <= limit for j, limit in enumerate(capacities))
                    assert all(
                        j == ordinary or (mask >> j) & 1
                        for j, mask in zip(assignment, types)
                    )
                tested += 1
    return tested


def check_spans():
    # A repeated boundary key has different signed values at its two addresses.
    xs = [4, 3, 6, 5, 1, 2, 7, 8, 7]
    values = [11, -9, 3, 7, 5, -4, 13, -17, -19]
    runs = defaultdict(list)
    for address, x in enumerate(xs):
        runs[x].append(address)
    keys = list(runs)
    ordinary = 4
    intervals = [(0, 7), (2, 7), None, None]
    types = [
        sum(1 << j for j, endpoints in enumerate(intervals)
            if endpoints is not None and endpoints[0] < x < endpoints[1])
        for x in keys
    ]
    assignment = transport(types, ordinary, [4, 4, 4, 4, 2])
    assert assignment is not None
    blocks = defaultdict(list)
    for x, label in zip(keys, assignment):
        blocks[label].append(x)

    permutation = []
    starts = {}
    for label in sorted(blocks):
        for x in blocks[label]:
            starts[x] = len(permutation)
            permutation.extend(runs[x])
    assert sorted(permutation) == list(range(len(xs)))

    queries = 0
    for q, threshold in product((-5, -1, 0, 1, 3), range(-40, 41)):
        def affine(x):
            return 2 * q * x - (2 * threshold - 1)

        spans = []
        for label in sorted(blocks):
            group = blocks[label]
            if label != ordinary:
                # On a relatively open interval an affine function has a
                # strictly positive (negative) point iff its max (min) over
                # the two endpoints is strictly positive (negative).
                signs = [affine(x) for x in intervals[label]]
                positive = max(signs) > 0
                negative = min(signs) < 0
                if not positive:
                    continue
                if not negative:
                    end = starts[group[-1]] + len(runs[group[-1]])
                    spans.append((starts[group[0]], end))
                    continue
            for x in group:
                if affine(x) > 0:
                    spans.append((starts[x], starts[x] + len(runs[x])))
        assert all(right <= next_left for (_, right), (next_left, _) in zip(spans, spans[1:]))
        matches = [i for left, right in spans for i in permutation[left:right]]
        direct = [i for i, x in enumerate(xs) if q * x >= threshold]
        assert sorted(matches) == direct
        assert sum(values[i] for i in matches) == sum(values[i] for i in direct)
        queries += 1
    return queries


if __name__ == "__main__":
    print(f"{check_transport()} Hall/flow cases and {check_spans()} span/sum queries passed")
