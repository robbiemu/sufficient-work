"""Exact word-bank replay for a growing signed sequence and integer sharp cases."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from math import ceil
import heapq
import json


B = 8
LAST = 2048
QUERIES = (-8, -7, -6, 6, 7, 8)  # query coordinates in eighths
SHIFT = 4 * LAST.bit_length()


def nonnegative(rat, radical):
    # Decide rat + radical*sqrt(2)>=0 without floating point.
    if rat >= 0 and radical >= 0:
        return True
    if rat < 0 and radical <= 0:
        return False
    if rat >= 0:
        return rat * rat >= 2 * radical * radical
    return 2 * radical * radical >= rat * rat


def weight(q, key):
    # Return 2^SHIFT 2^(q*key/8), as a pair for Q(sqrt(2)).
    half_steps, remainder = divmod(q * key, 4)
    assert not remainder
    exponent, half = divmod(half_steps, 2)
    term = 1 << (exponent + SHIFT)
    return (0, term) if half else (term, 0)


def total(q, keys):
    rational = radical = 0
    for key in keys:
        r, s = weight(q, key)
        rational += r
        radical += s
    return rational, radical


@dataclass
class Node:
    start: int
    size: int
    radius: int
    sums: tuple
    maxima: tuple
    children: tuple = ()


def leaf(start, keys, radius):
    sums, maxima = [], []
    for anchor_num in range(-radius, radius + 1):
        rates = [1 << (anchor_num * key // radius + radius) for key in keys]
        sums.append(sum(rates))
        maxima.append(max(rates))
    return Node(start, len(keys), radius, tuple(sums), tuple(maxima))


def merge(left, right):
    assert left.size == right.size and left.radius == right.radius
    return Node(left.start, 2 * left.size, left.radius,
                tuple(x + y for x, y in zip(left.sums, right.sums)),
                tuple(max(x, y) for x, y in zip(left.maxima, right.maxima)),
                (left, right))


def fields(q, node):
    # Nearest rational grid point to q/8; ties go to the larger grid point.
    index = (q * node.radius + 4) // 8
    assert abs(q * node.radius - 8 * index) <= 4
    field_index = index + node.radius
    # Physical C_e is 2^(-radius+1)*sqrt(2), so both proxy fields have
    # the indicated integer coefficient after multiplying by 2^SHIFT/sqrt(2).
    scale = 1 << (SHIFT + 1 - node.radius)
    return node.sums[field_index] * scale, node.maxima[field_index] * scale


def replay_head(q, roots, keys, exact_boundary, dense):
    heap = []
    unread = reads = 0
    for root in roots:
        subtotal, rowmax = fields(q, root)
        unread += subtotal
        heap.append((-rowmax, root.size, root.start, subtotal, root))
        reads += 1
    heapq.heapify(heap)
    A, B2 = total(q, (keys[j] for j in exact_boundary))
    leaves = 0
    while not nonnegative(A, B2 - 400 * unread):
        _, _, _, subtotal, node = heapq.heappop(heap)
        if node.children:
            for child in node.children:
                mass, rowmax = fields(q, child)
                heapq.heappush(heap, (-rowmax, child.size, child.start, mass, child))
                reads += 1
            continue
        trueA, trueB = total(q, keys[node.start:node.start + node.size])
        assert nonnegative(-trueA, subtotal - trueB)
        assert nonnegative(4 * trueA, 4 * trueB - subtotal)
        unread -= subtotal
        A += trueA
        B2 += trueB
        leaves += 1
    # eta=1/401 has gamma=1/400.
    assert nonnegative(401 * A - 400 * dense[0], 401 * B2 - 400 * dense[1])
    assert leaves <= 4
    return leaves, reads


def growing():
    keys = [0]
    totals = {q: (0, 0) for q in QUERIES}
    sealed, current, early, pending = [], [], [], []
    max_leaves = max_headers = head_calls = off_grid_epochs = 0
    for n in range(1, LAST + 1):
        e = n.bit_length() - 1
        radius = 4 * (e + 1)
        if n == 1 << e:
            assert not pending
            if current:
                assert len(current) == 1
                sealed.extend(current)
                current = []
            if e >= 1:
                off_grid_epochs += sum(1 for q in QUERIES if q * radius % 8)
        key = radius if e and n == 1 << e else -radius if e and n == (1 << e) + 1 else 0
        keys.append(key)
        for q, dense in totals.items():
            r, s = weight(q, key)
            totals[q] = dense[0] + r, dense[1] + s
        if 1 << e < B:
            early.append(n)
        else:
            pending.append(n)
            if len(pending) == B:
                new = leaf(pending[0], keys[pending[0]:n+1], radius)
                while current and current[-1].size == new.size:
                    new = merge(current.pop(), new)
                current.append(new)
                pending = []
        if n < 128:
            continue
        for q in QUERIES:
            leaves, headers = replay_head(q, sealed + current, keys, early + pending, totals[q])
            max_leaves = max(max_leaves, leaves)
            max_headers = max(max_headers, headers)
            head_calls += 1
    assert off_grid_epochs > 0 and F(23, 57344) < F(1, 1604)
    return dict(first_prefix=128, last_prefix=LAST, nonindependent_prefix_head_checks=head_calls,
                query_numerators_over_eight=QUERIES, leaf_capacity=B,
                maximum_selected_leaves_per_head=max_leaves,
                maximum_selected_bank_records_per_head=max_headers,
                observed_offgrid_query_epoch_pairs=off_grid_epochs,
                continuum_worst_bound=str(F(23, 57344)), required_comparator_bound='1/1604')


def comparator_and_slack():
    instances = 0
    for pair_config in product(product((1, 2, 3), (1, 2)), repeat=4):
        weights = [w for w, _ in pair_config]
        uppers = [w * mult for w, mult in pair_config]
        for eta in (F(1, 5), F(1, 2), F(3, 4)):
            window = 3
            dense = window + sum(weights)
            k = min(i for i in range(5)
                    if (sum(sorted(weights, reverse=True)[i:]) <= eta * dense / 2))
            remaining = [(0, 1), (2, 3)]
            retained = window
            opens = 0
            while sum(uppers[i] for pair in remaining for i in pair) > eta * retained / (1 - eta):
                pair = max(remaining, key=lambda pair: max(uppers[i] for i in pair))
                remaining.remove(pair)
                retained += sum(weights[i] for i in pair)
                opens += 1
            assert opens <= k and dense - retained <= eta * dense
            instances += 1
    sharp_cases = 0
    for n, kappa, eta in product(range(1, 129), (F(9, 8), F(2), F(4)), (F(1, 40), F(1, 401))):
        gamma = eta / (1-eta)
        r = ceil(n * (kappa - 1) / (kappa + gamma))
        def accepts(t):
            return (n-t) * kappa * gamma / n <= gamma * (1 + t * gamma / n)
        assert accepts(r) and (r == 0 or not accepts(r - 1))
        sharp_cases += 1
    return dict(exhaustive_grouped_proxy_cases=instances, exact_no_slack_bound_cases=sharp_cases)


if __name__ == '__main__':
    print(json.dumps({**growing(), **comparator_and_slack()}, indent=2))
