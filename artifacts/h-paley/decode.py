"""Recover both orders at 32 and 128. A finite oracle replay, not a runtime test."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, permutations
from math import comb
from random import Random

from rigidity import check, paley_rows


class TripleIndex:
    """Store O(q) counts. Bitset intersections here stand in for convolution."""

    def __init__(self, q):
        self.q = q
        self.squares = {x*x % q for x in range(1, q)}
        self.steps = {}
        for v in range(1, q):
            u = 1 if v in self.squares else q-1
            self.steps[v] = u, u*pow(v, -1, q) % q
        self.table = {}
        self.labels = defaultdict(list)
        row0 = sum(1 << x for x in self.squares)
        mask = (1 << q)-1

        def shift(i):
            return ((row0 << i) & mask) | (row0 >> (q-i))

        for u in (1, q-1):
            both = row0 & shift(u)
            for z in range(q):
                if z not in (0, u):
                    value = (both & shift(z)).bit_count()
                    self.table[u, z] = value
                    self.labels[u, value].append(z)

    def count(self, a, b, c):
        u, slope = self.steps[(b-a) % self.q]
        return self.table[u, (c-a)*slope % self.q]

    def decode(self, panel):
        """The only information passed to search is the panel's triple counts."""
        k = len(panel)
        target = {(i, j, r): (panel[i] & panel[j] & panel[r]).bit_count()
                  for i, j, r in combinations(range(k), 3)}
        survivors = Counter()
        answers = []

        def extend(prefix, choices):
            r = len(prefix)
            survivors[r] += 1
            if r == k:
                answers.append(prefix)
                return
            for z in choices[r]:
                if z in prefix:
                    continue
                # The lists already handle pairs from the first three rows.
                if all(self.count(prefix[i], prefix[j], z) == target[i, j, r]
                       for j in range(3, r) for i in range(j)):
                    extend(prefix+(z,), choices)

        for u in (1, self.q-1):
            for a in self.labels[u, target[0, 1, 2]]:
                choices = {
                    r: [z for z in self.labels[u, target[0, 1, r]] if z != a
                        and self.count(0, a, z) == target[0, 2, r]
                        and self.count(u, a, z) == target[1, 2, r]]
                    for r in range(3, k)
                }
                extend((0, u, a), choices)
        check(len(answers) == 1, "nonunique panel")
        return answers[0], tuple(survivors[i] for i in range(3, k+1))


def split(blocks, positives):
    return [piece for block in blocks for piece in (block & ~positives, block & positives)
            if piece]


def collisions(blocks):
    return sum(comb(x.bit_count(), 2) for x in blocks)


def separate(blocks, tests, allowed):
    # Enumerate template scores directly here. The proof uses degree-two queries.
    choices = []
    while collisions(blocks):
        idx = min(allowed, key=lambda j: collisions(split(blocks, tests[j])))
        parts = split(blocks, tests[idx])
        check(collisions(parts) < collisions(blocks), "no split")
        choices.append(idx)
        blocks = parts
    return choices


def pattern(masks, j):
    return tuple((mask >> j) & 1 for mask in masks)


def assign(positions, labels, allowed, masks, bit, output):
    """Match one group, infer its last sign at each binary split."""
    n = len(labels)
    check(n == len(positions) and n > 0, "group sizes")
    if n == 1:
        output[positions[0]] = labels[0]
        return 0

    def value(i, j):
        return (masks[j] >> i) & 1

    j = min(allowed, key=lambda j: abs(n-2*sum(value(i, j) for i in labels)))
    children = [[], []]
    for i in labels:
        children[value(i, j)].append(i)
    check(all(children), "identical row signatures")
    physical = [[], []]
    for i in positions[:-1]:
        physical[bit(i, j)].append(i)
    missing = len(children[1])-len(physical[1])
    check(missing in (0, 1), "infeasible counts")
    physical[missing].append(positions[-1])
    return n-1 + sum(assign(physical[b], children[b], allowed, masks, bit, output)
                     for b in (0, 1))


def adaptive_orders(first, labels, blocks, positions, known, single, template, cols, positive):
    core = range(len(template))
    row_order = list(labels) + [None]*(len(core)-len(first))
    unused = [i for i in core if i not in labels]
    row_cost = assign(list(core[len(first):]), unused, sorted(single), cols,
                      lambda i, j: positive(i, single[j]), row_order)
    inverse = {r: i for i, r in enumerate(row_order)}
    col_order = [None]*len(core)
    col_cost = 0
    for block in blocks:
        group = [j for j in core if (block >> j) & 1]
        key = pattern(known, group[0])
        col_cost += assign(positions[key], group, core, template,
                           lambda j, i: positive(inverse[i], j), col_order)
    return row_order, col_order, row_cost, col_cost


def recover(index, raw, adaptive):
    q = index.q
    first = range(8)
    core = range(q)

    # Recover the border before the first panel. A last row in a split may
    # otherwise be identified by counts without probing any of its core signs.
    left = [raw(i, q) for i in range(q+1)]
    right = [raw(q, j)*left[q] for j in range(q+1)]

    def positive(i, j):
        return int(raw(i, j)*left[i]*right[j] == 1)

    # Each bit is one observed, dephased core sign.
    panel = [sum(positive(i, j) << j for j in core) for i in first]
    labels, survivors = index.decode(panel)
    template = paley_rows(q)
    known = [template[r] for r in labels]
    positions = defaultdict(list)
    for j in core:
        positions[pattern(panel, j)].append(j)
    blocks = [(1 << q)-1]
    for row in known:
        blocks = split(blocks, row)
    single = {}
    for block in blocks:
        if block.bit_count() == 1:
            j = block.bit_length()-1
            (single[j],) = positions[pattern(known, j)]

    # Choose labeled columns, then match only rows outside the original panel.
    unused = [i for i in core if i not in labels]
    cols = [sum(((t >> j) & 1) << i for i, t in enumerate(template)) for j in core]
    if adaptive:
        ro, co, row_cost, col_cost = adaptive_orders(
            first, labels, blocks, positions, known, single, template, cols, positive)
        return ro, co, (survivors, len(single), row_cost, col_cost)
    picked = separate([sum(1 << i for i in unused)], cols, sorted(single))
    signatures = {pattern([cols[j] for j in picked], i): i for i in unused}
    row_order = list(labels)
    for i in range(len(labels), q):
        row_order.append(signatures[tuple(positive(i, single[j]) for j in picked)])
    inverse = {r: i for i, r in enumerate(row_order)}
    check(len(inverse) == q, "incomplete row order")

    # Reuse the panel. Probe only the columns still tied on that panel.
    extra = separate(blocks, template, core)
    known += [template[r] for r in extra]
    signatures = {pattern(known, j): j for j in core}
    col_order = [None]*q
    for j, physical in single.items():
        col_order[physical] = j
    for j in core:
        if col_order[j] is None:
            key = pattern(panel, j) + tuple(positive(inverse[r], j) for r in extra)
            col_order[j] = signatures[key]
    check(len(set(col_order)) == q, "incomplete column order")
    return row_order, col_order, (survivors, len(single), len(picked), len(extra))


def fixture(index, seed, start=(), adaptive=False):
    """Hide both orders and both sets of signs. The marked border has position q."""
    rng = Random(seed)
    q = index.q
    row_order = list(start)
    rest = [i for i in range(q) if i not in start]
    rng.shuffle(rest)
    row_order += rest
    col_order = rng.sample(range(q), q)
    left, right = ([rng.choice((-1, 1)) for _ in range(q+1)] for _ in range(2))
    residues = {pow(i, 2, q) for i in range(1, q)}

    @cache
    def raw(i, j):
        plus = i == q or j == q or (col_order[j]-row_order[i]) % q in residues
        return left[i]*right[j]*(1 if plus else -1)

    rows, cols, stats = recover(index, raw, adaptive)
    before_validation = raw.cache_info().misses
    # Validate without passing the private permutations to the decoder.
    b = row_order[0]
    a = (rows[1]-rows[0])*pow(row_order[1]-b, -1, q) % q
    check(a in residues, "wrong symmetry")
    check(rows == [(i-b)*a % q for i in row_order], "wrong row order")
    check(cols == [(j-b)*a % q for j in col_order], "wrong column order")
    # The border also recovers compatible sign multipliers, fixing one at +1.
    check(all(raw(i, q) == left[i]*right[q] and
              raw(q, i)*raw(q, q) == right[i]*right[q] for i in range(q+1)),
          "border sign factors")
    _, singles, picked, extra = stats
    charged = 2*q+1 + 8*q
    charged += picked+extra if adaptive else (q-8)*picked + (q-singles)*extra
    check(raw.cache_info().misses == before_validation == charged, "probe ledger")
    return stats, charged


def validate(index):
    """Use expensive direct tests only for verification of small instances."""
    q = index.q
    rows = paley_rows(q)
    check(all(index.count(i, j, k) == (rows[i] & rows[j] & rows[k]).bit_count()
              for i, j, k in permutations(range(q), 3)), "normalized triple table")
    largest = max(map(len, index.labels.values()))
    counts = Counter()
    for a in range(2, q):
        groups = Counter(tuple(index.count(i, j, r)
                               for i, j in combinations((0, 1, a), 2))
                         for r in range(2, q) if r != a)
        counts[max(groups.values())] += 1
    check(largest == (13 if q == 31 else 30) and max(counts) == 5, "extension lists")
    print("core", q, "largest pair list", largest, "triple list maxima", sorted(counts.items()))


def run():
    for q in (31, 127):
        index = TripleIndex(q)
        validate(index)
        examples = [(0, 1, 2, 3, 4, 9, 10, 20)] if q == 31 else [
            (0, 1, 2, 3, 19, 43, 87, 111),
            (0, 1, 8, 19, 107, 25, 94, 2),
            (0, 126, 119, 108, 20, 102, 33, 2)]
        for method in (False, True):
            print("adaptive" if method else "common columns")
            for anchor in examples:
                print("seed 128", anchor, fixture(index, 128, anchor, method))
            probes = [fixture(index, seed, adaptive=method)[1] for seed in range(32)]
            print("seeds 0..31, probe range", min(probes), max(probes), "of", (q+1)**2)


if __name__ == "__main__":
    run()
