"""Finite replay of completion.md. Use direct template sums in place of circuits."""

from bisect import bisect_left
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from math import comb
from random import Random


q = 127
d = q + 1
L = q.bit_length()
core = range(q)
squares = {i*i % q for i in range(1, q)}
T = [[1 if (j-i) % q in squares else -1 for j in core] for i in core]


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def split(blocks, sign):
    """Keep children in pattern order, minus before plus."""
    result = []
    for block in blocks:
        children = {-1: [], 1: []}
        for j in block:
            children[sign(j)].append(j)
        result.extend(child for child in children.values() if child)
    return result


def pairs(block):
    return comb(len(block), 2)


def agreeing(block, sign):
    n = len(block)
    return (n*n - 2*n + sum(sign(j) for j in block)**2) // 4


def code(original, sign):
    value = 0
    for block in reversed(original):
        value = (d+1)*value + sum(sign(j) == 1 for j in block)
    return value


def tests(blocks, family):
    """Choose 32L blocks by weighted bisection. Keep repeated tests."""
    size = {k: pairs(blocks[k]) for k in family}
    counts = {k: [agreeing(blocks[k], row.__getitem__) for row in T] for k in family}
    total = sum(size.values())
    bad = [i for i in core if 4*sum(counts[k][i] for k in family) >= 3*total]
    weights = {i: 1 for i in bad}

    def qualifies(part):
        return sum(weights[i]*(4*counts[k][i] - 3*size[k])
                   for k in part for i in bad) >= 0

    chosen = Counter()
    for _ in range(32*L):
        part = family
        while len(part) > 1:
            mid = len(part)//2
            part = part[:mid] if qualifies(part[:mid]) else part[mid:]
        check(qualifies(part), "bisection")
        k = part[0]
        chosen[k] += 1
        for i in bad:
            # Omit the same denominator 4 W_B from every updated weight.
            weights[i] *= 4*size[k] - counts[k][i]
    for i in bad:
        score = sum(Fraction(n*counts[k][i], size[k]) for k, n in chosen.items())
        check(8*score > 5*32*L, "missed a bad row")
    return chosen, bad


def select(read, physical, b, chosen):
    limit = min(q, (4*d+b-1)//b)
    scores = []
    for i in range(limit):
        def sign(j):
            return read(i, j)

        score = sum(Fraction(n*agreeing(physical[k], sign), pairs(physical[k]))
                    for k, n in chosen.items())
        scores.append(score / (32*L))
    check(8*sum(scores) <= 5*limit, "test mean")
    return next(i for i, score in enumerate(scores) if 8*score <= 5)


def match(template, physical):
    order = [None]*q
    for (label,), (position,) in zip(template, physical):
        order[position] = label
    return order


def recover_columns(read):
    template = physical = [core]
    for i in range(4):  # The first four physical rows have labels 0,1,2,3.
        template = split(template, T[i].__getitem__)
        physical = split(physical, lambda j: read(i, j))
        if i == 2:
            codes = [code(template, row.__getitem__) for row in T]
            check(len(set(codes[3:])) == 100 and codes[5] == codes[117], "three anchors")
    check(min(map(len, template)) > 1, "unexpected singleton")
    index = sorted((code(template, T[i].__getitem__), i) for i in range(4, q))
    check(len(set(c for c, _ in index)) == q-4, "ambiguous extension")
    original = physical
    print("pairs scale weight distinct_tests physical_row label cumulative_probes")
    while True:
        check(list(map(len, physical)) == list(map(len, template)), "block mismatch")
        P = sum(map(pairs, template))
        if P == 0:
            return match(template, physical)
        scales = defaultdict(list)
        for k, block in enumerate(template):
            if len(block) > 1:
                scales[1 << (len(block).bit_length()-1)].append(k)
        mass = {b: sum(pairs(template[k]) for k in group) for b, group in scales.items()}
        b = max(mass, key=mass.get)
        chosen, bad = tests(template, scales[b])
        i = select(read, physical, b, chosen)
        row = [read(i, j) for j in core]
        c = code(original, row.__getitem__)
        value, label = index[bisect_left(index, (c,))]
        check(value == c and label not in bad, "row lookup or selection")
        physical = split(physical, row.__getitem__)
        template = split(template, T[label].__getitem__)
        check(4*(P-sum(map(pairs, template))) > mass[b] and L*mass[b] >= P, "progress")
        print(P, b, mass[b], len(chosen), i, label, read.cache_info().misses)


def recover_rows(read, columns):
    template = physical = [core]
    while len(template) < q:
        def score(j):
            return sum(agreeing(block, lambda i: T[i][j]) for block in template)

        j = min(core, key=score)
        check(2*score(j) <= sum(map(pairs, template)), "greedy row split")
        p = columns.index(j)
        template = split(template, lambda i: T[i][j])
        physical = split(physical, lambda i: read(i, p))
    return match(template, physical)


def replay(seed):
    rng = Random(seed)
    rows = list(range(4)) + rng.sample(range(4, q), q-4)
    columns = rng.sample(core, q)

    @cache
    def read(i, j):
        return T[rows[i]][columns[j]]

    print("seed", seed)
    recovered = recover_columns(read)
    check(recovered == columns, "hidden column order")
    check(recover_rows(read, recovered) == rows, "hidden row order")
    print("both orders recovered, distinct core probes", read.cache_info().misses, "of", q*q)


if __name__ == "__main__":
    for seed in (0, 1):
        replay(seed)
