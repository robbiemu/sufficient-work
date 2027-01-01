"""Exact recovery from raw sign probes. An integer digit denotes a matched
tree, a pair (p, q) a Walsh grid, including ordinary Walsh when q = 1.
"""

from functools import cache
from itertools import product
from math import prod
from random import Random

from stages import tree


def walsh(i, j):
    return (-1)**((i & j).bit_count() % 2)


def decode_tree(m, read):
    def node(rows, start):
        if len(rows) == 1:
            sign = read(rows[0], start)
            return lambda i, v: sign

        b = len(rows)//4
        # Identify the left child's row up to sign along its leftmost spine.
        columns = []
        stride = b
        while stride > 1:
            stride //= 4
            columns.extend(start + j*stride for j in (1, 2, 3))
        first, rep, relative = {}, {}, {}
        for i in rows:
            anchor = read(i, start)
            key = tuple(anchor * read(i, c) for c in columns)
            r = rep[i] = first.setdefault(key, i)
            relative[i] = [read(i, c) * read(r, c)
                           for c in range(start, start+4*b, b)]
        assert len(first) == b
        chosen = tuple(first.values())
        children = [node(chosen, start + j*b) for j in range(4)]

        def entry(i, v):
            j, c = divmod(v, b)
            return relative[i][j] * children[j](rep[i], c)

        return entry

    return node(range(m), 0)


def decode_grid(p, q, read):
    rows = range(p*q)
    R = [read(i, 0) for i in rows]

    def label(i, r, size, stride):
        value = 0
        for bit in range(size.bit_length()-1):
            c = stride << bit
            if read(i, c)*R[i] != read(r, c)*R[r]:
                value |= 1 << bit
        return value

    y = [label(i, 0, q, 1) for i in rows]
    rep = {}
    for i in rows:
        rep.setdefault(y[i], i)
    a = [label(i, rep[y[i]], p, q) for i in rows]
    assert len(set(zip(a, y))) == p*q
    K = {u: [read(r, b*q)*R[r] for b in range(p)] for u, r in rep.items()}
    S = [read(0, c)*read(0, c-c%q) for c in rows]

    def entry(i, c):
        b, v = divmod(c, q)
        return R[i] * K[y[i]][b] * walsh(a[i], b) * walsh(y[i], v) * S[c]

    return entry


def addresses(digits):
    return product(*(range(d if isinstance(d, int) else prod(d)) for d in digits))


def recover(digits, probe):
    zero = (0,)*len(digits)
    factors = {}
    for i, d in enumerate(digits):
        for left, right in product(addresses(digits[:i]), addresses(digits[i+1:])):
            def read(r, c):
                return probe(left + (r,) + zero[i+1:], zero[:i] + (c,) + right)

            factors[i, left, right] = (decode_tree(d, read) if isinstance(d, int)
                                       else decode_grid(*d, read))

    def entry(y, x):
        local = wires = 1
        for i in range(len(digits)):
            f = factors[i, y[:i], x[i+1:]]
            local *= f(y[i], x[i])
            if i+1 < len(digits):
                wires *= f(y[i], 0)
        return local*wires, local

    return entry


def letter(d, rng):
    if isinstance(d, int):
        table = tree(d, rng)
    else:
        p, q = d
        eta = [[rng.choice((-1, 1)) for y in range(q)] for b in range(p)]
        table = [[walsh(a, b) * eta[b][y] * walsh(y, v)
                  for b in range(p) for v in range(q)]
                 for a in range(p) for y in range(q)]
    rng.shuffle(table)
    cols = [rng.choice((-1, 1)) for _ in table]
    rows = [rng.choice((-1, 1)) for _ in table]
    return [[s*x*t for x, t in zip(row, cols)] for s, row in zip(rows, table)]


def check(digits, rng):
    stages = [{key: letter(d, rng) for key in addresses(digits[:i]+digits[i+1:])}
              for i, d in enumerate(digits)]

    def original(y, x):
        state = list(x)
        sign = 1
        for i, stage in enumerate(stages):
            block = stage[tuple(state[:i]+state[i+1:])]
            sign *= block[y[i]][state[i]]
            state[i] = y[i]
        return sign

    probe = cache(original)
    recovered = recover(digits, probe)
    counts = probe.cache_info()
    coords = list(addresses(digits))
    errors = 0
    for y, x in product(coords, repeat=2):
        expected = original(y, x)
        actual, without_wires = recovered(y, x)
        assert actual == expected, (digits, y, x)
        errors += without_wires != expected
    assert probe.cache_info() == counts
    print(digits, counts.misses, "probes,", len(coords)**2, "entries,",
          errors, "errors without wire signs")
    return errors


if __name__ == "__main__":
    rng = Random(37)
    for digits in [(256,), ((16, 16),), (16, 16), ((4, 4), 4, (4, 1))]:
        errors = check(digits, rng)
        assert (errors > 0) == (len(digits) > 1)
