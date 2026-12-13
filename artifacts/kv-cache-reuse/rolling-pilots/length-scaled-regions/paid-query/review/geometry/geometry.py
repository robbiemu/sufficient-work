"""Check the halfspace partition in low dimension using exact rational arithmetic.

This independent test uses row IDs to check whole hit sets. The index in the
proof needs only counts and signed sums. No production reader is imported.
"""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import comb


def solve(rows):
    """Solve a square augmented system and discard singular intersections."""
    a = [list(map(Fraction, r)) for r in rows]
    d = len(a)
    for j in range(d):
        pivot = next((i for i in range(j, d) if a[i][j]), None)
        if pivot is None:
            return None
        a[pivot], a[j] = a[j], a[pivot]
        a[j] = [x / a[j][j] for x in a[j]]
        for i in range(d):
            if i != j:
                a[i] = [x - a[i][j] * y for x, y in zip(a[i], a[j])]
    return tuple(r[-1] for r in a)


def dot(key, point):
    return sum(x * y for x, y in zip(key, point))


@lru_cache(None)
def vertices(sample):
    d = len(sample[0]) + 1
    planes = [k + (-1, 0) for k in sample]
    for i in range(d):
        for b in (-1, 1):
            planes.append(tuple(int(i == j) for j in range(d)) + (b,))
    found = set()
    for rows in combinations(planes, d):
        point = solve(rows)
        if point and max(map(abs, point)) <= 1:
            found.add(point)
    return tuple(sorted(found))


@lru_cache(None)
def sign(key, point):
    value = dot(key, point[:-1]) - point[-1]
    return (value > 0) - (value < 0)


@lru_cache(None)
def eligible_pairs(sample):
    return tuple(
        (a, b)
        for a, b in combinations(vertices(sample), 2)
        if all(sign(k, a) * sign(k, b) >= 0 for k in sample)
    )


def maximum_crossers(keys, sample):
    return max(
        (sum(sign(k, a) * sign(k, b) < 0 for k in keys)
         for a, b in eligible_pairs(sample)),
        default=0,
    )


def accepted(keys, sample):
    d = len(keys[0]) + 1
    return 2 * comb(d + 1, 2) * maximum_crossers(keys, sample) <= len(keys)


def groups(keys, sample):
    """Group by all vertex signs and split any oversized class in row order."""
    classes = {}
    for i, key in enumerate(keys):
        signature = tuple(sign(key, p) for p in vertices(sample))
        classes.setdefault(signature, []).append(i)
    cap = (len(keys) + 1) // 2
    result = []
    for signature, ids in classes.items():
        if len(ids) > cap:
            middle = len(ids) // 2
            result.extend([(signature, ids[:middle]), (signature, ids[middle:])])
        else:
            result.append((signature, ids))
    assert all(0 < len(ids) <= cap for _, ids in result)
    assert len(keys) == 1 or len(result) >= 2
    return result


@lru_cache(None)
def witness(sample, q, threshold):
    """Use a cube face containing z, so at most D positive weights suffice."""
    raw = tuple(2 * x for x in q) + (2 * threshold - 1,)
    norm = max(map(abs, raw))
    z = tuple(Fraction(x, norm) for x in raw)
    d = len(z)
    j = next(i for i, x in enumerate(z) if abs(x) == 1)
    assert all(sign(k, z) for k in sample)
    candidates = [
        p for p in vertices(sample)
        if p[j] == z[j] and all(sign(k, p) * sign(k, z) >= 0 for k in sample)
    ]
    for size in range(1, d + 1):
        for points in combinations(candidates, size):
            # The face is in a hyperplane x_j = +/-1, so an affinely
            # independent subset is also linearly independent.
            for idx in combinations(range(d), size):
                weights = solve(tuple(tuple(p[i] for p in points) + (z[i],) for i in idx))
                if weights and min(weights) > 0 and sum(weights) == 1 and all(
                    sum(w * p[i] for w, p in zip(weights, points)) == z[i]
                    for i in range(d)
                ):
                    return tuple(vertices(sample).index(p) for p in points), weights
    raise AssertionError((sample, q, threshold, z, candidates))


def partition(children, sample, q, threshold):
    """Read only the signatures to route children. Keep IDs for auditing."""
    chosen, _ = witness(sample, q, threshold)
    included, uncertain = set(), set()
    for signature, ids in children:
        signs = {signature[j] for j in chosen}
        assert signs != {0}
        if min(signs) >= 0:
            included.update(ids)
        elif max(signs) > 0:
            uncertain.update(ids)
    return included, uncertain


def direct(keys, q, threshold):
    return {i for i, key in enumerate(keys) if dot(key, q) >= threshold}


def evaluate(stats, keys, sample, queries):
    if not accepted(keys, sample):
        stats['rejected'] += 1
        return
    stats['accepted'] += 1
    children = groups(keys, sample)
    for q, threshold in queries:
        included, uncertain = partition(children, sample, q, threshold)
        assert 2 * len(uncertain) <= len(keys)
        answer = direct(keys, q, threshold)
        assert included | (uncertain & answer) == answer
        stats['checked'] += 1
        if uncertain:
            stats['uncertain'] += 1


def six_rows():
    keys = ((-1,), (-1,), (0,), (1,), (1,), (1,))
    sample = ((-1,), (1,))
    assert maximum_crossers(keys, sample) == 1 and accepted(keys, sample)
    assert vertices(sample) == vertices(sample * 2)
    chosen, weights = witness(sample, (1,), 0)
    assert tuple(vertices(sample)[i] for i in chosen) == ((1, -1), (1, 1))
    assert weights == (Fraction(3, 4), Fraction(1, 4))
    included, uncertain = partition(groups(keys, sample), sample, (1,), 0)
    assert included == {3, 4, 5} and uncertain == {2}
    assert direct(keys, (1,), 0) == included | uncertain
    bad = keys[:-1] + ((0,),)
    assert maximum_crossers(bad, sample) == 2 and not accepted(bad, sample)
    # The same containing pair fails the cell test for an all-zero sample.
    zero = ((0,),) * 6
    assert maximum_crossers(zero, ((0,),)) == 0
    assert partition(groups(zero, ((0,),)), ((0,),), (1,), 0) == (set(range(6)), set())
    assert sum(sign(k, (1, -1)) * sign(k, (1, 1)) < 0 for k in zero) == 6
    print('six rows: count=4, unresolved=1, duplicated zero rejected, wrong pair crosses=6')


def two_levels():
    """Pass original (q,T) into each child before dropping constant coordinates."""
    keys = tuple((x, 3) for x in [-5] * 7 + [2, 3, 4] + [5] * 8)
    q, threshold = (1, 1), 6
    reduced = tuple((x,) for x, _ in keys)
    sample = ((-5,), (5,))
    assert maximum_crossers(reduced, sample) == 3 and accepted(reduced, sample)
    parent = groups(reduced, sample)
    residual = threshold - q[1] * keys[0][1]
    included, unknown = partition(parent, sample, q[:1], residual)
    assert included == set(range(10, 18)) and unknown == {7, 8, 9}
    ids = sorted(unknown)
    child = tuple(reduced[i] for i in ids)
    assert accepted(child, child)
    child_groups = groups(child, child)

    def descend(original_threshold):
        adjusted = original_threshold - q[1] * keys[ids[0]][1]
        yes, remaining = partition(child_groups, child, q[:1], adjusted)
        assert not remaining
        return included | {ids[i] for i in yes}

    hits = descend(threshold)
    assert hits == direct(keys, q, threshold) == set(range(8, 18))
    wrong = descend(residual)
    assert wrong == hits | {7}
    # Each coordinate is an exactly representable BF16 value in 2^-133 units.
    largest = 255 * (1 << 253)
    values = [(i + 1, (-1)**i * (i + 1), (-1)**i * largest) for i in range(18)]

    def sums(indices):
        return tuple(sum(v) for v in zip(*(values[i] for i in indices)))

    def add(a, b):
        return tuple(x + y for x, y in zip(a, b))

    total = add(sums(included), sums(hits - included))
    assert total == sums(hits) == (135, -5, 0)
    assert sums(wrong) == (143, -13, -largest)
    assert sorted(len(g) for _, g in groups(((-5,),) * 9 + ((5,),) * 2, sample)) == [2, 4, 5]
    print('two levels: count=10, sums=(135, -5, 0), double subtraction count=11')


def constants():
    """Use integer comparisons for the advertised sample size and exponent."""
    d = 129
    s = 1 << 27
    assert s + 2 * d < (1 << 28)
    assert s - 2 * d > 8000 * d * (d + 1)
    assert 28 * 2 * d < 8000 - 1
    assert 28 * d == 3612
    assert 1 + 128 * 3614 < 463000 < 499999
    assert 3**4 * 2 < 4**4
    print('sample, retry and exponent inequalities passed')


def main():
    if not __debug__:
        raise RuntimeError('enable assertions')
    constants()
    six_rows()
    two_levels()
    stats = Counter()
    queries = [((q,), t) for q, t in product(range(-2, 3), repeat=2)]
    for multiplicities in product(range(3), repeat=5):
        keys = tuple((x,) for x, m in zip(range(-2, 3), multiplicities) for _ in range(m))
        unique = tuple(sorted(set(keys)))
        for size in range(1, len(unique) + 1):
            for sample in combinations(unique, size):
                evaluate(stats, keys, sample, queries)
    assert stats == Counter(accepted=442, rejected=2440, checked=11050, uncertain=1598)
    print('d=1', dict(stats))
    stats = Counter()
    queries = [(q, t) for q in product(range(-1, 2), repeat=2) for t in range(-2, 3)]
    for sample in [
        ((-1, -1), (-1, 1), (1, -1), (1, 1)),
        ((0, 0), (0, 1), (0, 2)),
        ((0, 0), (-1, -1), (2, 1)),
    ]:
        for key in product(range(-1, 2), repeat=2):
            for m in (1, 2):
                keys = sample * 4 + (key,) * m
                evaluate(stats, keys, sample, queries)
    assert stats == Counter(accepted=35, rejected=19, checked=1575, uncertain=175)
    print('d=2', dict(stats))


if __name__ == '__main__':
    main()
