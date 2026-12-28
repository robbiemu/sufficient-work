"""Uniform 32-sample inversion counts for a nine-vertex cover."""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import comb

TOTAL = comb(64, 32)
BASE = comb(55, 32) + 9 * comb(55, 31)


def partitions(total, slots=9, low=0):
    if slots == 1:
        yield (total,)
        return
    for first in range(low, total // slots + 1):
        for rest in partitions(total - first, slots - 1, first):
            yield (first,) + rest


@cache
def ways(a, b, overlap, need):
    """30 chosen among 55. Count at least 'need' missing incidences."""
    single = a + b - 2 * overlap
    other = 55 - overlap - single
    return sum(comb(overlap, x) * comb(single, y) * comb(other, 30 - x - y)
               for x in range(overlap + 1) for y in range(single + 1)
               if 2 * x + y >= need)


@cache
def best(a, b, need):
    return max(ways(a, b, w, need) for w in range(min(a, b) + 1))


def bound(allowance):
    """Ignore residual edges after increasing the missing-edge budget."""
    record = None
    count = 0
    for u in range(27 + allowance):
        for degrees in partitions(26 + allowance - u):
            count += 1
            pairs = [(best(a, b, 4), best(a, b, 3)) for a, b in combinations(degrees, 2)]
            gains = sorted((y - x for x, y in pairs), reverse=True)
            upper = BASE + sum(x for x, y in pairs) + sum(gains[:u])
            record = max(record or (0, -1, ()), (upper, u, degrees))
    return record, count


def witness(head, full, cutoff):
    """The 55 ordered ordinary rows use 0 through 54, the nine special rows 55 through 63."""
    assert sorted(head) == sorted(full) == list(range(64))
    rank = {v: j for j, v in enumerate(full)}
    inverted = {frozenset((v, w)) for v, w in combinations(head, 2) if rank[v] > rank[w]}
    assert len(inverted) == 505 and all(max(edge) >= 55 for edge in inverted)
    missing = {v: {x for x in range(55)
                   if frozenset((x, v)) not in inverted} for v in range(55, 64)}
    kinds = Counter()
    for v, w in combinations(missing, 2):
        assert frozenset((v, w)) in inverted
        a, b = sorted((len(missing[v]), len(missing[w])))
        kinds[a, b, len(missing[v] & missing[w])] += 1
    value = BASE + sum(n * ways(*key, 61 - cutoff) for key, n in kinds.items())

    # Direct check with the middle 49 ordinary rows grouped by equal neighborhoods.
    middle = range(3, 52)
    assert all(frozenset((v, w)) in inverted for v in middle for w in missing)
    ends = [0, 1, 2, 52, 53, 54, *missing]
    direct = 0
    for i in range(len(ends) + 1):
        for selected in combinations(ends, i):
            active = sum(v >= 55 for v in selected)
            edges = sum(frozenset(pair) in inverted for pair in combinations(selected, 2))
            if edges + (32 - i) * active <= cutoff:
                direct += comb(49, 32 - i)
    assert direct == value
    return value, kinds


def audit():
    for allowance in (0, 2):
        (upper, u, degrees), count = bound(allowance)
        assert 20 * upper < TOTAL
        print("residual", allowance, "profiles", count, "u", u, "degrees", degrees)
        print("57 upper", upper, Fraction(upper, TOTAL), f"{upper / TOTAL:.10f}")
        if allowance == 0:
            exact = upper
    # Eight special rows miss the first three ordinary rows. One misses both ends.
    a = list(range(55, 63))
    x = [63]
    head = [0, 1, 2, *a, *range(3, 54), *x, 54]
    full = [0, *x, *range(1, 55), *reversed(a)]
    value, kinds = witness(head, full, 57)
    assert value == exact == 80945399641888747
    print("57 witness", value, sorted(kinds.items()))

    # Four miss the last three, four the first three, one the first two.
    a, b = list(range(55, 59)), list(range(59, 63))
    head = [*a, *range(55), *b, *x]
    full = [0, 1, *x, 2, *reversed(b), *range(3, 52), *reversed(a), 52, 53, 54]
    value, kinds = witness(head, full, 58)
    assert value == 96614758329996907 and 20 * value > TOTAL
    print("58 witness", value, sorted(kinds.items()))
    print("58 lower", Fraction(value, TOTAL), f"{value / TOTAL:.10f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("replay requires assertions enabled")
    audit()
