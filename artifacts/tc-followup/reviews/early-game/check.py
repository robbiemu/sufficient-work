"""Small exact tests for adaptive early approval and lifetime stopping cost."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product
import json
from pathlib import Path


def square(v):
    return sum(x*x for x in v)


def game(m, size):
    # p=q=1. At the crossing the hidden parts are (2,2,1) and (2,2,-1).
    # The gradient in the hidden space is (8/5,8/5,0).
    def sample(offsets):
        drift = [F(0)]*3
        rows = []
        for i, d in enumerate(offsets):
            length = i+1
            base = i % 3
            tangent = 1 if base == 0 else 0
            t = F(5, 16*length*4096)*d
            row = [F(0)]*3
            row[base] = (1-t*t)/(1+t*t)
            row[tangent] = 2*t/(1+t*t)
            assert square(row) == 1
            rows.append(tuple(row))
            for k in range(3):
                drift[k] += length*(row[k]-(k == base))
        x, y = [[2+drift[0], 2+drift[1], s+drift[2]] for s in (1, -1)]
        dot = 1+sum(a*b for a, b in zip(x, y, strict=True))
        assert dot > 0
        return tuple(rows), 25*dot**2-16*(1+square(x))*(1+square(y))

    assert sample([0]*m)[1] == 0
    inputs = {}
    for sign in (1, -1):
        for head in product(range(0 if sign == 1 else -1, size), repeat=m-1):
            rows, margin = sample((*head, F(sign, 2)-sum(head)))
            assert sign*margin > 0 and rows not in inputs
            inputs[rows] = sign

    # Optimize the difference of approved counts over all policies. Group
    # actual replies, with no choice of an omitted coordinate or injection.
    @cache
    def best(unseen, cell):
        value = max(0, sum(inputs[z] for z in cell))
        if len(unseen) > 1:
            for i in unseen:
                children = defaultdict(list)
                for z in cell:
                    children[z[i]].append(z)
                score = sum(best(unseen-{i}, tuple(c)) for c in children.values())
                value = max(value, score)
        return value

    gap = best(frozenset(range(m)), tuple(inputs))
    assert gap == 0
    print("rows", m, "L", size, "inputs", len(inputs), "max early count gap", gap)


def label(coefficients, remaining):
    # Tetrahedral Gram is (4I-J)/3. Check intersection with the open
    # failure ball and the closed passing region separately.
    d2 = (4*square(coefficients)-sum(coefficients)**2)/3
    high = sum(remaining)
    low = max(0, 2*max(remaining, default=0)-high)
    passes = high >= 3 or d2 >= (3-high)**2
    fails = d2 < (high+3)**2 and (low < 3 or d2 > (low-3)**2)
    assert passes or fails
    return 0 if passes and fails else (1 if passes else -1)


def tails(order):
    counts = [0]*5
    third = set()
    for draws in product(range(4), repeat=4):
        coefficients = [F(-23, 2), 0, 0, 0]
        previous = 0
        for h in range(5):
            verdict = label(coefficients, order[h:])
            assert not previous or verdict == previous
            previous = verdict
            if verdict == 0:
                counts[h] += 1
                if h == 3:
                    third.add(draws[:3])
            if h < 4:
                coefficients[draws[h]] += order[h]
    return [F(n, 256) for n in counts], third


def lifetime():
    a, left = tails([6, 4, 4, 2])
    b, right = tails([6, 4, 2, 4])
    assert left-right == {(0, 0, 0)} and not right-left
    assert a == [1, F(1, 4), F(1, 4), F(7, 64), 0]
    assert b == [1, F(1, 4), F(1, 4), F(6, 64), 0]
    clean = F(999, 1000)**3
    lower = clean*(sum(a)-sum(b))-(1-clean)
    assert lower == F(161038987, 12800000000) > 0
    print("tetrahedron mean probes", sum(a), sum(b), "mixture gap at least", lower)


def classes():
    source = Path(__file__).resolve().parents[2]/"information/common.json"
    seen = set()
    starts = Counter()
    active = []
    inactive = 0
    for panel in json.loads(source.read_bytes())["panels"]:
        for row in panel["rows"]:
            a, b = row["a"], row["b"]
            key = (panel["idx"], min(a, b), max(a, b))
            assert key not in seen and a != b and a.bit_count() == b.bit_count() == 16
            seen.add(key)
            switched = {i for i in range(64) if (a ^ b) >> i & 1}
            assert len(switched) == row["switch"]
            common = set(range(64))-switched
            ids = row["order"]
            assert set(ids) <= common and len(ids) == len(set(ids))
            start = row["chain"][0]
            starts[start] += 1
            if start == "both":
                active.append(len(ids))
                inactive += len(common)-len(ids)
    assert starts == {"both": 645, "yes": 3}
    assert (min(active), max(active), sum(active), inactive) == (42, 60, 34257, 1)
    print("requests", len(seen), "ambiguous", len(active), "active range",
          min(active), max(active), "total active", sum(active), "inactive", inactive)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    for m in range(1, 6):
        game(m, 3)
    lifetime()
    classes()
