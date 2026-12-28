#!/usr/bin/env python3
"""Rational band screen and exact symbolic completion at a strict zero cutoff.

See drafts/tc-selection-conditions.md. Run directly for small controls (Python
3.10+). Counts cover row products and score requests, with no fixed cost or
precision assumed for the exact comparison inside a request.
"""

from bisect import bisect_left
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
from typing import NamedTuple

if __package__:
    from .exact_tc_t2_fallback import exact_decision, score_bounds
else:
    from exact_tc_t2_fallback import exact_decision, score_bounds


class SymbolicScore(NamedTuple):
    """h * (softmax(a) - e_y) dot (softmax(b) - e_t) with exact operands."""

    a: tuple
    b: tuple
    y: int
    t: int
    h: int | F

    def accepts(self):
        return exact_decision(*self, 0)

    def bounds(self, bits):
        return score_bounds(*self, bits)


def _vector(row, width):
    if type(row) not in (list, tuple) or any(type(x) not in (int, F) for x in row):
        raise TypeError("expected a list or tuple of integers or Fractions")
    if not row or len(row) != width:
        raise ValueError("inconsistent or empty feature dimension")
    return tuple(row)


def _dot(x, v):
    return sum(a * b for a, b in zip(x, v, strict=True))


def _band_top(classes):
    h = (classes.bit_length() - 1) // 2
    if h < 2 or classes != 4**h:
        return None
    series = sum(F(1, j * 2**j) for j in range(1, h + 1))
    return 2 + F((4 * h * series) // 1, 4)


def _bands(logits, top):
    if top is None:
        return None
    eps = F(1, 64)
    high = bytearray(len(logits))
    for i, z in enumerate(logits):
        if top - eps <= z <= top:
            high[i] = 1
        elif not -eps <= z <= 0:
            return None
    return high


class BandScreen:
    """Freeze a head, anchor and (feature, label) queries before seeing candidates.

    Tuple rows are reused and list rows copied. Beyond the frozen inputs, setup
    retains only coordinate ranges, sorted high IDs per valid query and counters.
    A missing table disables only the band rule for that query.
    """

    def __init__(self, head, anchor, queries):
        self.anchor = _vector(anchor, len(anchor))
        self.head = tuple(_vector(w, len(self.anchor)) for w in head)
        if not self.head:
            raise ValueError("empty head")
        self.queries = tuple(self._example(v, t) for v, t in queries)
        self.work = Counter()
        self.ranges = tuple(max(col) - min(col) for col in zip(*self.head, strict=True))
        top = _band_top(len(self.head))
        active = _bands(self._logits(self.anchor, "setup_products"), top)
        if active is not None and sum(active)**2 > len(self.head):
            active = None
        tables = []
        for v, t in self.queries:
            high = _bands(self._logits(v, "setup_products"), top)
            ids = None
            if active is not None and not active[t] and high is not None:
                group = tuple(i for i, flag in enumerate(high) if flag)
                if group and all(active[i] for i in group):
                    ids = group
            tables.append(ids)
        self.tables = tuple(tables)

    def _example(self, x, y):
        if type(y) is not int or not 0 <= y < len(self.head):
            raise ValueError("expected integer label in range")
        return _vector(x, len(self.anchor)), y

    def _logits(self, x, charge):
        self.work[charge] += len(self.head)
        return tuple(_dot(row, x) for row in self.head)

    def select(self, candidates):
        """Yield (candidate ID, query ID, accept, SymbolicScore or None).

        Work accumulates as the iterator advances. Each batch keeps only rebuilt
        validation vectors and one candidate vector. Collecting the symbolic
        outputs also retains the shared logits of every unresolved candidate.
        """
        rebuilt = {}
        for i, (x, y) in enumerate(candidates):
            x, y = self._example(x, y)
            self.work["guards"] += 1
            delta = sum(d * abs(u - c) for d, u, c in zip(self.ranges, x, self.anchor, strict=True))
            a = None
            for j, (v, t) in enumerate(self.queries):
                self.work["feature_dots"] += 1
                h = _dot(x, v)
                group = self.tables[j]
                score = None
                if not h or len(self.head) == 1:
                    self.work["ties"] += 1
                    accept = False
                elif y == t:
                    self.work["same_label"] += 1
                    accept = h > 0
                elif group is not None and delta <= F(1, 2):
                    self.work["band"] += 1
                    k = bisect_left(group, y)
                    accept = h < 0 if k < len(group) and group[k] == y else h > 0
                else:
                    if a is None:
                        a = self._logits(x, "candidate_products")
                    if j not in rebuilt:
                        rebuilt[j] = self._logits(v, "rebuild_products")
                    self.work["exact_scores"] += 1
                    score = SymbolicScore(a, rebuilt[j], y, t, h)
                    accept = score.accepts()
                yield i, j, accept, score


def checks():
    groups = ({0, 1}, {1, 2})
    anchor = (1, 0, 0, 0, 0)
    queries = (((1, 1, 0, 0, 1), 15), ((1, 0, 1, 0, 1), 15))
    head = []
    for i in range(16):
        a = F(13, 4) * (i in groups[0] | groups[1]) - F(i, 1024)
        b = [F(13, 4) * (i in group) - F(i, 1024) for group in groups]
        head.append((a, b[0] - a, b[1] - a, -1 if i in groups[0] else 1, 0))
    screen = BandScreen(head, anchor, queries)
    assert screen.tables == ((0, 1), (1, 2))
    grid = product(range(16), (F(-1, 4), 0, F(1, 4)), (-2, -1, 0))
    candidates = [((1, 0, 0, z, r), y) for y, z, r in grid]
    candidates.append(((1, 0, 0, 2, 0), 2))
    accepts = 0
    for i, j, accept, score in screen.select(candidates):
        # All-row audit and extra precision checks are outside the selector bill.
        x, y = candidates[i]
        v, t = queries[j]
        full = SymbolicScore(tuple(_dot(w, x) for w in head), tuple(_dot(w, v) for w in head),
                             y, t, _dot(x, v))
        assert accept == full.accepts()
        assert score == (full if i == 144 else None)
        if score is not None:
            assert not accept and score.bounds(64)[1] < 0
        accepts += accept
    assert accepts == 96
    assert screen.work == Counter(setup_products=48, guards=145, feature_dots=290,
                                  ties=96, same_label=12, band=180, exact_scores=2,
                                  candidate_products=16, rebuild_products=32)

    # One failed validation band. Reuse its rebuilt row across two candidates.
    bad = BandScreen(head, anchor, (queries[0], ((1, 0, 0, 1, 1), 15)))
    assert bad.tables == ((0, 1), None)
    out = list(bad.select([(anchor, 2), ((1, 0, 0, 0, -2), 2), ((1, 0, 0, 0, -1), 2)]))
    assert out[1][3].b is out[3][3].b and bad.work["rebuild_products"] == 16
    assert out[1][2] != out[3][2] and out[5][2:] == (False, None)

    # Unsupported class count. Uniform probabilities give the exact score -1/3.
    small = BandScreen(((0,),) * 3, (1,), [((1,), 1)])
    _, _, accept, score = next(small.select([((1,), 0)]))
    assert not accept and score.bounds(8) == (-F(1, 3),) * 2
    total = sum(n for key, n in screen.work.items() if key.endswith("_products"))
    return dict(accepts=accepts, row_products=total, **screen.work)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    print(json.dumps(checks(), indent=2))
