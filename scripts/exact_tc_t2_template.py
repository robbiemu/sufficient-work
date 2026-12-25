#!/usr/bin/env python3
"""One check of a frozen three-feature head for the strict cutoff 1/4.

See drafts/tc-template.md. The original head is supplied as a tuple of tuples.
Class 0 is the validation target, 1..n are ordinary, n+1 is the high class.
All inputs and checks are rational. Run directly for small controls.
"""

from collections import Counter
from dataclasses import dataclass, field
from fractions import Fraction as F
from itertools import product
import json
from typing import NamedTuple

if __package__:
    from .exact_tc_t2_bands import _dot, _vector
    from .exact_tc_t2_fallback import exact_decision, score_bounds
else:
    from exact_tc_t2_bands import _dot, _vector
    from exact_tc_t2_fallback import exact_decision, score_bounds


CUT = F(1, 4)
ETA = F(1, 4096)
OFFSET = F(1, 40)


class Score(NamedTuple):
    a: tuple
    b: tuple
    y: int
    t: int
    h: int | F

    def accepts(self):
        return exact_decision(*self, CUT)

    def bounds(self, bits):
        return score_bounds(*self, bits)


def _certify(head, mode):
    if type(head) is not tuple or len(head) < 3:
        raise ValueError("a frozen tuple with at least three rows is required")
    if mode not in ("sum", "max"):
        raise ValueError("unknown check")
    valid = True
    errors = 0
    for i, row in enumerate(head):
        if type(row) is not tuple:
            raise TypeError("expected an immutable tuple row")
        a, b, c = _vector(row, 3)
        if i == 0 or i == len(head) - 1:
            valid &= row == (2 * (i != 0), 0, 0)
            continue
        delta = (a + i*b + i*i*c - (4 - 3*(i % 2)),
                 b + 2*i*c + F(3*(i % 2), i), c + 8)
        if mode == "sum":
            errors += sum(d*d for d in delta)
        else:
            valid &= max(map(abs, delta)) <= CUT
    return valid and errors <= CUT*CUT


def _early(n, valid, x, y):
    h, u, v = x
    s = round(u)
    if not (valid and h == 1 and 1 <= s <= n and
            abs(u - s) <= ETA and abs(v - u*u) <= OFFSET):
        return None
    if y == 0 or y == n + 1:
        return y == 0
    return bool(s % 2)


@dataclass(frozen=True, eq=False)
class TemplateScreen:
    head: tuple
    mode: str = "max"
    valid: bool = field(init=False)
    work: Counter = field(default_factory=Counter, init=False)

    def __post_init__(self):
        object.__setattr__(self, "valid", _certify(self.head, self.mode))
        self.work["setup_entries"] = 3 * len(self.head)

    def select(self, candidates):
        """Yield (strict decision, exact symbolic score or None) in input order.

        Rebuild the validation logits at most once per batch. Counters accumulate
        across calls. Holding on to the symbolic outputs retains their logits.
        """
        k = len(self.head)
        validation = None
        for x, y in candidates:
            x = _vector(x, 3)
            if type(y) is not int or not 0 <= y < k:
                raise ValueError("expected an integer label in range")
            self.work["guards"] += 1
            flag = _early(k - 2, self.valid, x, y)
            if flag is not None:
                self.work["early_yes" if flag else "early_no"] += 1
                yield flag, None
                continue
            if validation is None:
                validation = tuple(w[0] for w in self.head)
                self.work["validation_rows"] += k
            score = Score(tuple(_dot(w, x) for w in self.head), validation, y, 0, x[0])
            self.work["candidate_products"] += k
            self.work["exact_scores"] += 1
            yield score.accepts(), score


def _ideal(n):
    return ((0, 0, 0),) + tuple((4 - 8*i*i, 16*i - F(3*(i % 2), i), -8)
                               for i in range(1, n + 1)) + ((2, 0, 0),)


def _features(s, jitter=0, z=0):
    u = s + jitter
    return (1, u, u*u + z)


def _audit(screen, candidates):
    # Deliberate full recomputation outside the selector work ledger.
    out = list(screen.select(candidates))
    for (x, y), (flag, score) in zip(candidates, out, strict=True):
        full = Score(tuple(_dot(w, x) for w in screen.head),
                     tuple(_dot(w, (1, 0, 0)) for w in screen.head), y, 0, x[0])
        lo, hi = full.bounds(64)
        assert flag == full.accepts()
        if score is None:
            assert lo > CUT + F(1, 96) if flag else hi < CUT - F(1, 96)
        else:
            assert full == score
    return out


def checks():
    t, first, second, j = _ideal(2)
    edge = (t, (F(-15, 4), 13, -8), second, j)
    grid = [(_features(s, e, z), y) for s, e, z, y in product(
        (1, 2), (-ETA, 0, ETA), (-OFFSET, 0, OFFSET), range(4))]
    both = edge[:2] + ((F(-111, 4), 32, -8), j)
    for bank, mode, valid in ((edge, "sum", True), (edge, "max", True),
                              (both, "sum", False), (both, "max", True)):
        reader = TemplateScreen(bank, mode)
        assert reader.valid == valid
        assert all((v is None) == valid for _, v in _audit(reader, grid))
    broken = (t, first, (-28, F(61, 2), -8), j)
    for mode in ("sum", "max"):
        failed = TemplateScreen(broken, mode)
        assert not failed.valid
        answer, value = _audit(failed, [(_features(2), 1)])[0]
        assert answer and value is not None
    assert not TemplateScreen(edge[:-1] + (t,)).valid
    assert not TemplateScreen((j,) + edge[1:]).valid
    outside = [(_features(1, 2*ETA), 1), (_features(2, z=2*OFFSET), 1),
               ((-1, 1, 1), 1), (_features(0), 0), (_features(3), 2)]
    assert all(v is not None for _, v in _audit(TemplateScreen(edge), outside))
    flat = TemplateScreen((t,) * 4)
    ties = [((F(1, 3) + e, 0, 0), 0) for e in (-F(1, 2**90), 0, F(1, 2**90))]
    flags = _audit(flat, ties)
    assert [b for b, _ in flags] == [False, False, True]
    assert flags[1][1].bounds(32) == (CUT, CUT)
    assert flat.work["validation_rows"] == 4
    result = {}
    bank = _ideal(16)
    inside = [(_features(s, e, e), 1) for s, e in product(range(1, 17), (-ETA, 0, ETA))]
    for name, batch in (("pass", inside), ("mixed", inside + outside[:2])):
        reader = TemplateScreen(bank)
        out = _audit(reader, batch)
        f = len(batch) - len(inside)
        assert reader.work == Counter(setup_entries=54, guards=len(batch),
                                      early_yes=24, early_no=24, exact_scores=f,
                                      validation_rows=18*bool(f), candidate_products=18*f)
        if f:
            assert out[-1][1].b is out[-2][1].b
        result[name] = dict.fromkeys(("exact_scores", "validation_rows", "candidate_products"), 0)
        result[name].update(reader.work)
        result[name]["baseline_candidate_products"] = len(batch)*len(bank)
    return dict(labels_and_offsets=4*len(grid), outside=len(outside), **result)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    print(json.dumps(checks(), indent=2))
