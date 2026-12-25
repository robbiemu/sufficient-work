#!/usr/bin/env python3
"""Strict T2d comparison on exact rational logits, folded feature dot and cutoff.

Python 3.10+. Run directly for small controls. No floating-point operations are
needed. A finite resource budget can still be exhausted, particularly when
grouping exponents at the uniform-score cutoff (see record 93584212).
"""

from collections.abc import Sequence
from fractions import Fraction as F
from itertools import count
import json

if __package__:
    from .audit_tc_t2_rational_ties import exact_tie
else:
    from audit_tc_t2_rational_ties import exact_tie


def _rational(value):
    if type(value) not in (int, F):
        raise TypeError("expected an int or Fraction")
    return value


def _inputs(a, b, y, t, h):
    for row in (a, b):
        if not isinstance(row, Sequence) or isinstance(row, (str, bytes, bytearray)):
            raise TypeError("expected a sequence of rational logits")
    a, b = tuple(map(_rational, a)), tuple(map(_rational, b))
    if not a or len(a) != len(b):
        raise ValueError("expected equal nonzero class counts")
    for label in (y, t):
        if type(label) is not int or not 0 <= label < len(a):
            raise ValueError("expected integer labels in range")
    return a, b, F(_rational(h))


def _exp_neg(x, bits):
    """Integer endpoints for 2**bits * exp(-x), x >= 0."""
    if x == 0:
        return 1 << bits, 1 << bits
    if x >= bits:  # e > 2
        return 0, 1

    # Scale the argument to p/q in (0, 1). Keep term magnitudes and the
    # alternating sum on a common grid, rounding every division outwards.
    s = (x.numerator // x.denominator).bit_length()
    p, q = x.numerator, x.denominator << s
    guard = s + bits.bit_length() + 6
    unit = 1 << (bits + guard)
    lo = hi = term_lo = term_hi = unit
    for n in count(1):
        term_lo = term_lo * p // (q * n)
        term_hi = -(-term_hi * p // (q * n))
        if n % 2:
            lo -= term_hi
            hi -= term_lo
        else:
            lo += term_lo
            hi += term_hi
        if term_lo == 0:
            # This interval covers two consecutive partial sums, hence the limit.
            break

    # Each term spans <= 3 grid steps (width contracts by at least n
    # before rounding), and n <= bits + guard + 2 by n! >= 2**(n-1).
    # Each squaring on [0,1] at most doubles width and adds two steps.
    # Thus 2**s * (3*n + 2) < 2**guard, leaving <= 2 final grid steps.
    lo, hi = max(0, lo), min(unit, hi)
    for _ in range(s):
        lo = lo * lo // unit
        hi = -(-hi * hi // unit)
    return lo >> guard, -(-hi >> guard)


def _residuals(logits, label, bits):
    anchor = max(logits)
    weights = [_exp_neg(anchor - x, bits) for x in logits]
    zlo = sum(lo for lo, _ in weights)
    zhi = sum(hi for _, hi in weights)
    # Unnormalized residual at the label is its weight minus Z. Cancel
    # that identical weight first. The other residuals stay unchanged.
    lo, hi = weights[label]
    weights[label] = hi - zhi, lo - zlo
    return weights, zlo, zhi


def _bounds(a, b, y, t, h, bits):
    left, al, au = _residuals(a, y, bits)
    right, bl, bu = _residuals(b, t, bits)
    lo = hi = 0
    for u, v in zip(left, right, strict=True):
        products = [x * z for x in u for z in v]
        lo += min(products)
        hi += max(products)
    # Each denominator contains an exact unit weight at the maximum.
    # Both grid scales cancel. Check all corners, including for h < 0.
    scores = [h * n / d for n in (lo, hi) for d in (al * bl, au * bu)]
    return min(scores), max(scores)


def score_bounds(a, b, y, t, h, bits):
    """Rational enclosure with shifted exponential grid spacing 2**(-bits)."""
    a, b, h = _inputs(a, b, y, t, h)
    if type(bits) is not int or bits < 1:
        raise ValueError("expected positive integer precision")
    return _bounds(a, b, y, t, h, bits)


def exact_decision(a, b, y, t, h, tau):
    """Decide h * (softmax(a) - e_y) dot (softmax(b) - e_t) > tau.

    The answer is an exact Boolean. The softmax values are only enclosed.
    exact_tie tests whether the denominator-cleared symbolic score difference
    vanishes, grouping equal rational exponents at the only possible cutoff.
    """
    a, b, h = _inputs(a, b, y, t, h)
    tau = _rational(tau)
    if exact_tie(a, b, y, t, h, tau):
        return False
    # Only after tie exclusion does lo == tau imply strict acceptance.
    # For fixed finite inputs the intervals converge by continuity with
    # positive denominators, so every remaining comparison separates.
    bits = 32
    while True:
        lo, hi = _bounds(a, b, y, t, h, bits)
        if lo >= tau:
            return True
        if hi <= tau:
            return False
        bits *= 2


def _boundary_controls():
    # tau is a power of two, so its two binary64 neighbors are asymmetric.
    tau = F(1, 4)
    cuts = (tau - F(1, 2**55), tau, tau + F(1, 2**54))
    decisions = {}
    for delta in (-F(1, 1024), F(0), F(1, 1024)):
        # No bias. W x, W v for x=(1,0), v=(-1,1), H=-1.
        rows = ((0, 0), (-1 + delta, -2 + delta), (-1, -1), (0, -1))
        a = tuple(u for u, _ in rows)
        b = tuple(v - u for u, v in rows)
        args = (a, b, 0, 1, -1)
        assert exact_tie(*args, tau) == (delta == 0)
        flags = [exact_decision(*args, cut) for cut in cuts]
        # With w=exp(-1), r=exp(-1+delta), the score minus 1/4 is
        # (r-w)(5+w) / [4(1+w)(2+w+r)].
        assert flags == [delta > 0 or (delta == 0 and cut < tau) for cut in cuts]
        lo, hi = score_bounds(*args, 80)
        if delta:
            assert (lo > cuts[-1]) if delta > 0 else (hi < cuts[0])
        else:
            assert cuts[0] < lo <= tau <= hi < cuts[-1]
        shifted = (tuple(z + 2**100 for z in a), tuple(z - 2**100 for z in b), 0, 1, -1)
        assert score_bounds(*shifted, 80) == (lo, hi)
        assert [exact_decision(*shifted, cut) for cut in cuts] == flags
        decisions[str(delta)] = flags
    # Both perturbed entries are within half the smallest adjacent BF16
    # spacing at -1 and -2. Rounding W to nearest collapses both to delta=0.
    assert F(1, 1024) < F(1, 2) * F(1, 256)
    assert decisions["1/1024"][1] and not decisions["0"][1]
    assert not decisions["-1/1024"][0] and decisions["0"][0]
    return decisions


def _other_controls():
    for h in (-1, 0, 1):
        for cut in (-1, 0, 1):
            assert exact_decision((3,), (-5,), 0, 0, h, cut) == (cut < 0)
        for t in (0, 1):
            args = ((0, 0), (0, -1000), 0, t, h)
            assert exact_decision(*args, 0) == (h > 0 if t == 0 else h < 0)
    # For t=0, h=1 the score is 1/(1+exp(1000)). A binary64 tail
    # underflows. The two positive cutoffs force high precision refinement.
    args = ((0, 0), (0, -1000), 0, 0, 1)
    assert score_bounds(*args, 32)[0] == 0
    assert exact_decision(*args, F(1, 2**1600))
    assert not exact_decision(*args, F(1, 2**1200))

    # All operands of (1024,0), (1024,1/4) against (1,1), (1,0)
    # are BF16-exact. BF16 output storage rounds 1024.25 to 1024.
    b = (1024, 1024)
    assert exact_decision((1024, F(4097, 4)), b, 0, 0, 1, F(53, 100))
    assert not exact_decision(b, b, 0, 0, 1, F(53, 100))

    args = ((F(1, 3),) * 3, (F(-1, 7),) * 3, 1, 2, F(2, 5))
    assert score_bounds(*args, 8) == (F(-2, 15), F(-2, 15))
    assert not exact_decision(*args, F(-2, 15))
    for invalid in (
        ((), (), 0, 0, 0, 0), ((1,), b, 0, 0, 0, 0),
        (b, b, -1, 0, 0, 0), (b, b, 0, 2, 0, 0), (b, b, 0, True, 1, 0),
        ((0, float("nan")), b, 0, 0, 0, 0), (b, b, 0, 0, float("inf"), 0),
        (b, b, 0, 0, 0, 0.0),
    ):
        try:
            exact_decision(*invalid)
        except (TypeError, ValueError):
            continue
        raise AssertionError("accepted malformed inputs")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to enable the controls")
    _other_controls()
    print(json.dumps({"strict_at_predecessor_cutoff_successor": _boundary_controls()}, indent=2))
