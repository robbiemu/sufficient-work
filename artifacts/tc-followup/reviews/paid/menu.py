"""Exact covering prices for two rotating lines, in rational angular units."""

import argparse
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, floor, lcm

from antipodal import gap_menu


def distance(a, b, period):
    forward = (a - b) % period
    return min(forward, period - forward)


def two_entry_price(period, phi, y):
    """Return the least x and one pair of axes for every feasible y."""
    period, phi, y = map(F, (period, phi, y))
    half = period / 2
    h = period / 4
    if period <= 0 or not 0 <= phi <= half or not 0 <= y <= half:
        raise ValueError("The angle and both radii use a positive circle period")
    if y < h:
        return None
    a = half - y
    if a == 0:
        return h, (F(0), half)

    spread = half - phi - a
    close = min(phi - 3 * a, (phi - a) / 3)
    b = min(h, max(0, spread, close))
    spacing = half if b == 0 or b <= spread else 2 * max(a, b)
    return half - b, (F(0), spacing)


def integer_angles(*values):
    values = tuple(map(F, values))
    scale = lcm(*(v.denominator for v in values))
    return scale, tuple(int(v * scale) for v in values)


def grid_menu(entries, period, phi, y, x):
    """Find a continuous-circle cover by at most entries, or return None."""
    scale, (length, shift, second, first) = integer_angles(period, phi, y, x)
    if entries < 1 or length <= 0 or min(first, second, shift) < 0:
        raise ValueError("Expected a positive count and period and nonnegative angles")
    if 2 * max(first, second, shift) > length:
        raise ValueError("Use the radius and separation capped at half the period")

    # Twice each midpoint gives an odd integer, including at the wraparound.
    mask = 0
    for cell in range(length):
        mid = 2 * cell + 1
        if (distance(mid, 0, 2 * length) <= 2 * second
                and distance(mid + 2 * shift, 0, 2 * length) <= 2 * first):
            mask |= 1 << cell

    width = mask.bit_count()
    if entries * width < length:
        return None
    full = (1 << length) - 1
    masks = [((mask << j) | (mask >> (length - j))) & full for j in range(length)]

    @lru_cache(maxsize=None)
    def complete(missing, remaining):
        if not missing:
            return ()
        if missing.bit_count() > remaining * width:
            return None
        first_missing = missing & -missing
        candidates = [j for j, cover in enumerate(masks) if cover & first_missing]
        candidates.sort(key=lambda j: (missing & ~masks[j]).bit_count())
        for j in candidates:
            left = missing & ~masks[j]
            suffix = complete(left, remaining - 1)
            if suffix is not None:
                return (j,) + suffix
        return None

    suffix = complete(full & ~mask, entries - 1)
    if suffix is None:
        return None
    return tuple(F(j, scale) for j in (0,) + suffix)


def exact_price(entries, period, phi, y):
    """Return the optimum x and a menu for a rational price, or None."""
    scale, (length, separation, radius) = integer_angles(period, phi, y)
    if entries < 1 or length <= 0 or not 0 <= 2 * separation <= length:
        raise ValueError("Expected a positive count and period and an in-range angle")
    if not 0 <= 2 * radius <= length:
        raise ValueError("Cap the task-two radius at half the period")
    if 2 * entries * radius < length:
        return None
    h = F(length, 2 * entries)
    half = F(length, 2)
    candidates = sorted({
        F(n, d * scale)
        for d in range(1, 2 * entries + 1)
        for n in range(ceil(h * d), floor(half * d) + 1)
    })

    def decide(x):
        if 2 * separation == length:
            return gap_menu(entries, period, y, x)
        return grid_menu(entries, period, phi, y, x)

    lo, hi = 0, len(candidates) - 1
    while lo < hi:
        mid = (lo + hi) // 2
        if decide(candidates[mid]) is None:
            lo = mid + 1
        else:
            hi = mid
    x = candidates[lo]
    axes = decide(x)
    assert axes is not None
    return x, axes


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("entries", type=int)
    parser.add_argument("period", type=F)
    parser.add_argument("phi", type=F)
    parser.add_argument("y", type=F)
    args = parser.parse_args()
    result = exact_price(args.entries, args.period, args.phi, args.y)
    if result is None:
        print("infeasible")
    else:
        print("x =", result[0])
        print("axes =", ", ".join(map(str, result[1])))
