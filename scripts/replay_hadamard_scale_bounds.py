#!/usr/bin/env python3
"""Verify worst-case squared reconstruction errors for symmetric group quantization.

The group maximum is normalized to one in each bound. A radius a gives grid
points k*a/q for integers -q <= k <= q. All arithmetic, including the bounds
on square roots, is rational. Run with Python 3 and its standard library.
"""

from collections import defaultdict
from fractions import Fraction
from math import isqrt


Q = 7
F = Fraction


def quantize(value, step):
    code = max(-Q, min(Q, round(F(value) / step)))
    return code * step


def squared_error(values, step):
    return sum((value - quantize(value, step)) ** 2 for value in values)


def optimum_scale(values, clipped):
    """Sweep all code changes for a rational group and minimize SSE on each interval."""
    magnitudes = [abs(F(value)) for value in values if value]
    if not magnitudes:
        return F(0), F(0)
    peak = max(magnitudes)
    last = peak / Q if clipped else 2 * peak
    events = defaultdict(list)
    events[last] = []
    for value in magnitudes:
        for code in range(1, Q + 1):
            boundary = 2 * value / (2 * code - 1)
            if boundary < last:
                events[boundary].append((value, code))

    # The codes start at Q for positive inputs. At each boundary the code
    # drops by one. Both neighboring quadratics agree at the shared endpoint.
    energy = sum(value**2 for value in magnitudes)
    dot = Q * sum(magnitudes)
    code_energy = Q**2 * len(magnitudes)
    best = (energy, F(0))
    left = F(0)
    for right in sorted(events):
        step = min(right, max(left, dot / code_energy)) if code_energy else left
        loss = energy - 2 * step * dot + step**2 * code_energy
        best = min(best, (loss, step))
        for value, code in events[right]:
            dot -= value
            code_energy -= 2 * code - 1
        left = right
    return best


def check_fixed_scale(group, radius):
    """The peak and first grid midpoint attain the single-radius bound."""
    midpoint = radius / (2 * Q)
    values = [F(1)] + [midpoint] * (group - 1)
    energy = sum(value**2 for value in values)
    bound = ((1 - radius) ** 2 + (group - 1) * midpoint**2) / energy
    assert squared_error(values, 2 * midpoint) == bound * energy
    return bound


def bank_certificate(group, radii, weights, minimum_tail=None):
    """Bound the best candidate by a weighted average and check all breakpoints.

    Write F(t) for weighted scalar SSE. Between code changes F(t)-R*t^2
    is convex for R <= 1. Its maximum on each closed interval occurs at an
    endpoint. For a distinguished magnitude u >= minimum_tail, include that
    boundary as well. All other magnitudes can maximize the same expression.
    """
    assert sum(weights) == 1 and all(weight >= 0 for weight in weights)
    assert len(weights) == len(radii) and all(0 < radius <= 1 for radius in radii)
    points = {F(0), F(1)}
    if minimum_tail is not None:
        points.add(minimum_tail)
    for radius in radii:
        points.update(radius * (2 * k + 1) / (2 * Q) for k in range(Q))
    loss = {
        t: sum(weight * (t - quantize(t, radius / Q)) ** 2
               for weight, radius in zip(weights, radii))
        for t in points
    }
    n = group - 1
    if minimum_tail is None:
        ratios = {(t,): (loss[1] + n * loss[t]) / (1 + n * t**2) for t in points}
    else:
        ratios = {
            (u, v): (loss[1] + loss[u] + (n - 1) * loss[v]) / (1 + u**2 + (n - 1) * v**2)
            for u in points if u >= minimum_tail
            for v in points
        }
    bound = max(ratios.values())
    assert bound < 1
    maximizers = {key for key, value in ratios.items() if value == bound}
    return bound, maximizers, len(points), len(ratios)


def root_bounds(value, denominator):
    floor = isqrt(value * denominator**2)
    exact = floor**2 == value * denominator**2
    return F(floor, denominator), F(floor if exact else floor + 1, denominator)


def extremal_energy(group):
    """Enclose E=sum_i (sqrt(q^2+i)-sqrt(q^2+i-1))^2 for i=1,...,g-1.

    For roots s,t with s^2-t^2=1 the increment equals 1/(s+t).
    Its square also lies between 1/(4*s^2-2) and 1/(4*t^2).
    """
    denominator = 10**24
    roots = [root_bounds(Q**2 + i, denominator) for i in range(group)]
    lower = upper = F(0)
    for (previous_lo, previous_hi), (next_lo, next_hi) in zip(roots, roots[1:]):
        lower += 1 / (previous_hi + next_hi) ** 2
        upper += 1 / (previous_lo + next_lo) ** 2
    simple_lower = sum(F(1, 4 * (Q**2 + i) - 2) for i in range(1, group))
    simple_upper = sum(F(1, 4 * (Q**2 + i - 1)) for i in range(1, group))
    assert simple_lower <= lower <= upper <= simple_upper < F(4, 9)
    return lower, upper, simple_lower


def outward_decimals(lower, upper, places=15):
    scale = 10**places
    left = lower.numerator * scale // lower.denominator
    right = -(-upper.numerator * scale // upper.denominator)
    return (f"{left // scale}.{left % scale:0{places}d}",
            f"{right // scale}.{right % scale:0{places}d}")


def check_banks():
    # Each row gives the radii, the proof weights, the expected bound and
    # the magnitudes at which the finite certificate is tight.
    banks = [
        (16, (F(1), F(14, 15)), (F(6944, 13469), F(6525, 13469)),
         F(869, 13469), {(F(1, 15),), (F(1, 14),)}),
        (16, (F(1), F(7, 8)), (F(119, 239), F(120, 239)),
         F(15, 239), {(F(1, 16),), (F(1, 14),)}),
        (128, (F(1), F(4, 7)), (F(24984, 51395), F(26411, 51395)),
         F(12979, 51395), {(F(2, 49),), (F(1, 14),)}),
    ]
    for group, radii, weights, expected, expected_points in banks:
        bound, maximizers, _, count = bank_certificate(group, radii, weights)
        assert (bound, maximizers) == (expected, expected_points)
        print(f"g={group}   radii {', '.join(map(str, radii))}   bank bound {bound}"
              f"   {count} endpoints")


def check_adaptive():
    # When all nonanchors have magnitude <= 1/q, the sorted vector lies in
    # the cone of prefix rays (q,1,...,1,0,...,0). The vector (1,d_1,...,d_n)
    # has inner product one with each unit ray, where d_i is the root increment
    # in extremal_energy. This supplies the near-axis bound E/(1+E).
    # The rational far-region checks below use one distinguished tail >= 1/q.
    cases = [
        (16, (F(1), F(7, 8)), (F(1, 2), F(1, 2)),
         F(835, 13881), (F(3, 16), F(1, 14))),
        (128, (F(1), F(3, 4), F(9, 16)), (F(4, 9), F(1, 9), F(4, 9)),
         F(66767, 276327), (F(1, 7), F(9, 224))),
    ]
    for group, radii, weights, expected, witness in cases:
        far, maximizers, points, pairs = bank_certificate(group, radii, weights, F(1, Q))
        assert (far, maximizers) == (expected, {witness})
        lower, upper, simple_lower = extremal_energy(group)
        assert far < simple_lower / (1 + simple_lower)
        lo, hi = outward_decimals(lower / (1 + lower), upper / (1 + upper))
        print(f"g={group}   far bound {far}   {points} endpoints, {pairs} pairs"
              f"   adaptive minimax in [{lo}, {hi}]")


def check_witnesses():
    assert check_fixed_scale(16, F(1)) == F(15, 211)
    assert check_fixed_scale(128, F(1)) == F(127, 323)
    assert check_fixed_scale(16, F(14, 15)) == F(1, 15)
    assert check_fixed_scale(128, F(4, 7)) == F(949, 2909)

    # This rational group is the angular bisector of two competing code rays.
    bisector = [15] + [1] * 15
    for clipped in (True, False):
        sse, step = optimum_scale(bisector, clipped)
        assert sse == squared_error(bisector, step) == 15
    assert F(sse, sum(x**2 for x in bisector)) == F(1, 16)

    # Taking the first coordinate as the linear output reverses the ranking.
    group = [15] + [6] * 15
    assert squared_error(group, F(15, Q)) == F(135, 49)
    assert squared_error(group, F(14, Q)) == 1
    assert (quantize(15, F(15, Q)), quantize(15, F(14, Q))) == (15, 14)

    # Padding the group range can give a smaller optimum than clipping it.
    group = [F(7), F(11, 10)]
    assert optimum_scale(group, True) == (F(1, 100), F(1))
    assert optimum_scale(group, False) == (F(4, 925), F(431, 370))
    print("Verified four sharp fixed-radius witnesses, two scale domains,"
          " the two-level bisector and the linear-output reversal.")


if __name__ == "__main__":
    check_witnesses()
    check_banks()
    check_adaptive()
