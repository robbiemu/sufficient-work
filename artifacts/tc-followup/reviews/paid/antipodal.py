"""The first packing bound and its equality cases for opposed lines."""

from fractions import Fraction as F
from math import ceil, floor, gcd, lcm


def antipodal_bound(entries, period, y):
    """Return the lower radius and an attaining menu, or None for a strict bound."""
    period, y = F(period), F(y)
    if period <= 0 or entries < 1:
        raise ValueError("Use a positive period and count")
    count = 2 * entries
    h = period / count
    if not h <= y <= period / 2:
        raise ValueError("Use a feasible radius capped at half the period")
    u = 2 * y / h
    whole = floor(u)
    fraction = u - whole
    base = period / 2 + h - y

    if not fraction:
        stride = whole - 1
        cycles = gcd(count, stride)
        if (count // cycles) % 2:
            return base, None
        starts = [((a + j * stride) % count) * h
                  for a in range(cycles) for j in range(0, count // cycles, 2)]
        return base, tuple((s + y) % period for s in starts)

    low = fraction / whole
    denominator = count - whole - 1
    high = (1 - fraction) / denominator if denominator else None
    excess = low if high is None else min(low, high)
    x = base + h * excess
    length = h * (1 + excess)
    separation = period / 2 + y - x
    if high == low:
        ring = count - 1
        stride = whole - 1
        if gcd(ring, stride) != 1:
            return x, None
        order = [(j * stride) % ring for j in range(ring)]
        pairs = [(0, order[1]), (ring, order[-1])]
        pairs.extend(zip(order[2:-1:2], order[3:-1:2]))
    else:
        stride = whole - 1 if low == excess else count - whole
        if entries % stride:
            return x, None
        pairs = [(j, j + stride)
                 for a in range(stride) for j in range(a, count, 2 * stride)]

    axes = []
    for p, q in pairs:
        start, other = p * length, q * length
        if (other - start) % period != separation:
            start, other = other, start
        assert (other - start) % period == separation
        axes.append((start + y) % period)
    return x, tuple(axes)


def gap_menu(entries, period, y, x):
    """Find a cover by matching ordered interval starts at a fixed rational price."""
    period, y, x = map(F, (period, y, x))
    if entries < 1 or period <= 0 or min(x, y) < 0 or 2 * max(x, y) > period:
        raise ValueError("Use a positive count and period and capped nonnegative radii")
    count = 2 * entries
    if min(x, y) * count < period or x + y < period / 2 + period / count:
        return None
    if max(x, y) == period / 2:
        return tuple(j * period / entries for j in range(entries))

    scale = lcm(period.denominator, y.denominator, x.denominator, (period / 2).denominator)
    total = int(scale * period)
    length = int(scale * (x + y - period / 2))
    delta = int(scale * (period / 2 + y - x))
    shortest = ceil(F(delta, length))
    longest = count - ceil(F(total - delta, length))
    if shortest > longest:
        return None

    # cap[i][j] bounds p[j] - p[i] in the lifted, sorted list of starts.
    cap = [[min(((j - i) % count) * length, total) - (total if i > j else 0)
            for j in range(count)] for i in range(count)]
    neighbors = [[] for _ in range(count)]
    for i in range(count):
        for j in range(i + 1, count):
            offsets = {}
            if shortest <= j - i <= longest:
                offsets[delta] = i
            if shortest <= count - j + i <= longest:
                offsets[total - delta] = j
            for offset, first in offsets.items():
                neighbors[i].append((j, offset, first))
                neighbors[j].append((i, -offset, first))

    def match(unused, bounds, starts):
        if not unused:
            return tuple((F(bounds[0][i], scale) + y) % period for i in starts)
        choices = None
        for i in sorted(unused):
            allowed = [(j, off, first) for j, off, first in neighbors[i]
                       if j in unused and -bounds[j][i] <= off <= bounds[i][j]]
            if not allowed:
                return None
            if choices is None or len(allowed) < len(choices):
                pivot, choices = i, allowed
        for j, off, first in choices:
            # Shortest paths after fixing p[j] - p[pivot] = off can use either
            # new directed edge. Traversing both gives a removable closed walk.
            tightened = []
            for row in bounds:
                forward = row[pivot] + off
                backward = row[j] - off
                tightened.append([min(old, forward + via_j, backward + via_pivot)
                                  for old, via_j, via_pivot in zip(row, bounds[j], bounds[pivot])])
            axes = match(unused - {pivot, j}, tightened, starts + (first,))
            if axes is not None:
                return axes
        return None

    return match(set(range(count)), cap, ())
