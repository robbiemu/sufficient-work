"""Linear-storage threshold sweep for centered top-k alignment bounds."""

from fractions import Fraction
from numbers import Rational


class OrderedWeights:
    def __init__(self, weights):
        self.weights = weights
        self.count = self.total = 0
        self.counts = [0] * (len(weights) + 1)
        self.sums = [0] * (len(weights) + 1)
        self.rank = [0] * len(weights)
        for rank, i in enumerate(sorted(range(len(weights)), key=lambda i: (weights[i], i)), 1):
            self.rank[i] = rank

    def update(self, i, sign):
        value = sign * self.weights[i]
        self.count += sign
        self.total += value
        j = self.rank[i]
        while j < len(self.counts):
            self.counts[j] += sign
            self.sums[j] += value
            j += j & -j

    def largest_sum(self, quantity):
        assert 0 <= quantity <= self.count
        omit = self.count - quantity
        if not omit:
            return self.total
        pos = 0
        prefix_sum = 0
        step = 1 << ((len(self.counts) - 1).bit_length() - 1)
        while step:
            nxt = pos + step
            if nxt < len(self.counts) and self.counts[nxt] <= omit:
                omit -= self.counts[nxt]
                prefix_sum += self.sums[nxt]
                pos = nxt
            step //= 2
        assert omit == 0
        return self.total - prefix_sum


def supports(lower, upper, k, objectives):
    """Yield each threshold and its exact maximum additive sums at once."""
    n = len(lower)
    assert 0 < k < n and len(upper) == n
    assert all(len(v) == n for v in objectives)
    low = [(x, -i) for i, x in enumerate(lower)]
    high = [(x, -i) for i, x in enumerate(upper)]
    assert all(l <= u for l, u in zip(low, high))
    by_low = sorted(range(n), key=low.__getitem__, reverse=True)
    by_high = sorted(range(n), key=high.__getitem__, reverse=True)
    flexible = [OrderedWeights(v) for v in objectives]
    forced_sum = [0] * len(objectives)
    forced = 0
    for eligible, row in enumerate(by_high, 1):
        threshold = high[row]
        for tree in flexible:
            tree.update(row, 1)
        while forced < n and low[by_low[forced]] >= threshold:
            entering = by_low[forced]
            for idx, tree in enumerate(flexible):
                tree.update(entering, -1)
                forced_sum[idx] += tree.weights[entering]
            forced += 1
        if forced <= k <= eligible:
            yield threshold, tuple(part + tree.largest_sum(k - forced)
                                   for part, tree in zip(forced_sum, flexible))


def all_set_bounds(lower, upper, selected, centered_norm2, dots, residual_radii,
                   projected_distances):
    """Bound every compatible full top set, preserving rational arithmetic."""
    k = len(selected)
    weights = dots, residual_radii, projected_distances
    exact = isinstance(centered_norm2, Rational) and all(
        isinstance(value, Rational) for vector in weights for value in vector
    )
    if exact:
        # Convert fixed-width integer components before the sweep can overflow them.
        centered_norm2 = Fraction(int(centered_norm2.numerator), int(centered_norm2.denominator))
        dots, residual_radii, projected_distances = (
            [Fraction(int(value.numerator), int(value.denominator)) for value in vector]
            for vector in weights
        )
    names = range(len(lower))
    sign = [-1 if i in selected else 1 for i in names]
    objectives = ([-x for x in dots],
                  [s * r for s, r in zip(sign, residual_radii)],
                  [s * r for s, r in zip(sign, projected_distances)])
    base = [sum(dots[i] for i in selected), sum(residual_radii[i] for i in selected),
            sum(projected_distances[i] for i in selected)]
    dot_lower, ratio_lower, count = None, None, 0
    for _, support in supports(lower, upper, k, objectives):
        loss, residual, distance = (a + b for a, b in zip(base, support))
        denominator = 4 * k * k
        if exact:
            numerator = denominator * centered_norm2 - 4 * k * loss - residual ** 2
            lower_dot = numerator / denominator
            positive_ratio = (
                numerator / (numerator + 2 * (residual ** 2 + distance ** 2))
                if numerator > 0 else -1
            )
        else:
            lower_dot = centered_norm2 - loss / k - (residual / (2 * k)) ** 2
            half_diff_sq = (residual ** 2 + distance ** 2) / denominator
            positive_ratio = lower_dot / (lower_dot + 2 * half_diff_sq) if lower_dot > 0 else -1
        dot_lower = lower_dot if dot_lower is None else min(dot_lower, lower_dot)
        ratio_lower = positive_ratio if ratio_lower is None else min(ratio_lower, positive_ratio)
        count += 1
    assert count
    return dot_lower, ratio_lower, count
