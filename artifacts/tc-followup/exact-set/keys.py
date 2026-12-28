"""Exact scores and a total interval pair decoder. Standard library only."""
from fractions import Fraction


def key(dot, norm2, i):
    """Key for dot / sqrt(norm2) in common units. Larger wins."""
    if type(norm2) is not int or norm2 <= 0 or type(dot) is not int:
        raise ValueError('integer dot and positive integer squared length required')
    return (Fraction(dot * abs(dot), norm2), -i)


def paid_pair(bounds, k, score):
    """Closed integer tick boxes. Each score callback returns (dot, norm2)."""
    n = len(bounds)
    if type(k) is not int or not 0 < k < n:
        raise ValueError('expected a nonempty proper cut')
    low = [key(a, 1, i) for i, (a, _) in enumerate(bounds)]
    high = [key(b, 1, i) for i, (_, b) in enumerate(bounds)]
    if any(a > b for a, b in zip(low, high)):
        raise ValueError('empty interval')
    paid = []
    while True:
        order = sorted(range(n), key=low.__getitem__, reverse=True)
        i = order[k-1]
        j = max(order[k:], key=high.__getitem__)
        if low[i] > high[j]:
            return sorted(order[:k]), paid
        # A paid row is a point. Both endpoints cannot be points here.
        for r in (i, j):
            if low[r] == high[r]:
                continue
            value = key(*score(r), r)
            if not low[r] <= value <= high[r]:
                raise ValueError('purchased score outside its reported box')
            low[r] = high[r] = value
            paid.append(r)
