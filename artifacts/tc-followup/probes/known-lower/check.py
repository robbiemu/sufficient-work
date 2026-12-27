"""Count marked panels avoiding every histogram of thirteen probes."""

from fractions import Fraction
from math import comb


# Each triple gives a mark count, sum of bin indices, and weight per subset.
LAW = ((10, 53, 300), (11, 46, 50), (12, 40, 14),
       (13, 33, 5), (14, 27, 1))
BITS = 65  # Every coefficient counts at most 2**64 subsets.
MASK = (1 << BITS) - 1


def full_product():
    """Return the coefficients in x, evaluated at y = 2**BITS."""
    poly = [1] + [0] * max(t for t, _, _ in LAW)
    for j in range(8):
        for _ in range(8):
            for t in range(len(poly) - 1, 0, -1):
                poly[t] += poly[t - 1] << (BITS * j)
    return poly


def counts(poly):
    return tuple((poly[t] >> (BITS * s)) & MASK for t, s, _ in LAW)


def weight(ns):
    return sum(n * m for n, (_, _, m) in zip(ns, LAW))


def cases(poly, remaining, prefix=()):
    j = len(prefix)
    if remaining == 0:
        yield weight(counts(poly)), prefix + (0,) * (8 - j)
        return
    if remaining > 8 * (8 - j):
        return
    reduced = poly.copy()
    for k in range(min(8, remaining) + 1):
        if k:
            # Divide by 1 + x*y**j. The previous entry already holds the
            # quotient coefficient needed for the next degree.
            for t in range(1, len(reduced)):
                reduced[t] -= reduced[t - 1] << (BITS * j)
        yield from cases(reduced, remaining - k, prefix + (k,))


def check():
    toy = (7, 1, 4, 5, 6, 8, 3, 2)
    assert sum(x > y for i, x in enumerate(toy) for y in toy[i + 1:]) == 15
    bounds = tuple(32 * t + 4 * s - t * t // 4 for t, s, _ in LAW)
    assert min(bounds) >= 505
    poly = full_product()
    ns = counts(poly)
    total = weight(ns)
    assert total == 4_611_371_862_904
    best = (total, ())
    size = 0
    for case in cases(poly, 13):
        size += 1
        best = min(best, case)
    assert size == comb(20, 7) - 8 * comb(11, 7) == 74_880
    assert best == (231_449_819_300, (5, 0, 0, 0, 0, 0, 0, 8))
    assert 20 * best[0] > total
    print("Inversion lower bounds", bounds)
    print("Eligible subsets", ns)
    print("Probe histograms", size)
    print("Minimum at", best[1])
    print("Avoidance", best[0], "/", total, "=", best[0] / total)

    # At fourteen uniform probes the same law no longer suffices.
    mean = Fraction(weight([n * comb(64 - t, 14)
                            for n, (t, _, _) in zip(ns, LAW)]),
                    total * comb(64, 14))
    assert mean < Fraction(1, 20)
    print("Mean avoidance at fourteen uniform probes", float(mean))


if __name__ == "__main__":
    check()
