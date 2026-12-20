"""Exact checks for the range induction in scan.md and CappedEnergy.lean."""

from fractions import Fraction
from functools import cache
from itertools import product

ETA = Fraction(1, 4)
DEGREE = 256
LIMIT = DEGREE * ETA


def excess(x):
    return max(0, abs(x) - 1)


@cache
def capped(x):
    assert x * x <= LIMIT
    return ETA * (1 - (1 - x * x / LIMIT) ** DEGREE)


def pairs():
    tested = positive = 0
    inputs = [Fraction(i, 4) for i in range(-16, 17)]
    for x in inputs:
        assert 0 <= capped(x) <= min(ETA, x * x)
        if x * x >= ETA:
            assert capped(x) >= ETA / 2
        for y in inputs:
            # Bound the parent without calling the cap on it.
            children = capped(x) + capped(y)
            for t in (-1, 1):
                parent = x + t * y
                assert excess(parent) <= excess(x) + excess(y) + 2 * children / ETA
                assert parent * parent <= LIMIT
                positive += excess(parent) > 0
                tested += 1
            mean = (capped(x + y) + capped(x - y)) / 2
            coeff = (capped(x + y) - capped(x - y)) / 2
            assert abs(coeff) <= mean <= children
            assert abs(coeff) <= ETA / 2
            assert coeff * coeff <= children * ETA / 2
    # At N=4 the same height allows |x|<=1. A parent outside that range
    # can give a negative polynomial, so the proof must check range first.
    assert ETA * (1 - (1 - 2**2 / (4 * ETA)) ** 4) == -20
    print(f"{tested} signed pairs, {positive} positive excesses, out-of-range value -20")


def walsh():
    # This fixture uses parameters satisfying all numerical select_spec hypotheses.
    # At most two slots per call, so Cauchy–Schwarz gives a rough bound of 1/2
    # for every signing on each permitted row of squared norm at most 1/8.
    height, degree, eta, delta, bound = 2, 33800, Fraction(1, 8), Fraction(1, 2), 65
    assert eta <= Fraction(1, 4) and height * delta == 1
    assert 1 + height * 4 / eta == bound and bound**2 == degree * eta
    assert 2 * eta == delta**2
    base = 4 * bound**2
    unit = base**degree
    denominator = 8 * unit

    @cache
    def numerator(x):
        z = int(2 * x)
        assert z == 2 * x and z * z <= base
        return unit - (base - z * z) ** degree

    # Compare both proposals at each level of the all-plus walk.
    rows = [[Fraction(1 - 2 * ((i & j).bit_count() % 2), 2) for j in range(4)] for i in range(4)]
    trace = []
    while len(rows[0]) > 1:
        trace.append([sum(x * x for x in row) for row in rows])
        updated = []
        for row in rows:
            old = sum(map(numerator, row))
            assert old <= 2 * denominator
            for signs in product((1, -1), repeat=len(row) // 2):
                new = [x + t * y for x, y, t in zip(row[::2], row[1::2], signs)]
                assert denominator * (sum(map(excess, new)) - sum(map(excess, row))) <= 16 * old
                assert max(abs(x) for x in new) <= 1 + sum(map(excess, new))
                assert sum(map(numerator, new)) <= old + denominator // 2
            updated.append([x + y for x, y in zip(row[::2], row[1::2])])
        rows = updated
    trace.append([row[0] ** 2 for row in rows])
    assert trace == [[1, 1, 1, 1], [2, 0, 2, 0], [4, 0, 0, 0]]
    assert [excess(row[0]) for row in rows] == [1, 0, 0, 0]
    assert all(sum(energies) == 4 for energies in trace)
    print("Walsh, mean square 1 throughout, first-row square 1 -> 2 -> 4, final excess 1")


if __name__ == "__main__":
    pairs()
    walsh()
