"""Exact, small checks of the paid two-line menus. Run with Python 3.11 -B."""

import sys
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "paid"))
from antipodal import antipodal_bound, gap_menu
from menu import exact_price, two_entry_price


def prices(period, phi, y, axis):
    """Least integral first radius at each open unit cell, given one axis."""
    def dist(delta):
        return min(delta % (2 * period), -delta % (2 * period))

    return tuple((dist(z + 2 * phi) + 1) // 2 if dist(z) <= 2 * y else period + 1
                 for z in range(1 - 2 * axis, 2 * period - 2 * axis, 2))


def direct(count, period, phi, y):
    """Try every integral menu up to translation, with no gap or cover search."""
    assert period >= count
    rows = [prices(period, phi, y, a) for a in range(period)]
    return min(max(map(min, zip(rows[0], *others)))
               for others in combinations(rows[1:], count - 1))


def check_witness(period, phi, y, x, axes):
    scale = lcm(*(F(v).denominator for v in (period, phi, y, x, *axes)))
    args = tuple(int(v * scale) for v in (period, phi, y))
    rows = [prices(*args, int(a * scale)) for a in axes]
    assert max(map(min, zip(*rows))) <= x * scale


def check_small():
    cases = 0
    for m, period in ((1, 4), (2, 16), (3, 6), (4, 5)):
        for phi, y in product(range(period // 2 + 1), repeat=2):
            best = min(F(direct(m, period * s, phi * s, y * s), s)
                       for s in range(1, 2 * m + 1))
            decisions = [exact_price(m, period, phi, y)]
            if m == 2:
                decisions.append(two_entry_price(period, phi, y))
            for result in decisions:
                if best > F(period, 2):
                    assert result is None
                else:
                    x, axes = result
                    assert x == best and len(axes) <= m
                    check_witness(period, phi, y, x, axes)
            cases += 1
    print("Direct integral menu prices across all candidate denominators matched", cases, "cases")

    tests = [F(3, 2), F(7, 4), F(9, 4), F(5, 2), F(49, 20)]
    tests += [F(3 * j, 5) for j in (2, 3, 4)]
    strict = []
    for y in tests:
        x, axes = antipodal_bound(3, 6, y)
        scale = lcm(x.denominator, y.denominator)
        hit = direct(3, 6 * scale, 3 * scale, int(y * scale)) <= x * scale
        assert hit == (axes is not None)
        if hit:
            check_witness(6, 3, y, x, axes)
        else:
            strict.append(str(y))
    assert strict == ["3/2", "7/4", "5/2", "49/20"]
    print("Strict first bounds among eight three-entry tests occurred at y =", ", ".join(strict))


def pairings(free):
    if not free:
        yield frozenset()
        return
    i = min(free)
    for step in (3, 4):
        for start in (i, (i - step) % 16):
            pair = (start, (start + step) % 16)
            if set(pair) <= free:
                for rest in pairings(free.difference(pair)):
                    yield rest.union([pair])


def pattern(pairs):
    fours = [a for a, b in pairs if (b - a) % 16 == 4]
    if any(4 <= (a - b) % 16 <= 12 for a, b in combinations(fours, 2)):
        return "disjoint"
    for t in range(16):
        shifted = {((a + t) % 16, (b + t) % 16) for a, b in pairs}
        if shifted == {(i, (i + 3) % 16) for i in range(0, 16, 2)}:
            return "alternating"
        if shifted == {(0, 4), (3, 7), (2, 5), (6, 9), (8, 11), (10, 13), (12, 15), (14, 1)}:
            return "overlapping"
    raise AssertionError(pairs)


def check_eight():
    counts = Counter(map(pattern, pairings(set(range(16)))))
    assert counts == dict(disjoint=176, overlapping=16, alternating=2)
    print("Pairings with strides 3 and 4 gave", ", ".join(f"{counts[k]} {k}" for k in sorted(counts)))

    for y in (F(3, 2), F(7, 4), F(24, 13), F(2), F(32, 15), F(13, 6)):
        x = 8 - y / 3 if y < 2 else F(7)
        length = x + y - 8
        d = 8 + y - x
        assert 2 * length <= d and 11 * length <= 16 - d
        assert 8 * length + 2 * d <= 16 and 5 * length + 3 * d <= 16
        if y < 2:
            assert 7 * length + 3 * d <= 16
            starts = [4 * j + r for j in range(4) for r in (0, length)]
        else:
            assert 8 * d == 16 + 8 * length
            starts = range(0, 16, 2)
        check_witness(16, 8, y, x, [(p + y) % 16 for p in starts])
        claimed, axes = exact_price(8, 16, 8, y)
        assert x == claimed
        check_witness(16, 8, y, x, axes)
        print(f"Eight entries at y = {y} gave x = {x} with both constructions")
    for y, before in ((F(7, 4), F(415, 56)), (F(32, 15), F(1679, 240))):
        assert gap_menu(8, 16, y, before) is None
    print("Both saved predecessor prices were rejected")


if __name__ == "__main__":
    check_small()
    check_eight()
