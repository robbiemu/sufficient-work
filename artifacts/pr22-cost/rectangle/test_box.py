"""Exhaustive tiny integer boxes and adverse cases for the universal index."""
from itertools import product
import random
from unittest import TestCase, main

from box import Index, Limit, UNDECIDED, certify, corner, enclose


def worlds(box):
    cells = [range(lo, hi + 1) for tile in box for row in tile for lo, hi in row]
    for values in product(*cells):
        it = iter(values)
        yield [[(next(it), next(it)) for _ in tile] for tile in box]


def outcomes(table, ceiling):
    points = []
    for m in range(1 << len(table)):
        choices = [t[m // (2**i) % 2] for i, t in enumerate(table)]
        first, second = (sum(t[k] for t in choices) for k in (0, 1))
        if second <= ceiling:
            points.append((first, m))
    return min(points)[1] if points else None


def omit_duplicates(answers):
    return tuple(dict.fromkeys(i for i in answers if i is not None))


class Boxes(TestCase):
    def compare(self, box):
        best, rows, counts = certify(box)
        loaded = Index.unpack(best.pack())
        self.assertEqual(loaded, best)
        # Every mask is affordable at the last two ceilings.
        end = sum(max(u[1][1], v[1][1]) for u, v in box) + 2
        actual = {tuple(outcomes(t, b) for b in range(end)) for t in worlds(box)}
        lists = {omit_duplicates(r) for r in actual}
        self.assertEqual(len(lists) == 1, not counts["conflicts"])
        possible = {m for items in lists for m in items}
        self.assertEqual(possible, {m for _, _, m in rows})
        for low, _, m in rows:
            self.assertEqual(outcomes(corner(box, m), low), m)
        for b, answers in enumerate(zip(*actual, strict=True)):
            values = set(answers)
            certain = next(iter(values)) if len(values) == 1 else UNDECIDED
            self.assertEqual(loaded.ask(b), certain)
            if len(lists) == 1:
                self.assertEqual(any(a <= b < z for a, z, _ in rows), len(values) > 1)
            for _, high, m in rows:
                adverse = outcomes(corner(box, m, adverse=True), b)
                self.assertEqual(high <= b and adverse == m, certain == m)

    def test_small(self):
        self.compare([])
        ranges = [(a, b) for a in range(3) for b in range(a, 3)]
        for p, q, r, s in product(ranges, repeat=4):
            self.compare([[(p, q), (r, s)]])
        unit = ((0, 0), (1, 1), (0, 1))
        count = 0
        for cells in product(unit, repeat=8):
            self.compare([[cells[i:i+2], cells[i+2:i+4]] for i in (0, 4)])
            count += 1
        self.assertEqual(count, 6561)
        rng = random.Random(2907)
        for _ in range(120):
            def cell():
                a = rng.randrange(4)
                return a, a + rng.randrange(2)
            self.compare([[(cell(), cell()), (cell(), cell())]
                          for _ in range(rng.randrange(2, 4))])

    def test_overlaps(self):
        # At ceiling 1 the low endpoint gives 2 and the high endpoint gives
        # infeasibility. Only the interior gives 0. Every list is [0,2].
        z = (0, 0)
        box = [[(z, (0, 2)), ((10, 10), (3, 3))],
               [((1, 1), z), (z, (1, 1))]]
        self.compare(box)
        self.assertEqual([outcomes(t, 1) for t in worlds(box)], [2, 0, None])
        self.assertEqual(certify(box)[0].spans, ((3, 0, 2),))

    def test_different_lists(self):
        # No cost has a nonzero band. First-price uncertainty can still matter.
        one, zero = (1, 1), (0, 0)
        tile = [(one, zero), ((0, 2), one)]
        self.compare([tile])
        idx, rows, stats = certify([tile]*8)
        self.assertEqual(len(rows), 256)
        self.assertTrue(stats["conflicts"])
        self.assertEqual(idx.spans, ((0, 1, 0),))
        self.assertIs(idx.ask(123), UNDECIDED)

    def test_prices_and_correlations(self):
        z = (0, 0)
        box = [[((0, 1), z), ((3, 3), z)]]
        self.compare(box)
        self.assertEqual({t[0][0][0] for t in worlds(box)}, {0, 1})
        self.assertEqual(certify(box)[0].ask(4), 0)
        # Correlated prices can exclude the favorable corner.
        paired = [[[(1, 0), (a, 0)], [(1, 0), (3-a, 0)]] for a in (0, 3)]
        self.assertEqual([outcomes(t, 0) for t in paired], [1, 2])
        choices = [[((1, 1), z), ((0, 3), z)]]*2
        self.assertEqual(outcomes(corner(choices, 0), 0), 0)
        self.compare(choices)

    def test_caps_and_damage(self):
        box = enclose([[((1, 3), (3, 1)), ((4, 0), (2, 0))]])
        self.compare(box)
        with self.assertRaises(Limit):
            certify(box, points=3)
        with self.assertRaises(Limit):
            certify(box, work=1)
        with self.assertRaises(ValueError):
            certify([[((1, 0), (0, 0))]*2])
        idx = certify(box)[0]
        with self.assertRaises(ValueError):
            idx.ask(-1)
        with self.assertRaises(ValueError):
            Index.unpack(idx.pack()[:-1])
        with self.assertRaises(ValueError):
            Index.unpack(Index(1, 1, ((2, 4, 0), (3, 0, 1))).pack())


if __name__ == "__main__":
    main()
