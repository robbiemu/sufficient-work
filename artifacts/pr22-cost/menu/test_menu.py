"""Synthetic menus including ties, correlated switching costs and fallback."""
from collections import Counter
from itertools import product
from random import Random
import unittest

from menu_rules import DEN, OPTIONS, Menu, box, d, switches
from service import undo
from transcript import Dimensions
from types import SimpleNamespace


def brute(table):
    # Enumerate all choices and use direct rational comparisons. No endpoints,
    # grid ceilings, dominance, interval bounds or binary searches from the method.
    pts = []
    for m in range(1 << len(table)):
        a, c = map(sum, zip(*(p[(m >> i) & 1] for i, p in enumerate(table)), strict=True))
        pts.append((a, m, c))
    low = min(c for a, m, c in pts)
    high = min(pts)[2]
    return [min((a, m) for a, m, c in pts
                if DEN*c <= (DEN-j)*low+j*high)[1] for j in range(DEN+1)]


def draw(cells, rng):
    return [[tuple(rng.randint(max(0, t-r), t+r) for t, r in pair) for pair in tile]
            for tile in cells]


def nominal(table):
    return [[[(v, 0) for v in pair] for pair in tile] for tile in table]


class Frozen(Menu):
    def __init__(self, method, table, data, k=16):
        self.table, self.data = table, data
        self.touched = []
        engine = SimpleNamespace(weights=lambda a: a, inputs=lambda a: a)
        super().__init__(method, engine, Dimensions(64*len(table), k),
                         Dimensions(64, k), {}, "x", lambda: None, False)

    def products(self, mode="exact", side="both", mask=None):
        assert mask is None
        self.touched.append((mode, side))
        if mode == "exact":
            rows = nominal(self.table)
        elif mode == "bounds":
            rows = self.data
        else:
            rows = nominal(d.centers(self.data))
        axes = {"first": (0,), "second": (1,), "both": (0, 1)}[side]
        return [[[option[t] for t in axes] for option in tile] for tile in rows]


def delivered(service):
    raw = service.deliver()
    size = 1 + (service.g+7)//8
    assert len(raw) == size*(DEN+1)
    replies = [undo(raw[j:j+size], service.g) for j in range(0, len(raw), size)]
    assert all(price is None for _, price in replies)
    return [m for m, _ in replies]


class Tests(unittest.TestCase):
    def check(self, rows, table):
        target = brute(table)
        # Put the signed control on its actual change lattice. Scaling both
        # tasks by a common positive integer preserves the rational test.
        aligned = [[tuple(v*d.loss_sketch.STEP for v in pair) for pair in tile]
                   for tile in table]
        for method in OPTIONS:
            service = Frozen(method, aligned if method == "signed" else table, rows)
            actual = delivered(service)
            self.assertEqual(actual, brute(d.centers(rows)) if method == "float" else target)
        self.assertEqual(delivered(Frozen("dispatch", table, rows, 18944)), target)

    def test_ties_and_thresholds(self):
        cases = [
            [[(0, 0), (0, 0)]],
            [[(5, 4), (5, 1)]],
            [[(3, 1), (0, 2)], [(1, 0), (0, 1)]],
            [[(9, 5), (5, 6)], [(10, 3), (0, 64)]],
            [[(8, 0), (0, 1)]] * 4,
            [[(1, 0), (0, 1 << i)] for i in range(8)],
        ]
        for table in cases:
            self.check(nominal(table), table)

    def test_boxes(self):
        rng = Random(2912)
        for _ in range(96):
            rows = [[[(rng.randrange(50), rng.randrange(5)) for _ in range(2)]
                     for _ in range(2)] for _ in range(rng.randrange(1, 7))]
            self.check(rows, draw(rows, rng))

    def test_corner_exactness(self):
        # Both endpoints and the optimal labels are allowed to be different
        # across inputs unless the algorithm proves a common ordered list.
        for aa, ab, ba, bb in product(((0, 0), (0, 1), (1, 1)), repeat=4):
            data = [[((3, 3), aa), ((1, 1), ab)], [((4, 4), ba), ((0, 0), bb)]]
            _, rows, stats = box.certify(data)
            if stats["conflicts"]:
                continue
            answer = switches(data, [m for _, _, m in rows], stats, lambda: None)
            outputs = set()
            for a, b, c, h in product(*(range(l, z+1) for l, z in (aa, ab, ba, bb))):
                outputs.add(tuple(brute([[(3, a), (1, b)], [(4, c), (0, h)]])))
            self.assertEqual(answer is None, len(outputs) != 1)
            if answer is not None:
                self.assertEqual({tuple(answer)}, outputs)

    def test_exact_second_only(self):
        # The only labels are 0, 1 and 3. The first trade costs 3 to 5.
        # The second costs 8, so position 20 can take either of two labels.
        for c in (3, 5):
            table = [[(3, 0), (0, c)], [(1, 0), (0, 8)]]
            rows = nominal(table)
            rows[0][1][1] = (4, 1)
            service = Frozen("intervals", table, rows)
            self.assertEqual(delivered(service), brute(table))
            self.assertEqual(service.route, "second_only")
            self.assertEqual(service.touched, [("bounds", "both"), ("exact", "second")])

    def test_variable_order_fixed_grid(self):
        # One additional label can occur only at cost 999, between the last
        # two grid points. The full order changes. The 65 replies do not.
        rows = [[((2, 0), (0, 0)), ((0, 0), (1, 0))],
                [((3, 0), (0, 0)), ((1, 1), (999, 0))]]
        for p in (0, 1, 2):
            table = [[(2, 0), (0, 1)], [(3, 0), (p, 999)]]
            service = Frozen("intervals", table, rows)
            self.assertEqual(delivered(service), [0] + [1]*63 + [3])
            self.assertEqual(service.route, "order")
            self.assertEqual(len(d.exact_curve(table)), 4 if p == 0 else 3)

    def test_all_or_nothing(self):
        exact = [[(1, 0), (0, 1)]]
        service = Frozen("intervals", exact, nominal(exact))
        service.meter = Counter()
        old = d.WORK
        try:
            # Two adjacent-order terms and two more relative comparisons.
            d.WORK = 3
            with self.assertRaisesRegex(box.Limit, "relative difference terms"):
                Frozen("intervals", exact, nominal(exact)).deliver()
            d.WORK = 4
            at_cap = Frozen("intervals", exact, nominal(exact))
            self.assertEqual(delivered(at_cap), brute(exact))
            self.assertEqual((at_cap.stats["terms"], at_cap.stats["relative_terms"]), (4, 2))
            self.assertEqual(at_cap.stats["pairs"], 4)
            stats = Counter(pairs=3)
            with self.assertRaisesRegex(box.Limit, "relative pair visits"):
                switches(box.enclose(nominal(exact)), [0, 1], stats, lambda: None)
            two = [[(1, 0), (0, 1)], [(2, 0), (0, 3)]]
            halted = Frozen("intervals", two, nominal(two))
            with self.assertRaisesRegex(box.Limit, "prefix expansion"):
                halted.deliver()
            self.assertEqual(halted.meter["expanded"], 2)
            self.assertEqual(halted.stats["blocked_batch"], 4)
            # No absolute-region scan on a variable list. Allow exact fallback.
            varying = box.enclose([[((1, 1), (1, 1))]*2])
            _, rows, stats = box.certify(varying, order_only=True, work=2)
            self.assertEqual((len(rows), stats["conflicts"]), (2, 1))
            d.WORK = 1
            with self.assertRaises(box.Limit):
                service.deliver()
            with self.assertRaises(d.frontier.ResourceLimit):
                Frozen("direct", exact, nominal(exact)).deliver()
        finally:
            d.WORK = old


if __name__ == "__main__":
    unittest.main()
