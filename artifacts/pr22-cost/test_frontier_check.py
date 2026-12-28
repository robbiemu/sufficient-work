import random
import unittest

from check_frontier import check


class FrontierCheckTests(unittest.TestCase):
    def test_missing_interior_knot(self):
        table = [[[5, 0], [0, 3]], [[4, 0], [0, 2]]]
        curve = [[0, 9, 0], [2, 5, 2], [3, 4, 1], [5, 0, 3]]
        incomplete = curve[:2] + curve[3:]
        for limit in (0, 12):
            with self.subTest(enumeration_limit=limit):
                self.assertTrue(check(table, curve, enumeration_limit=limit)["ok"])
                result = check(table, incomplete, enumeration_limit=limit)
                self.assertFalse(result["ok"])
                self.assertEqual(result["status"], "mismatch")
                self.assertEqual(result["index"], 2)
                self.assertEqual(result["expected"], (3, 4, 1))

    def test_unsigned_mask_improves_at_equal_first_loss(self):
        table = [[[0, 3], [0, 0]], [[5, 7], [0, 2]]]
        curve = [[2, 0, 3], [5, 0, 2]]
        self.assertTrue(check(table, curve)["ok"])
        self.assertFalse(check(table, [[2, 0, 3], [5, 0, 3]])["ok"])

    def test_large_dynamic_frontier(self):
        # Identical tradeoffs need the smallest k-bit mask for each budget k.
        tiles, unit = 296, 1 << 532
        table = [[[unit, 0], [0, unit]] for _ in range(tiles)]
        curve = [[unit * k, unit * (tiles - k), (1 << k) - 1] for k in range(tiles + 1)]
        result = check(table, curve)
        self.assertTrue(result["ok"], result)
        self.assertEqual(result["method"], "dynamic")
        self.assertEqual(result["expected_knots"], tiles + 1)

    def test_caps_and_invalid_claim(self):
        table = [[[1, 0], [0, 1]]] * 2
        curve = [[0, 2, 0], [1, 1, 1], [2, 0, 3]]
        for limits in (dict(point_limit=3), dict(expansion_limit=2)):
            with self.subTest(**limits):
                result = check(table, curve, **limits)
                self.assertFalse(result["ok"])
                self.assertEqual(result["status"], "unknown")
                self.assertIn(result["reason"], limits)
        self.assertEqual(check(table, None)["status"], "unknown")
        self.assertEqual(check(table, [[0, 2, 4]])["status"], "invalid")
        self.assertEqual(check([[[False, 0], [0, 0]]], curve)["status"], "invalid")
        self.assertTrue(check([], [[0, 0, 0]])["ok"])

    def test_against_direct_budget_search(self):
        rng = random.Random(649)
        for tiles in range(8):
            for sample in range(10):
                table = [[[rng.randrange(6) for _ in range(2)] for _ in range(2)]
                         for _ in range(tiles)]
                losses = []
                for mask in range(1 << tiles):
                    first = sum(options[mask >> i & 1][0] for i, options in enumerate(table))
                    second = sum(options[mask >> i & 1][1] for i, options in enumerate(table))
                    losses.append((second, first, mask))
                curve, previous = [], None
                for budget in range(5 * tiles + 1):
                    best = min(((a, m) for b, a, m in losses if b <= budget), default=None)
                    if best != previous:
                        curve.append([budget, *best])
                        previous = best
                with self.subTest(tiles=tiles, sample=sample):
                    self.assertTrue(check(table, curve)["ok"])
                    self.assertTrue(check(table, curve, enumeration_limit=0)["ok"])


if __name__ == "__main__":
    unittest.main()
