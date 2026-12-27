"""Analytic checks for the independent, untimed loss audit."""
import unittest

import numpy as np

from reference import evaluate


class ReferenceTest(unittest.TestCase):
    def test_equal_price_switch(self):
        w = np.zeros((64, 2), np.float32)
        x = np.zeros((64, 2), np.float32)
        w[0] = 8, 1
        x[32, 1] = 127
        # Half rounding gives 585/512 for 8/7. The second weight then
        # misses by 73/512. The /8 recipe gets this coordinate exactly.
        knot = (127*73)**2 << 514
        table = evaluate(w, x)
        self.assertEqual(table, [[(0, knot), (0, 0)]])
        for budget, expected in [(0, 1), (knot-1, 1), (knot, 0)]:
            answer = min((a, mask) for mask, (a, b) in enumerate(table[0]) if b <= budget)
            self.assertEqual(answer, (0, expected))

    def test_even_codes_and_tiles(self):
        w = np.zeros((257, 4), np.float32)
        x = np.zeros((64, 4), np.float32)
        w[[0, 63, 256]] = 7, 0.5, 1.5, -2.5
        x[[31, 32, 63]] = 127, 2.5, 0.5, 1.5
        # A8 codes (127,2,0,2). W4 codes (7,0,2,-2) and (7,1,2,-3).
        # The true dot is 3549/4. Decoded dots are 885 and 885*7/8.
        a, b = 9**2 << 528, 903**2 << 526
        self.assertEqual(evaluate(w, x), [
            [(2*a, 4*a), (2*b, 4*b)],
            *[[(0, 0), (0, 0)]]*3,
            [(a, 2*a), (b, 2*b)],
        ])

    def test_one_tick_and_saturated_scale(self):
        tiny, huge = 2.0**-133, 255 << 120
        w = np.array([[tiny, huge]], np.float32)
        x = np.zeros((64, 2), np.float32)
        x[0], x[63] = (tiny, 0), (tiny, 127)
        # The tiny product survives even in a dot with a maximal BF16 term.
        residual = 1 + ((127*(huge - 7*65504)) << 266)
        pair = (1, residual**2)
        self.assertEqual(evaluate(w, x), [[pair, pair]])


if __name__ == "__main__":
    unittest.main()
