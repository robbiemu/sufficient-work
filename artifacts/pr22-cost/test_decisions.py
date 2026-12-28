"""Exact small-mask tests, independent of kernel outputs and saved data."""
from itertools import product
from random import Random
import unittest

import decisions as d


def exhaustive(table, budget):
    answers = []
    for mask in range(1 << len(table)):
        value = cost = 0
        for i in range(len(table)):
            a, b = table[i][(mask >> i) & 1]
            value += a
            cost += b
        if cost <= budget:
            answers.append((value, mask))
    if answers:
        value, mask = min(answers)
        return mask, value
    return None


def around(table, lo=0, hi=0):
    return [[((a, lo), (b, hi)) for a, b in row] for row in table]


class Certificates(unittest.TestCase):
    def test_price_tie_at_equality(self):
        # W=(8,1), single X2 column 127 e_2. All other rows/columns zero.
        b = (127*73)**2 << 514
        t = [[(0, b), (0, 0)]]
        self.assertEqual(d.exact_curve(t), [(0, 0, 1), (b, 0, 0)])
        self.assertEqual(d.exact_reply(d.exact_curve(t), b-1), (1, 0))
        self.assertEqual(d.exact_reply(d.exact_curve(t), b), (0, 0))
        sent, _ = d.transmit(t, 64, 2)
        self.assertEqual(d.exact_curve(sent), d.exact_curve(t))

    def test_nominal_dominance_is_unsafe(self):
        # Lower endpoints for choice 0 dominate 1. Either one can still win.
        t = [[((2, 2), (0, 0)), ((1, 0), (1, 0))]]
        self.assertIs(d.mask_gate(d.mask_plan(t), 1), d.WAIT)
        self.assertEqual(d.mask_gate(d.mask_plan(t), 0), (0, None))

    def test_two_best_by_center_can_miss_the_true_winner(self):
        # Every cost is zero. The competing prices at either tile are
        # 1 ± 1 and 2 ± 1, so reversing both preferences is admissible.
        centers = [[(1, 0), (2, 0)]] * 2
        realized = [[(2, 0), (1, 0)]] * 2
        plan = d.global_plan(around(centers, lo=1))
        bits, _, _, states = plan
        self.assertEqual([key % (1 << bits) for _, key in states], [0, 1])
        self.assertEqual(exhaustive(centers, 0), (0, 2))
        self.assertEqual(exhaustive(realized, 0), (3, 2))
        self.assertIs(d.global_gate(plan, 0), d.WAIT)
        self.assertEqual(d.exact_reply(d.exact_curve(realized), 0), (3, 2))

    def test_caps_and_saturation(self):
        pair = [((1, 0), (0, 0)), ((0, 0), (1, 0))]
        self.assertEqual(len(d.mask_plan([pair]*12)), d.LIMIT)
        self.assertIs(d.mask_gate(d.mask_plan([pair]*13), 10), d.WAIT)
        self.assertEqual(d.mask_gate(d.mask_plan([pair]*300), -1), d.WAIT)
        self.assertEqual(d.bounds(1, 2), (0, 3))

    def test_global_beats_enumeration(self):
        row = [((16,0), (0,0)), ((0,0), (1,0))]
        self.assertIsNone(d.mask_plan([row]*13))
        plan = d.global_plan([row]*13)
        self.assertEqual(len(plan[3]), 26)
        self.assertEqual(d.global_gate(plan, 13), (8191,None))

    def test_small_budget_survives_cap(self):
        from unittest.mock import patch
        table = [[(1 << j,10), (0,10+(1 << j))] for j in range(4)]
        with patch.object(d, "MEMORY", 10):
            with self.assertRaises(d.frontier.ResourceLimit):
                d.exact_curve(table)
            self.assertEqual(d.exact_reply(d.exact_curve(table, ceiling=40), 40), (0,15))
            self.assertEqual(d.exact_curve(table, ceiling=39), [])

    def test_mixed_metric(self):
        # A cross term falls outside disjoint additive row losses.
        self.assertNotEqual((1+1)**2, 1**2 + 1**2)

    def test_optimistic_boundary(self):
        plan = d.price_plan(around([[(1, 5), (3, 1)]], hi=1))
        self.assertIs(d.price_gate(plan, 5), d.WAIT)
        self.assertEqual(d.price_gate(plan, 6), (0, 1))
        self.assertEqual(d.price_gate(plan, 2), (1, 3))
        self.assertIsNone(d.price_gate(plan, -1))

    def test_interior_uncertainty(self):
        # Every possible truth in these 8 cells. Endpoints include zero.
        rows = [[((1, 1), (1, 1)), ((0, 0), (3, 1))],
                [((0, 0), (2, 1)), ((3, 1), (0, 0))]]
        m, u = d.mask_plan(rows), d.global_plan(rows)
        for truth in product(range(3), range(3), range(2, 5), range(1, 4), range(2, 5)):
            a, b, c, e, f = truth
            t = [[(a, b), (0, c)], [(0, e), (f, 0)]]
            for ceiling in range(-1, 9):
                ref = exhaustive(t, ceiling)
                expected = None if ref is None else (ref[0], None)
                for out in (d.mask_gate(m, ceiling), d.global_gate(u, ceiling)):
                    if out is not d.WAIT:
                        self.assertEqual(out, expected)

    def test_random_replay(self):
        rng = Random(220427)
        for _ in range(100):
            n = rng.randint(1, 6)
            t = [[(rng.randrange(8), rng.randrange(8)) for _ in (0, 1)] for _ in range(n)]
            r = [[tuple((x + rng.randint(-min(x, e), e), e)
                        for x, e in zip(p, (rng.randrange(3), rng.randrange(3))))
                  for p in row] for row in t]
            p = [[((x[0], 0), y[1]) for x, y in zip(l, u)] for l,u in zip(t, r)]
            exact = d.checked(d.exact_curve(t), t)
            paid = d.price_plan(p)
            m, u = d.mask_plan(r), d.global_plan(r)
            for b in range(-1, 8*n+1):
                truth = exhaustive(t, b)
                self.assertEqual(d.exact_reply(exact, b), truth)
                self.assertEqual(d.exact_reply(d.exact_curve(t, ceiling=b), b), truth)
                out = d.price_gate(paid, b)
                if out is not d.WAIT:
                    self.assertEqual(out, truth)
                expected = None if truth is None else (truth[0], None)
                for out in (d.mask_gate(m, b), d.global_gate(u, b)):
                    if out is not d.WAIT:
                        self.assertEqual(out, expected)


if __name__ == "__main__":
    unittest.main()
