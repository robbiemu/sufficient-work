"""Regression for a live lower frontier and a second solve sharing the cap."""
from types import SimpleNamespace
from unittest import TestCase, main
from unittest.mock import patch

import decisions as d
from service import Service


class Stub:
    @staticmethod
    def weights(raw):
        return SimpleNamespace(raw=raw, nbytes=0)

    @staticmethod
    def inputs(raw):
        return raw

    @staticmethod
    def run(chunk, x, mode, side, mask):
        if side == "first":
            return [[[(1 << i, 0)], [(0, 0)]] for i in range(3)], {}
        r = int(mode != "exact")
        return [[[(1, r)], [(1+(1 << i), r)]] for i in range(3)], {}


class Weight:
    shape = (192, 16)

    def __getitem__(self, s):
        return range(*s.indices(192))


class Caps(TestCase):
    def test_fallback_discards_old_frontier_and_charges_both_searches(self):
        transition = d.frontier.transition
        steps = []
        svc = None

        def watch(points, *args, **kwargs):
            new = transition(points, *args, **kwargs)
            steps.append((len(points), len(new), len(svc.plan or []) if svc else 0))
            return new

        for work, stops in [(24, True), (28, False)]:
            with self.subTest(work=work), patch.object(d, "MEMORY", 12), \
                    patch.object(d, "WORK", work), patch.object(d.frontier, "transition", watch):
                steps.clear()
                svc = None
                svc = Service("bounded_cost", Stub(), Weight(), None, {}, 0, lambda: None)
                self.assertEqual(len(svc.plan), 8)
                if stops:
                    with self.assertRaises(d.frontier.ResourceLimit):
                        svc.ask(0)
                    self.assertEqual(svc.memo, {})
                else:
                    self.assertEqual(svc.ask(0), bytes(1))
                self.assertEqual(max(map(sum, steps)), 12)
                self.assertEqual(sum(2*p[0] for p in steps), 20 if stops else 28)
                self.assertTrue(all(p[2] == 0 for p in steps))


if __name__ == "__main__":
    main()
