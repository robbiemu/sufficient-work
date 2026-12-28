"""A controller can lose its advantage at teardown or at the next prefix."""
from collections import Counter
from unittest import TestCase,main

from replay_width import ALL_PRICED,ALL_MASK,OPTIONS,ORDERS,scan,rotations
from report_width import margins,strict
from wide_rules import schedule,rule


class Width(TestCase):
    def test_rotations(self):
        for r in ORDERS:
            for family in range(7):
                positions = [14+7*i+family for i in range(26)]
                for v in OPTIONS:
                    self.assertEqual(Counter(schedule(i,r).index(v) for i in positions),
                                     {k:2 for k in range(13)})
        self.assertEqual({rule("bank_price",k) for k in (8192,8208)},{"direct","bounded_price"})
        self.assertEqual({rule("bank_mask",k) for k in (8192,8208)},{"global","decision"})

    def test_only_eligible_rivals(self):
        arms = rotations()
        for v in OPTIONS:
            t = {"float":1,"bank_mask":3,"decision":6,"direct":11,"bank_price":10}.get(v,20)
            for a in arms[v]:
                a.raw = [t]*64
                a.free = [t-1]*64
        self.assertEqual(strict(arms,"bank_price",ALL_PRICED,"raw"),"1-64")
        self.assertEqual(strict(arms,"bank_price",ALL_PRICED,"free"),"none")
        self.assertEqual(strict(arms,"bank_price",ALL_MASK,"raw"),"none")
        self.assertEqual(strict(arms,"bank_mask",ALL_MASK,"free"),"1-64")
        z = arms["bank_mask"][2]
        z.carry[:2] = [2,3]
        self.assertEqual(strict(arms,"bank_mask",ALL_MASK,"free"),"3-64")
        z.accounted.update(release=2,x_release=1)
        self.assertEqual(margins(arms,"bank_mask",ALL_MASK),[2,2,-1,2])
        with self.assertRaises(AssertionError):
            margins(arms,"bank_mask",ALL_MASK,63)
        with self.assertRaises(AssertionError):
            margins(arms,"bank_price",("direct","global"))

    def test_digit_receipt(self):
        cut = [0,26,26,17179901952,128]
        p = dict(n=32,mode="exact",recuts=[dict(success=True,cuts=[cut])])
        stats = Counter()
        scan(p,18944,True,stats)
        self.assertEqual(stats,dict(attempted=1,passed=1,rows=1,later=0,shift_26=1))
        for k,first in ((3584,True),(18944,False)):
            with self.assertRaises(AssertionError):
                scan(p,k,first,Counter())
        cut[3] += 1
        with self.assertRaises(AssertionError):
            scan(p,18944,True,Counter())


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
