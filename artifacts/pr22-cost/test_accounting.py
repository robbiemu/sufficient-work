"""Check the output contracts, paired clocks, prefixes, and wrapper allocation."""
import unittest

from analyze import DIRECT, PRICED, MASK, Group, condition, runs
from tables import winners
from ledger import category


class Accounting(unittest.TestCase):
    def test_contract(self):
        g = Group()
        for method, rows in g.arms.items():
            for i, a in enumerate(rows):
                t = {"direct":10,"decision":5,"float":2}.get(method,20) + i
                a.raw = [t]*64
                a.free = [t-1]*64
        self.assertEqual(winners(g,PRICED),"`direct` 1-64")
        self.assertEqual(winners(g,MASK),"`decision` 1-64")
        g.arms["decision"][0].raw = [50]*64
        self.assertEqual(winners(g,MASK),"none")
        self.assertEqual(winners(g,PRICED),"`direct` 1-64")
        self.assertEqual(min(g.gaps("decision",2,"free",DIRECT)), -41)

    def test_reversals(self):
        g = Group()
        for m in DIRECT:
            for a in g.arms[m]:
                a.free = list(range(100,164))
        for a in g.arms["decision"]:
            a.raw = [99,99,102,102]+[150]*60
        self.assertEqual(runs(g.wins("decision","free",DIRECT)),"1-2,4,52-64")

    def test_ceiling_classes(self):
        curve = [[2,3,1],[4,3,0]]
        self.assertEqual(condition(curve,1),"infeasible")
        self.assertEqual(condition(curve,2),"interior")
        self.assertEqual(condition(curve,4),"unconstrained")

    def test_same_orders_at_both_prefixes(self):
        from replay_paired import OPTIONS, passes, wins
        from analyze import Rotation
        v = {k:[Rotation() for _ in range(4)] for k in OPTIONS}
        for a in v["fused"]:
            a.raw = [9]*64
        for k in OPTIONS:
            for a in v[k]:
                a.free = [10]*64
        v["fused"][0].raw[0] = 12
        v["fused"][1].raw[-1] = 12
        self.assertEqual([wins(v,n) for n in (1,64)],[3,3])
        self.assertFalse(passes(v))
        v["fused"][1].raw[-1] = 9
        self.assertTrue(passes(v))

    def test_splits(self):
        self.assertEqual(category("pinnedrefresh2b"),("qwen7","replication","",""))
        self.assertEqual(category("qspd01"),("qwen","trial","prior","dev"))
        self.assertEqual(category("lsrh02"),("qwen7","trial","refresh","hold"))
        self.assertEqual(category("fdevp01"),("pythia","paired","refresh","dev"))
        self.assertEqual(category("lfdev01"),("qwen7","paired","refresh","dev"))
        self.assertEqual(category("libraries01")[0],"common")


if __name__=="__main__":
    unittest.main()
