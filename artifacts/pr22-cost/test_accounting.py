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

    def test_storage_boundary(self):
        from tables import fixed_capacity
        n = fixed_capacity(4864,896)
        self.assertEqual(n,10530)
        self.assertTrue(10*n < 128*896 < 11*n)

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

    def test_float_errors(self):
        from analyze import float_errors
        # Two masks have price 1 at the unconstrained end. At zero
        # budget, only mask 0 fits. Mask 1 wins from budget 1 on.
        gold = dict(table=[[[2,0],[1,1]],[[0,0],[0,1]]],
                    curve=[[0,2,0],[1,1,1]])
        answers = [None,[1,None],[0,None],[3,None],[1,None]]
        stress = [None,[0,None],[1,None],[0,None],[1,None],[1,None]]
        entity = dict(method="float",uncertified=[answers,stress],
                      wrong=[0,1,2,3],stress_wrong=[])
        row = {"passes":[[entity]]}
        errors, = float_errors(row,gold,[0,0,1,2,1])
        self.assertEqual(errors,{("ordinary",k):1 for k in ("refused","over","dearer","tie")})
        entity["wrong"].pop()
        with self.assertRaises(AssertionError):
            float_errors(row,gold,[0,0,1,2,1])

    def test_recovered_layer(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from ledger import Ledger
        from replay import path
        import gzip
        import json
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            layer = path(root,"trial","qwen7",1,"refresh")
            layer.parent.mkdir()
            data = dict(started_unix_ns=10, elapsed_ns=100, peak_kib=23, resumed=17)
            layer.write_bytes(gzip.compress(json.dumps(data).encode()))
            n = layer.stat().st_size
            line = f"paired qwen7 refresh 1 100 23 10 {n} 150 17"
            job = dict(name="lsrh02",start_ns=8,end_ns=170,elapsed_ns=162,clocks=[line])
            ledger = Ledger.__new__(Ledger)
            ledger.rows = [dict(name="lsrh01",elapsed_ns=7),job]
            expected = {("qwen7","refresh","hold",1)}
            self.assertEqual(ledger.completions(root,expected)[("refresh","hold")],1)
            ledger.rows[0]["elapsed_ns"] = 12600*10**9-151
            self.assertFalse(ledger.completions(root,expected))
            for clocks in ([],[line,line],[line[:-2]+"18"],[line.replace("150","107")]):
                job["clocks"] = clocks
                with self.assertRaises(AssertionError):
                    ledger.completions(root,expected)

    def test_fresh_run_cannot_redate_the_archive_or_raise_its_caps(self):
        from datetime import datetime, timezone
        from ledger import DEADLINE, Ledger
        from pathlib import Path
        from tempfile import TemporaryDirectory
        import json

        second = 10**9
        stop = DEADLINE // second + 20000
        with self.assertRaises(ValueError):
            Ledger(fresh_stop_utc=stop)
        with TemporaryDirectory() as name:
            path = Path(name) / "worker.json"

            def save(start, duration):
                check = dict(utc=datetime.fromtimestamp(start, timezone.utc).isoformat(),
                             available_kib=20971520, gpu_pct=0, load1=1, full_avg10="0.00")
                check["pass"] = True
                row = dict(name="inputs01", start_ns=start*second, end_ns=(start+duration)*second,
                           elapsed_ns=duration*second, code=0, checks=[check])
                path.write_text(json.dumps([row]))

            save(DEADLINE // second - 2, 1)
            with self.assertRaises(ValueError):
                Ledger(path, fresh_stop_utc=stop)
            save(stop-2, 1)
            self.assertEqual(Ledger(path, fresh_stop_utc=stop).small, second)
            with self.assertRaises(AssertionError):
                Ledger(path)
            with self.assertRaises(AssertionError):
                Ledger(path, fresh_stop_utc=stop-1)
            save(stop-9000, 7201)
            with self.assertRaises(AssertionError):
                Ledger(path, fresh_stop_utc=stop)

    def test_splits(self):
        self.assertEqual(category("pinnedrefresh2b"),("qwen7","replication","",""))
        self.assertEqual(category("qspd01"),("qwen","trial","prior","dev"))
        self.assertEqual(category("lsrh02"),("qwen7","trial","refresh","hold"))
        self.assertEqual(category("fdevp01"),("pythia","paired","refresh","dev"))
        self.assertEqual(category("lfdev01"),("qwen7","paired","refresh","dev"))
        self.assertEqual(category("libraries01")[0],"common")
        self.assertEqual(category("lwcheck01"),("qwen7","width_check","",""))
        self.assertEqual(category("lwrun02"),("qwen7","width","refresh","hold"))
        with self.assertRaises(ValueError):
            category("lwrun")



if __name__=="__main__":
    unittest.main()
