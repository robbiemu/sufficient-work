"""Tiny serial controls and receipt checks. No full-curve reconstruction."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import run
from run import fr, fusion


def exact(points):
    # Direct budget minima, taking the least witness after both losses.
    points = list(points)
    return sorted({min((p for p in points if p[0] <= b), key=lambda p: (p[1], p[0], p[2]))
                   for b in {p[0] for p in points}})


def binary(trades):
    return [((gain, 0), (0, cost)) for cost, gain in trades]


class Controls(unittest.TestCase):
    def test_recorded_run(self):
        folder = run.HERE / "receipts"
        setup, *logs = map(json.loads, (run.HERE / "timing.jsonl").read_text().splitlines())
        self.assertEqual(setup["driver"], run.DRIVER)
        reports = {}
        for name, log in zip(run.CASES + ("penalty",), logs, strict=True):
            self.assertEqual((log["case"], log["status"]), (name, "complete"))
            raw = (folder / (name + ".json")).read_bytes()
            self.assertEqual(sha256(raw).hexdigest(), log["sha256"])
            reports[name] = run.read_receipt(folder, name)
        rows = [reports[f"row-{i}"] for i in run.ROWS]
        for key, total in dict(points=784791, hull_points=4645, pairs_with_tile=208710996,
                               tile_pairs=186, probes=42).items():
            self.assertEqual(sum(r[key] for r in rows), total)
        beyond = []
        for i, r in zip(run.ROWS, rows, strict=True):
            self.assertGreater(r["history"]["census"] + r["pairs_with_tile"] - r["tile_pairs"], run.WORK)
            cert = json.loads(run.checked(f"midpoints/midpoint-{i}.json"))
            m, unit = r["midpoint"], F(r["unit"])
            rounded = round(F(m["budget"]) * unit, 6) / unit
            self.assertTrue(m["second"] <= rounded < m["before"])
            self.assertLess(cert["check"]["before_tick"], m["before"])
            if rounded >= cert["check"]["before_tick"]:
                beyond.append(i)
        self.assertEqual(beyond, [158, 165])
        p = reports["penalty"]
        self.assertEqual(p["cells"], 52565)
        self.assertEqual(p["minimum"], p["tail"])
        self.assertGreater(F(p["minimum"]["delta"]), F("20.964459"))
        self.assertLess(F(p["maximum"]["delta"]), F("178.826084"))
        self.assertEqual(F(p["midpoint"]["delta"]), F(5288067579325553863235897, 151115727451828646838272))

    def test_rows(self):
        rng = Random(15)
        cases = [binary([(4, 1), (3, 2), (1, 4)]), [((1, 1), (1, 1))]]
        for _ in range(32):
            cases.append([((rng.randrange(6), rng.randrange(6)), (rng.randrange(6), rng.randrange(6)))
                          for _ in range(6)])
        for rows in cases:
            base, switches = fr.reduce_choices(rows)
            points, _ = run.row_curve(base, switches)
            self.assertEqual(points, exact(fr.evaluate(rows, m) for m in range(1 << len(rows))))
            self.assertEqual(fr.hull(points), fr.expected(base, switches))
            run.replay_masks(rows, points)
        # All three sums tie. The slot cap refuses the third original switch.
        with self.assertRaises(fr.ResourceLimit) as cm:
            run.row_curve(*fr.reduce_choices(cases[0]), slots=8)
        self.assertEqual(cm.exception.args[0]["row"], 2)

    def test_order_can_cost_more(self):
        for k in (2, 3, 17):
            rows = binary([(3*k, 2*k+1), (2*k, 2*k), (k, 2*k)])
            args = fr.reduce_choices(rows)
            by_sum, charge = run.row_curve(*args)
            by_rate, old = fr.deterministic(*args, work=12)
            self.assertEqual(by_rate, by_sum)
            self.assertEqual((old["expanded"], charge["pairs_with_tile"]), (12, 14))
            with self.assertRaises(fr.ResourceLimit):
                run.row_curve(*args, work=12)
        args = fr.reduce_choices(binary([(2**j, 2**j) for j in range(8)]))
        self.assertEqual(len(run.row_curve(*args, slots=384)[0]), 256)
        with self.assertRaises(fr.ResourceLimit):
            run.row_curve(*args, slots=383)
        # Even a two-bank product can cost more with the larger menu first.
        banks = [dict(curves={"fused": [(i, n-1-i, []) for i in range(n)]}) for n in (4, 2)]
        parts = fusion.structure(banks, "fused")
        large, charge, _ = run.banks_curve(parts, False)
        small, heap, _ = run.banks_curve(parts, True)
        self.assertEqual(large, small)
        self.assertEqual((charge["pairs"], heap["pairs"]), (12, 10))

    def test_banks(self):
        rng = Random(17)
        for _ in range(24):
            banks = []
            for n in [1, 2, 3, rng.randint(1, 4)]:
                y, x = rng.randint(1, 3), rng.randint(1, 3)
                banks.append(dict(curves={"fused": [(j*y, (n-1-j)*x, []) for j in range(n)]}))
            parts = fusion.structure(banks, "fused")
            want = exact(fusion.readback(parts, sum(j << part[2] for j, part in zip(js, parts)))[0]
                         for js in product(*(range(len(p[1])) for p in parts)))
            for heap in (False, True):
                points, stats, stages = run.banks_curve(parts, heap)
                self.assertEqual(points, want)
                self.assertEqual(stats["pairs"], sum(n*m for _, n, m, _ in stages))
                self.assertLessEqual(stats["live_peak"], stats["materialized_reserve"])
                cap = stats["live_peak" if heap else "materialized_reserve"]
                self.assertEqual(run.banks_curve(parts, heap, slots=cap)[0], want)
                with self.assertRaises(fr.ResourceLimit):
                    run.banks_curve(parts, heap, slots=cap-1)
                with self.assertRaises(fr.ResourceLimit):
                    run.banks_curve(parts, heap, work=stats["pairs"]-1)

    def test_penalty(self):
        separate = [(1, 12, 0), (4, 8, 1), (6, 3, 2)]
        fused = [(2, 15, 0), (4, 13, 1), (5, 9, 2), (8, 4, 3)]
        got = run.penalty(separate, fused, F(11, 2), F(1, 2))
        self.assertEqual(got["cells"], 5)
        self.assertEqual(got["minimum"], dict(left="5/2", before="3", delta="1/2"))
        self.assertEqual(got["maximum"], dict(left="3", before="4", delta="3"))
        self.assertEqual(got["midpoint"], got["minimum"])
        self.assertEqual(got["tail"], dict(left="4", before=None, delta="1/2"))

    def test_receipt_and_query(self):
        rows = binary([(6, 5), (4, 4), (2, 4)])
        points, _ = run.row_curve(*fr.reduce_choices(rows))
        result = dict(midpoint=dict(budget="6"), unit="1/2", curve_sha256=fr.curve_digest(points))
        name = "row-123"
        with TemporaryDirectory(dir=run.HERE) as d, patch.object(run, "build", return_value=(result, points, rows)):
            folder = Path(d)
            dest = folder / (name + ".json")
            run.publish(dest, run.receipt(name, result))
            with self.assertRaises(FileExistsError):
                run.publish(dest, b"unrelated")
            self.assertEqual(run.query(name, "-1/2", folder)["status"], "infeasible")
            middle = run.query(name, "middle", folder)
            self.assertEqual((middle["mask_hex"], middle["first"], middle["before"]), ("6", "5/2", "4"))
            self.assertIsNone(run.query(name, "6", folder)["before"])
            dest.write_bytes(dest.read_bytes().replace(b"1/2", b"1/3"))
            with self.assertRaises(AssertionError):
                run.read_receipt(folder, name)


if __name__ == "__main__":
    unittest.main()
