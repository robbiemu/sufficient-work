"""Run with python3 -B scripts/test_research_coverings.py."""

import hashlib
import json
import math
import unittest
from pathlib import Path
from xml.etree import ElementTree as ET

import render_research_coverings as chart


def points(path):
    return [tuple(map(float, p.split(","))) for p in path[1:-2].split(" L")]


class CoveringTests(unittest.TestCase):
    def setUp(self):
        self.panels = json.loads(chart.DATA.read_text(encoding="utf-8"))["coverings"]

    def test_resolved_question_and_independent_reaches(self):
        chart.check_resolutions(self.panels)
        svg = ET.fromstring(chart.render(self.panels))
        self.assertEqual(len(svg.findall(f".//{{*}}path[@fill='{chart.GOLD}']")), 1)
        self.assertEqual(svg.find(".//*[@id='resolution-k']/{*}text").text, "K accepted")
        gold = svg.findall(f".//{{*}}path[@stroke='{chart.GOLD}']")
        self.assertEqual(len(gold), 1)
        k = self.panels[0]
        self.assertEqual([p["label"] for p in chart.contributors(k)], ["FP32 from halfspaces"])
        paths = svg.find(".//*[@id='covering-k']").findall("{*}path")
        shapes = dict(zip((p["label"] for p in k["partials"]), (p.get("d") for p in paths)))
        self.assertEqual(gold[0].get("d"), shapes["FP32 from halfspaces"])
        for label, expected in [("FP32 from halfspaces", 98), ("Rolling value refinement", 99)]:
            # The first vertex lies on the output ray, whose endpoint is on the top side.
            _, y = points(shapes[label])[0]
            self.assertAlmostEqual(100 * (chart.PANEL_TOP + 174 - y) / chart.HALF_SIDE, expected)

    def test_wrong_decision_or_missing_result_fails(self):
        k = self.panels[0]
        with self.assertRaises(ValueError):
            chart.check_resolutions([{**self.panels[1], "resolution": k["resolution"]}])
        with self.assertRaises(ValueError):
            chart.check_resolutions([{**k, "resolution": {**k["resolution"], "results": [
                "70de6069-78be-4940-b330-5423a47c2ecb"
            ]}}])
        k["resolution"]["decision"] = "c9d1f63d-bf11-484f-8c61-2b18aa0b6910"  # Li
        with self.assertRaises(ValueError):
            chart.check_resolutions(self.panels)
        k["resolution"]["results"] = ["unknown"]
        with self.assertRaises(ValueError):
            chart.contributors(k)

    def test_h1_milestone_outlines_only_the_full_scan(self):
        h = next(c for c in self.panels if c["key"] == "H")
        self.assertEqual(chart.contributors(h), [])
        scan, = chart.contributors(h, "milestone")
        self.assertEqual(scan["label"], "Full-table scan")
        svg = ET.fromstring(chart.render(self.panels))
        panel = svg.find(".//*[@id='covering-h']")
        self.assertIsNone(panel.find(".//*[@id='resolution-h']"))
        mark = panel.find(".//*[@id='milestone-h']")
        self.assertEqual(mark.find("{*}text").text, "H1 · m ≥ d")
        self.assertIn(h["milestone"]["scope"], svg.find("{*}desc").text)
        shape = panel.findall("{*}path")[h["partials"].index(scan)]
        paths = mark.findall("{*}path")
        self.assertEqual([p.get("stroke") for p in paths], [chart.GOLD_INK, chart.YELLOW])
        for path in paths:
            self.assertEqual(path.get("d"), shape.get("d"))
            self.assertEqual(path.get("stroke-dasharray"), chart.DASHES)
        legend, = panel.findall(".//{*}rect[@stroke-dasharray]/..")
        self.assertEqual(legend.find("{*}text").text, scan["label"])

    def test_milestone_needs_its_own_scope_and_evidence(self):
        k, _, h, _ = self.panels
        with self.assertRaises(ValueError):
            chart.check_resolutions([{**k, "milestone": h["milestone"]}])
        for patch in [{"scope": ""}, {"results": []}, {"results": k["resolution"]["results"]}]:
            with self.subTest(patch=patch), self.assertRaises(ValueError):
                chart.check_resolutions([{**h, "milestone": {**h["milestone"], **patch}}])

    def test_milestone_rejects_a_review_from_the_same_region(self):
        h = next(c for c in self.panels if c["key"] == "H")
        theorem, study = h["milestone"]["results"]
        review = "cdf9a7a5-1458-4c9e-ac5a-5ba2f179ef5c"
        for ids in ([review, review], [theorem, review], [review, study]):
            with self.subTest(results=ids), self.assertRaisesRegex(ValueError, "kind: result"):
                chart.check_resolutions([{**h, "milestone": {**h["milestone"], "results": ids}}])

    def test_spoke_endpoints_do_not_mark_the_parent_goal(self):
        svg = ET.fromstring(chart.render(self.panels))
        self.assertEqual([p["key"] for p in self.panels if "milestone" in p], ["H"])
        for key, cost, endpoints in [
            ("C", "cost", {"Shared ternary weight": ["reuse"],
                           "W4A8 information": ["loss", "storage"],
                           "W4A8 decisions": ["loss"]}),
            ("T", "speed", {"Sharp probe limits": ["probes"],
                            "Prepared affine cutoff": ["cutoff", "scores"]}),
        ]:
            with self.subTest(key=key):
                panel, = (p for p in self.panels if p["key"] == key)
                self.assertEqual(chart.contributors(panel), [])
                parts = {p["label"]: p["reach"] for p in panel["partials"]}
                for label, poles in endpoints.items():
                    for pole in poles:
                        self.assertEqual(parts[label][pole], 100)
                self.assertLess(max(p.get(cost, 0) for p in parts.values()), 100)
                drawing = svg.find(f".//*[@id='covering-{key.lower()}']")
                self.assertIsNone(drawing.find(f".//*[@id='milestone-{key.lower()}']"))
                self.assertEqual(drawing.findall(f".//*[@stroke='{chart.YELLOW}']"), [])
                self.assertEqual(drawing.findall(".//{*}rect[@stroke-dasharray]"), [])

    def test_measured_cost_is_separate_from_storage_and_shared_weights(self):
        panel, = (p for p in self.panels if p["key"] == "C")
        parts = {p["label"]: p for p in panel["partials"]}
        measured = parts["W4A8 decisions"]
        self.assertGreater(measured["reach"]["cost"], 0)
        for name in ("W4A8 information", "Shared ternary weight"):
            self.assertNotIn("cost", parts[name]["reach"])
        sources = {s["path"] for s in measured["sources"]}
        for name in ("RESULTS.md", "wide/RESULTS.md", "menu/RESULTS.md", "reuse.md",
                     "lean/README.md", "rectangle/lean/README.md", "menu/lean/README.md"):
            self.assertIn("artifacts/pr22-cost/" + name, sources)

    def test_evidence_revisions(self):
        panels = {p["key"]: p for p in self.panels}
        for key in ("C", "H", "T"):
            with self.subTest(key=key):
                panel = panels[key]
                sources = {s["path"] for p in panel["partials"] for s in p["sources"]}
                digest = hashlib.sha256()
                for path in sorted(sources):
                    digest.update((chart.ROOT / path).read_bytes())
                self.assertEqual(panel["evidence_revision"], "sha256:" + digest.hexdigest())

    def test_combined_boundary_and_open_gap(self):
        panel = self.panels[1]
        first, second, other = panel["partials"][:3]
        first["reach"] = {"loss": 80, "rounding": 10}
        second["reach"] = {"loss": 20, "rounding": 50}
        other["reach"] = {p["id"]: 100 for p in panel["poles"]}
        panel["resolution"] = {"scope": "Synthetic joint result", "results": [
            Path(p["sources"][0]["path"]).stem for p in (first, second)
        ]}
        svg = ET.fromstring(chart.render([panel]))
        self.assertEqual(len(svg.findall(f".//{{*}}path[@fill='{chart.GOLD}']")), 1)
        self.assertEqual([t.text for t in svg.findall(".//{*}text")].count("C accepted"), 1)
        gold, = svg.findall(f".//{{*}}path[@stroke='{chart.GOLD}']")
        boundary = points(gold.get("d"))
        shapes = svg.find(".//*[@id='covering-c']").findall("{*}path")
        a, b = [points(p.get("d")) for p in shapes[:2]]
        center = chart.MARGIN + chart.PANEL_WIDTH / 2, chart.PANEL_TOP + 174
        self.assertEqual(boundary, [max(pair, key=lambda p: math.dist(center, p))
                                    for pair in zip(a, b)])
        # At interpolation weight 0.6 both reach 38%. Interpolating the
        # endpoint maxima would give 62%. Require a shared vertex at 38%.
        self.assertTrue(any(p == q and abs(max(abs(x - y) for x, y in zip(p, center))
                                           / chart.HALF_SIDE * 100 - 38) < .01
                            for p, q in zip(a, b)))
        self.assertIn(center, boundary)


if __name__ == "__main__":
    unittest.main()
