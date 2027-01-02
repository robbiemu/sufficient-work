"""Regression tests for the non-blocking manuscript review warnings."""

from contextlib import redirect_stdout
from io import StringIO
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import check_paper_changes as review


TABLE = """## From manuscripts to checks
| [A](../drafts/a.tex) and [A2](../drafts/a-v2.tex) | [Theorem](A.lean) |
| [B](../drafts/b.tex) | [Audit](B.lean) |
| [C](../drafts/c.tex) | Written proof only |
## From Lean files to written work
[Standalone](Other.lean)
"""
SOURCES = {review.INDEX: TABLE, "lean/A.lean": "public import A.Main",
           "lean/A/Main.lean": "import all Shared", "lean/B.lean": "meta import Shared",
           "lean/Shared.lean": "", "lean/Other.lean": ""}


class PaperChangesTest(unittest.TestCase):
    def warnings(self, *paths, after=SOURCES):
        return list(review.differences(set(paths), SOURCES, after))

    def test_both_directions(self):
        paper = self.warnings("drafts/a.tex", "drafts/a.pdf")
        self.assertEqual([p for p, _ in paper], ["drafts/a.tex"])
        self.assertIn("without a related Lean edit", paper[0][1])
        self.assertEqual(self.warnings("drafts/a.pdf")[0][0], "drafts/a.pdf")
        proof = self.warnings("lean/A/Main.lean")
        self.assertEqual(len(proof), 1)
        self.assertIn("drafts/a.tex", proof[0][1])

    def test_linked_pdf_and_standalone_proof(self):
        rows = """## From manuscripts to checks
| [Note](../note/a.tex) · [PDF](../note/output/pdf/title.pdf) | [Audit](../note/proof/A.lean) |
"""
        files = {review.INDEX: rows}
        pdf, proof = "note/output/pdf/title.pdf", "note/proof/A.lean"
        self.assertEqual([p for p, _ in review.differences({pdf}, files, files)], [pdf])
        self.assertFalse(list(review.differences({pdf, proof}, files, files)))
        self.assertIn("note/a.tex", next(review.differences({proof}, files, files))[1])

    def test_match_by_family(self):
        self.assertFalse(self.warnings("drafts/a-v2.tex", "lean/A/Main.lean"))
        self.assertEqual(len(self.warnings("drafts/a.tex", "lean/B.lean")), 2)
        self.assertFalse(self.warnings("drafts/c.tex", "lean/Other.lean", "docs/notes.md"))

    def test_shared_dependency(self):
        self.assertEqual(len(self.warnings("lean/Shared.lean")), 2)
        remaining = self.warnings("lean/Shared.lean", "drafts/a-v2.pdf")
        self.assertEqual(len(remaining), 1)
        self.assertIn("drafts/b.tex", remaining[0][1])

    def test_removed_entry_and_new_import(self):
        after = {**SOURCES, "lean/A.lean": "import New", "lean/New.lean": ""}
        del after["lean/A/Main.lean"]
        self.assertEqual(len(self.warnings("lean/A/Main.lean", "lean/New.lean", after=after)), 1)
        self.assertEqual(len(self.warnings("lean/A/Main.lean", after=after)), 1)
        self.assertEqual(len(self.warnings("lean/New.lean", after=after)), 1)

    def test_shared_harness_does_not_merge_papers(self):
        rows = """## From manuscripts to checks
| [Grid](../grid.tex) | [Audit](CheckFixedGridQuantizationAxioms.lean) |
| [Gauge](../gauge.tex) | [Audit](CheckGaugeFloorsAxioms.lean) and [replay](ReplayTC.lean) |
"""
        files = {review.INDEX: rows, "lean/ReplayTC.lean": "import FixedGridQuantization",
                 "lean/CheckFixedGridQuantizationAxioms.lean": "import FixedGridQuantization",
                 "lean/FixedGridQuantization.lean": ""}
        self.assertEqual(len(list(review.differences({"lean/ReplayTC.lean"}, files, files))), 2)
        change = {"lean/FixedGridQuantization.lean", "grid.tex"}
        self.assertFalse(list(review.differences(change, files, files)))

    def test_annotation_uses_event_base(self):
        base = "a" * 40
        with tempfile.TemporaryDirectory() as temp:
            summary = Path(temp) / "summary"
            env = {"LEAN_BASE": base, "GITHUB_STEP_SUMMARY": str(summary)}
            output = StringIO()
            with patch.dict(os.environ, env), redirect_stdout(output), \
                    patch.object(review, "git", return_value=b"drafts/a.tex\0") as git, \
                    patch.object(review, "snapshot", return_value=SOURCES):
                self.assertIsNone(review.main())
            self.assertIn(base, git.call_args.args)
            self.assertIn("::warning file=drafts/a.tex", output.getvalue())
            self.assertIn("drafts/a.tex", summary.read_text())


if __name__ == "__main__":
    unittest.main()
