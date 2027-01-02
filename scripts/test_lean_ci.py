"""Exercise CI selection on a miniature import graph without installing Lean."""

from itertools import combinations
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import lean_ci as ci

sys.path.insert(0, str(ci.ROOT / "lean"))
import run_lean_linter as linter


class SelectionTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # An unsupported module in a PR must trigger a full build, not break
        # the tests before the planner can run.
        temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        root = Path(temp.name)
        modules = {
            "WalshCover.Representation": "", "CheckWalshCoverStatements": "",
            "KVReads.Li": "public import KVReads.Li.Reader",
            "KVReads.Li.Reader": "import all KVReads.Halfspace.Accuracy",
            "KVReads.Halfspace.Accuracy": "", "KVReads.AxiomAudit": "",
            "KVReads.VerifyLiAxioms": "import KVReads.AxiomAudit",
            "FixedGridQuantization.Channels": "", "CheckAxioms": "",
            "WalshSigns.Research.PaleySplit": "", "ManuscriptAudit": "",
            "CheckScanAxioms": "meta import KVReads.AxiomAudit",
            "SharedAxes": "public import FixedGridQuantization.Channels",
            "CheckSharedAxesAxioms": "meta import ManuscriptAudit",
            "CheckDecisionCertificatesAxioms": "meta import ManuscriptAudit",
            "CheckWalshCoverAxioms": "meta import ManuscriptAudit",
            "CheckGaugeFloorsAxioms": "meta import ManuscriptAudit",
        }
        files = set()
        for name, text in modules.items():
            path = root / "lean" / (name.replace(".", "/") + ".lean")
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text)
            files.add(path)
        with patch.object(ci, "ROOT", root), patch.object(ci, "tracked_sources", return_value=files):
            cls.inputs = ci.proof_inputs()

    def test_paper_correction(self):
        paths = {"README.md", "lean/Manuscripts.md", "lean/WALSH-COVER-SHA256SUMS",
                 "drafts/walsh-circuit-covers.tex", "drafts/walsh-circuit-covers.pdf",
                 "records/correction.md", "investigation/question.md", "scripts/build_map.rb"}
        self.assertEqual(ci.select(paths, self.inputs), set())

    def test_graph(self):
        for path, groups in [
            ("lean/WalshCover/Representation.lean", {"cover"}),
            ("lean/CheckWalshCoverStatements.lean", {"cover"}),
            ("lean/KVReads/Li.lean", {"li"}),
            ("lean/KVReads/Halfspace/Accuracy.lean", {"kv", "li"}),
            ("lean/KVReads/AxiomAudit.lean", {"kv", "li", "signs"}),
            ("lean/FixedGridQuantization/Channels.lean", {"grid", "tc"}),
            ("lean/ManuscriptAudit.lean", {"grid", "tc", "cover", "decision"}),
            ("lean/WalshSigns/Research/PaleySplit.lean", {"signs"}),
        ]:
            with self.subTest(path=path):
                self.assertEqual(ci.select({path}, self.inputs), groups)

    def test_dynamic_and_replay_inputs(self):
        for path, group in [
            ("artifacts/walsh-engineering-note/proof/WalshEdit/Signs.lean", "cover"),
            ("artifacts/walsh-engineering-note/proof/verify.sh", "cover"),
            ("lean/run_scan_audit.py", "signs"),
            ("lean/SCAN-SHA256SUMS", "signs"),
            ("lean/KVReads/Li/reference.py", "li"),
            ("lean/ProbeLimits/replay.py", "tc"),
            ("artifacts/tc-followup/normal-bits/construction.py", "tc"),
            ("artifacts/tc-overnight/t/theory/uniform32.txt", "tc"),
            ("scripts/exact_tc_gradient_observations.py", "grid"),
            ("artifacts/pr22-cost/menu/plan.md", "cost"),
            ("artifacts/tc-overnight/shared/dyadic.py", "cost"),
            ("artifacts/qualia-sprint-2026-12/k1b3/k-fixed-metadata.json", "kv"),
        ]:
            with self.subTest(path=path):
                self.assertEqual(ci.select({path}, self.inputs), {group})

    def test_full_on_unknown_or_shared_config(self):
        for path in (*ci.GLOBAL, "lean/Removed.lean", "lean/lean-toolchain",
                     "lean/lake-manifest.json", "lean/tc-manuscripts.toml",
                     "lean/run_lean_linter.py", "lean/new.config"):
            with self.subTest(path=path):
                self.assertEqual(ci.select({path}, self.inputs), ci.GROUPS)

    def test_parallel_jobs_and_combined_lint(self):
        # Exercise all 256 group combinations, including an empty plan,
        # advisory-only changes and mixed cases with no lint on one runner.
        for n in range(len(ci.GROUPS) + 1):
            for groups in combinations(sorted(ci.GROUPS), n):
                selected = set(groups)
                jobs = ci.job_outputs(selected)
                with self.subTest(groups=groups):
                    self.assertEqual(set(jobs["groups"].split()), selected)
                    for g in ci.GROUPS - {"decision"}:
                        self.assertEqual(jobs[g], "run" if g in selected else "skip")
                    self.assertEqual(jobs["proofs"] == "run",
                                     bool(selected - {"decision", "tc"}) or selected == {"decision"})
                    modules = [m for m in linter.MODULES if ci.owner(m) in selected]
                    hosts = set()
                    for m in modules:
                        if ci.owner(m) != "decision":
                            hosts.add("tc" if ci.owner(m) == "tc" else "proofs")
                    if not hosts and modules:
                        hosts.add("proofs")
                    for host in hosts:
                        self.assertEqual(jobs[host], "run")
                    expected = "combined" if len(hosts) == 2 else next(iter(hosts), "none")
                    self.assertEqual(jobs["lint"], expected)
                    if modules:
                        self.assertEqual(linter.lint_modules(jobs["groups"].split()), modules)

    def test_linter_scope(self):
        self.assertEqual(linter.lint_modules(ci.GROUPS), linter.MODULES)
        self.assertEqual(linter.lint_modules({"li"}), ["KVReads.Li"])
        self.assertEqual(set(map(ci.owner, linter.MODULES)), ci.LINT_GROUPS)
        self.assertEqual(linter.lint_modules({"cover", "cost"}), [])
        header = "lean-linter 0.8.0: 5 declarations under [KVReads]\n"
        stats = "".join(f"{check}: 0 (1 ms)\n" for check in linter.CHECKS)
        run = subprocess.CompletedProcess([], 0, "", header + stats)
        self.assertEqual(linter.validate(run, ["KVReads.Li"])[0], "5")
        with self.assertRaises(ValueError):
            linter.validate(run)


class BaselineTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.history = Path(temp.name) / "runs.json"
        self.repo = "owner/repo"
        self.run = dict(event="push", head_sha="a" * 40, head_branch="main", path=ci.WORKFLOW,
                        conclusion="success", status="completed", head_repository=dict(full_name=self.repo))
        self.write(self.run)

    def write(self, *runs):
        self.history.write_text(json.dumps({"workflow_runs": runs}))

    def plan(self, event="pull_request"):
        return ci.plan(event, self.history, self.repo, "b" * 40)[0]

    def test_only_successful_main_run(self):
        for change in [dict(event="pull_request"), dict(head_branch="topic"),
                       dict(head_repository=dict(full_name="fork/repo")), dict(status="in_progress"),
                       dict(conclusion="failure"), dict(path="other"), dict(head_sha="HEAD")]:
            with self.subTest(change=change), patch.object(ci, "git") as git:
                self.write(dict(self.run, **change))
                self.assertEqual(self.plan(), ci.GROUPS)
                git.assert_not_called()
        self.write(dict(self.run, conclusion="failure"), self.run)
        self.assertEqual(self.plan(), ci.GROUPS)

    def test_missing_history_and_forced_runs(self):
        with patch.object(ci, "git") as git:
            for event in ("workflow_dispatch", "schedule"):
                self.assertEqual(self.plan(event), ci.GROUPS)
            self.history.write_text("invalid")
            self.assertEqual(self.plan(), ci.GROUPS)
            self.history.unlink()
            self.assertEqual(self.plan(), ci.GROUPS)
            git.assert_not_called()

    def test_unsupported_imports_force_full_build(self):
        for source in ("import Std", "/- shared input -/ public import KVReads.Moments.Decision",
                       "import\n  WalshCover", "import A B"):
            with self.subTest(source=source), self.assertRaises(ValueError):
                ci.check_imports(source, {})
        with patch.object(ci, "git", return_value=b""), patch.object(ci, "proof_inputs", side_effect=ValueError):
            self.assertEqual(self.plan(), ci.GROUPS)
        ci.check_imports("/- inner /- import -/ -/\n-- import\npublic import Lean", {})

    def test_verified_unchanged_tree(self):
        self.write(dict(self.run, event="schedule"))
        with patch.object(ci, "git", return_value=b""), patch.object(ci, "proof_inputs", return_value={}):
            self.assertEqual(self.plan(), set())

    def test_ancestry_and_renames(self):
        with patch.object(ci, "git", side_effect=subprocess.CalledProcessError(1, "git")):
            self.assertEqual(self.plan(), ci.GROUPS)
        diff = b"lean/CheckWalshCoverStatements.lean\0lean/CheckAxioms.lean\0"
        inputs = {"cover": {"lean/CheckWalshCoverStatements.lean"}, "signs": {"lean/CheckAxioms.lean"}}
        with patch.object(ci, "git", side_effect=[b"", b"", diff]) as git, \
                patch.object(ci, "proof_inputs", return_value=inputs):
            self.assertEqual(self.plan("push"), {"cover", "signs"})
            self.assertIn("--no-renames", git.call_args.args)
            self.assertIn("HEAD", git.call_args.args)


if __name__ == "__main__":
    unittest.main()
