"""The successful compilation of an audit is insufficient to certify its dependencies."""
from unittest import TestCase

from verify_proofs import check_log


class ProofLogs(TestCase):
    names = ["LossGate.first", "LossGate.second"]
    lines = ["'LossGate.first' does not depend on any axioms",
             "'LossGate.second' depends on axioms: [propext,\n Classical.choice,\n Quot.sound]"]

    def test_permitted(self):
        check_log(self.names, "Build completed.\n" + "\n".join(self.lines) + "\nReplay matched.\n")

    def test_unexpected_dependencies(self):
        for dependency in ("sorryAx", "LossGate.second._native.native_decide.ax_1_1", "Unproved.claim"):
            with self.subTest(dependency=dependency), self.assertRaisesRegex(ValueError, "unexpected axioms"):
                check_log(self.names, "\n".join(self.lines).replace("propext", dependency))

    def test_incomplete_or_wrong_audit(self):
        for reports in (self.lines[1:], self.lines[::-1], self.lines * 2):
            with self.subTest(reports=reports), self.assertRaisesRegex(ValueError, "axiom reports"):
                check_log(self.names, "\n".join(reports))
