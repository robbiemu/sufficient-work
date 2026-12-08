"""Reject malformed holdout receipts before billing any of their groups."""

from copy import deepcopy
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import verify_panel


class PanelCoverage(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.packet = Path(__file__).resolve().parent
        cls.case = "qwen2-pg19-16384-L00.json.gz"
        with gzip.open(cls.packet / "holdout" / cls.case, "rt", encoding="utf-8") as stream:
            cls.published = json.load(stream)
        cls.policy, = cls.published["arms"]

    def setUp(self):
        self.receipt = deepcopy(self.published)

    def assert_rejected(self, message):
        with TemporaryDirectory() as directory:
            receipts = Path(directory)
            with gzip.open(receipts / self.case, "wt", encoding="utf-8") as stream:
                json.dump(self.receipt, stream)
            with patch.object(verify_panel, "cost") as cost:
                with self.assertRaisesRegex(ValueError, message):
                    verify_panel.validate(
                        self.packet / "freeze.json",
                        self.packet / "capture-manifests",
                        receipts,
                        allow_partial=True,
                    )
                cost.assert_not_called()

    def test_duplicate_wire_group_cannot_hide_bad_certificate(self):
        first, second = self.receipt["wire"]
        self.receipt["wire"][1] = deepcopy(first)
        group = second["group"]
        unchecked = next(row for row in self.receipt["rows"] if row["group"] == group)
        unchecked["arms"][self.policy]["bound"][0] = 1.0
        self.assert_rejected("wire group IDs must cover")

    def test_duplicate_row(self):
        self.receipt["rows"][1] = deepcopy(self.receipt["rows"][0])
        self.assert_rejected("duplicate row identity")

    def test_missing_row(self):
        self.receipt["rows"].pop()
        self.assert_rejected("missing row identities")

    def test_unexpected_row(self):
        self.receipt["rows"][0]["offset"] = -1
        self.assert_rejected("unexpected row identity")

    def test_missing_arm(self):
        del self.receipt["rows"][0]["arms"][self.policy]
        self.assert_rejected("must have exactly the arms")

    def test_extra_arm(self):
        arms = self.receipt["rows"][0]["arms"]
        arms["unexpected"] = deepcopy(arms[self.policy])
        self.assert_rejected("must have exactly the arms")


if __name__ == "__main__":
    unittest.main()
