"""Exercise the advisory check's handling of incomplete and ambiguous runs."""

import json
from subprocess import CompletedProcess
import unittest

from run_lean_linter import CHECKS, MODULES, validate


class ReportTest(unittest.TestCase):
    roots = ", ".join(module.split(".")[0] for module in MODULES)
    header = f"lean-linter 0.8.0: 123 declarations under [{roots}]\n"
    stats = "".join(f"{check}: 0 (5 ms)\n" for check in CHECKS)
    clean = header + stats
    found = clean.replace("duplicate: 0", "duplicate: 1")
    row = json.dumps(dict(check="duplicate", module="KVReads", line=1,
                          declaration="Example.one", message="same statement"))

    def test_complete(self):
        self.assertEqual(validate(CompletedProcess([], 0, "", self.clean)), ("123", {}))
        self.assertEqual(validate(CompletedProcess([], 1, self.row, self.found)),
                         ("123", {"duplicate": 1}))

    def test_unusable(self):
        for case in [
            (1, "", "uncaught exception: unknown module prefix 'MissingLibrary'"),
            (0, "", ""), (0, "", self.header), (1, self.row, self.header),
            (1, self.row, self.clean), (1, "", self.found), (1, "{}", self.found),
            (1, "{", self.found), (1, "", self.clean), (0, self.row, self.found),
            (2, self.row, self.found), (-9, self.row, self.found),
            (0, "", self.clean.replace("123 declarations", "0 declarations")),
        ]:
            with self.subTest(case=case), self.assertRaises(ValueError):
                validate(CompletedProcess([], *case))


if __name__ == "__main__":
    unittest.main()
