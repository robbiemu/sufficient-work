"""Test the actual request path after applying fresh.patch to a disposable copy."""
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from math import sqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import sys
import unittest
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
ORIGINAL = HERE.parents[1] / "tc-followup/selection/fresh.py"
SOURCE_SHA = "8b79455ec95d9db909e7313797463109670dba2b10f54faa0385b7372771d03c"
ROWS = list(range(65))
# Visit odd IDs in the pilot. A later fallback must revisit earlier even IDs.
DRAW = ROWS[1:64:2] + ROWS[:64:2]


def load(path):
    spec = spec_from_file_location("driver", path)
    driver = module_from_spec(spec)
    # No acquisition environment or weights are needed to exercise request().
    imports = dict(
        night_guard=SimpleNamespace(poll=None),
        transfer=SimpleNamespace(ft=None, p=None, c=None, tp=None, torch=None),
        transfer_clock=SimpleNamespace(extract=None, parts=None, priority_cost=None),
        fresh_prepare=SimpleNamespace(OUTPUT=None, KINDS=None, record=None),
        energy_policy=SimpleNamespace(),
    )
    with patch.dict(sys.modules, imports):
        spec.loader.exec_module(driver)
    return driver


def order(scores, ids=range(64)):
    return sorted(ids, key=lambda i: (-scores[i], i))


def inversions(first, second):
    # Independent quadratic definition on the 32 selected IDs.
    return sum(second.index(i) > second.index(j)
               for k, i in enumerate(first) for j in first[k+1:])


def parts(row, query):
    norm_sq = sum(x*x for x in row)
    return norm_sq, 0 if query is None else sum(x*y for x, y in zip(row, query, strict=True))


def exercise(driver, label, *, bad_proxy=None, bad_full=None, reverse=False,
             full_depth=False, invalid_partial=False, deep=False):
    full, partial = [], []
    query = {"head": (0 if full_depth else 1, 0), "embedding": (1 if full_depth else 0,)}
    if deep:
        # A head alone covers 1/5 of the energy. Only the final block reaches 90%.
        query.update(final=(0,), attn0=(0,), mlp0=(0,), attn1=(2,), mlp1=(0,))
    zeros = {key: (0,)*len(vec) for key, vec in query.items()}

    def features(i):
        if i == bad_full:
            return zeros
        if i == 64:
            return query
        return {**zeros, "head": (0, 0) if i == bad_proxy else (1, i+1),
                "embedding": (100*(64-i) if reverse else 1,)}

    def extract(model, i, mode, blocks):
        full.append(i)
        return features(i)

    def suffix(model, i, blocks, depth):
        partial.append(i)
        if depth != int(deep) or "embedding" in blocks:
            raise AssertionError("Unexpected partial execution")
        result = {k: features(i)[k] for k in blocks}
        if invalid_partial:
            result["head"] = (float("nan"), 0)
        return result

    driver.ft = SimpleNamespace(GROUPS=list(query), DEPTH=2 if deep else 1)
    driver.p = SimpleNamespace(order=order, inversions=inversions)
    driver.priority_cost = lambda name: 0
    driver.extract, driver.partial, driver.parts = extract, suffix, parts
    result = driver.request(None, ROWS, DRAW, label)
    return result, full, partial


class RequestTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if sha256(ORIGINAL.read_bytes()).hexdigest() != SOURCE_SHA:
            raise ValueError("Unexpected driver revision")
        cls.old = load(ORIGINAL)
        with TemporaryDirectory() as tmp:
            dest = Path(tmp) / "fresh.py"
            with (HERE / "fresh.patch").open("rb") as diff:
                run(["patch", "-s", "-o", dest, ORIGINAL], stdin=diff, check=True)
            cls.driver = load(dest)

    def check_fallback(self, **options):
        ref, _, _ = exercise(self.driver, "full", **options)
        got, reads, attempts = exercise(self.driver, "policy", **options)
        self.assertFalse(got["pilot"])
        self.assertEqual(got["order"], ref["order"])
        self.assertEqual(got["full"], ref["full"])
        self.assertCountEqual(reads, ROWS)  # query plus exactly one full read per ID
        self.assertEqual(got["partial_rows"], attempts)
        return got, attempts

    def test_every_zero_proxy_position(self):
        for k, i in enumerate(DRAW):
            with self.subTest(row=i):
                got, attempts = self.check_fallback(bad_proxy=i)
                self.assertEqual(got["invalid_proxy"], i)
                self.assertEqual(attempts, DRAW[32:k+1])
                self.assertEqual(got["sample"], DRAW[:min(k+1, 32)])
                self.assertEqual(got["discord"], None if k < 32 else 0)
                # Full-only support gives a well-defined zero cosine.
                self.assertEqual(got["full"][i], 0)
                self.assertEqual(got["order"][-1], i)

    def test_query_selects_multiple_groups(self):
        for i in (DRAW[23], DRAW[-1]):
            got, _ = self.check_fallback(deep=True, bad_proxy=i)
            self.assertEqual(got["depth"], 1)
            self.assertEqual(got["selected"], ["head", "final", "attn1", "mlp1"])
            self.assertEqual(got["invalid_proxy"], i)

    def test_executing_driver_and_draw_match_record(self):
        draws = ORIGINAL.parents[1] / "plans/fresh-draws.json"
        with TemporaryDirectory() as tmp:
            source = Path(tmp) / "fresh.py"
            actual_draws = source.with_name(draws.name)
            actual_draws.write_bytes(draws.read_bytes())
            with (HERE / "fresh.patch").open("rb") as diff:
                run(["patch", "-s", "-o", source, ORIGINAL], stdin=diff, check=True)
            code = {x.name: sha256(x.read_bytes()).hexdigest() for x in (source, actual_draws)}
            self.assertEqual(code["fresh.py"], "e6decc00f5d94b03a12951329a41812bd3d3c09e9e97ff851de0eeeecb2ec7ec")
            driver = load(source)
            self.assertEqual(len(driver.locked_plans(code)), 4)
            with self.assertRaises(ValueError):
                driver.locked_plans({**code, "fresh.py": SOURCE_SHA})
            actual_draws.write_bytes(draws.read_bytes() + b" ")
            with self.assertRaises(ValueError):
                driver.locked_plans(code)

    def test_original_failure(self):
        for i in (DRAW[8], DRAW[-1]):
            with self.assertRaises(AssertionError):
                exercise(self.old, "policy", bad_proxy=i)

    def test_positive_inputs(self):
        for label, opts in [("policy", {}), ("policy", {"reverse": True}),
                            ("policy", {"full_depth": True}), ("full", {})]:
            old, reads, attempts = exercise(self.old, label, **opts)
            got, reads2, attempts2 = exercise(self.driver, label, **opts)
            self.assertEqual((reads, attempts), (reads2, attempts2))
            for key in old.keys() - {"cost", "setup"}:
                self.assertEqual(old[key], got[key])
            self.assertIsNone(got["invalid_proxy"])
            self.assertEqual(got["pilot"], label == "policy" and not opts)
        self.assertEqual(got["full"][0], 1 / sqrt(3))

    def test_nonfinite_partial(self):
        got, attempts = self.check_fallback(invalid_partial=True)
        self.assertEqual(attempts, [0])
        self.assertEqual(got["invalid_proxy"], 0)

    def test_undefined_full_cosine(self):
        for i in (64, DRAW[8], DRAW[-1]):
            for method in ("full", "policy"):
                with self.assertRaises(self.driver.UndefinedFullCosine):
                    exercise(self.driver, method, bad_full=i)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("The original regression needs assertions enabled")
    unittest.main()
