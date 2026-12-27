"""Portable test of trial receipts including a restart mid-layer."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

BASE = Path(__file__).resolve().parent
if (BASE.parent / "tc-overnight").is_dir():
    sys.path[:0] = [str(BASE.parent / d) for d in
                    ("tc-overnight/checks", "tc-overnight/shared", "tc-followup/calibration")]
from study import Journal, compare, METHODS, Engine, pin, d
from reference import evaluate
from transcript import replay


class Tiny:
    ns = 0

    def __call__(self):
        pass


def run(filename):
    engine = Engine(filename, None)
    rand = np.random.default_rng(86)
    x = rand.integers(-10, 11, size=(64, 16)).astype(np.float32)
    w = rand.integers(-10, 11, size=(128, 16)).astype(np.float32)
    table = evaluate(w, x)
    curve = d.exact_curve(table)
    packet = d.loss_sketch.pack(*w.shape, *d.loss_sketch.grouped_coefficients(table, 1))
    from hashlib import sha256
    ref = dict(table=table, curve=curve, packet=sha256(packet).hexdigest())
    stress = [b+e for b,_,_ in curve for e in (-1,0,1)]
    asks = [0, curve[0][0], curve[-1][0], 0]*16
    with TemporaryDirectory() as root:
        journal = Journal(root, {"set": 1})
        for method in METHODS:
            cache, saved = {}, {}
            def start():
                return compare(method, engine, w, x, cache, "x", asks, False, ref,
                               stress, saved, Tiny())
            row = journal.row(1, 0, method, "x", x, cache, engine, saved, Tiny(), start)
            assert row["cache_miss"] and not row.get("unknown")
            assert len(row["clocks"]["prefix"]) == len(row["clocks"]["prefix_poll"]) == 64
            fresh_cache, other = {}, {}
            def never():
                raise AssertionError("tried to repeat a complete arm")
            got = journal.row(1, 0, method, "x", x, fresh_cache, engine, other, Tiny(), never)
            assert pin(row) == pin(got) and pin(saved) == pin(other)
            assert replay(got, other, ref, *w.shape, False, asks, stress) > 0
            cached = compare(method, engine, w, x, fresh_cache, "x", asks, False, ref,
                             stress, other, Tiny())
            assert not cached["cache_miss"] and cached["replies"] == row["replies"]
        assert journal.resumed == len(METHODS)
    print("verified journal and activation reuse across", len(METHODS), "methods")


if __name__ == "__main__":
    run(sys.argv[1])
