#!/usr/bin/env python3
"""Small cross-language replays for the guarded head and one-row calibration."""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

import numpy as np

from check_tc_decision_replay import lean, matrix, row
from exact_tc_c2_row import instance, scale, screen, summary
from exact_tc_c2_schur import dot, ref_keys, ref_path, transpose
from exact_tc_t2_fallback import _exp_neg
import replay_tc_c2_row as one
import replay_tc_t2_certified as dense


def masses(lib, logits, out, stats):
    raw = logits.copy()
    assert lib.masses(*raw.shape, raw) == 0
    t = F(1) + F(1, 2**38)
    for z, measured in zip(logits, raw, strict=True):
        anchor = F(float(z.max()))
        for a, b in zip(z, measured, strict=True):
            logit, value = F(float(a)), F(float(b))
            # Independent check of the strict inequalities as well as bit agreement.
            lo, hi = _exp_neg(anchor-logit, 640)
            assert value*2**640 < lo*t and hi < t*value*2**640
            print("M", anchor, logit, value, sep="|", file=out)
            stats["masses"] += 1


def factors(radius):
    f = 1/(1-radius/32)
    for _ in range(5):
        f *= f
    return f*dense.SLACK


def gains(x, y, out, stats):
    pair = factors(x)*factors(y)
    for a, b, dense_gain, compact_gain in zip(x, y, pair*pair, pair**2*dense.SLACK, strict=True):
        print("G", *(F(float(z)) for z in (a, b, dense_gain, compact_gain)), sep="|", file=out)
        stats["gain_pairs"] += 1


def head(lib, w, x, out, stats):
    # Five rows exercise the blocked loop and remainder for both precisions.
    y = np.zeros(len(x), np.int64)
    dense.validate(w, x, y)
    wm = dense.max_norm(w)
    radius = []
    for mode, p in (("bf16", 8), ("fp32", 24), ("fp64", 53)):
        z, r = dense.logits(lib, mode, w, x, wm)
        for i, candidate in enumerate(x):
            for j, weight in enumerate(w):
                print("D", p, row(map(F, weight.tolist())), row(map(F, candidate.tolist())),
                      F(float(z[i, j])), F(float(r[i])), sep="|", file=out)
                stats[mode] += 1
                stats["coordinate_products"] += len(candidate)
        if np.ptp(z, axis=1).max() <= 256:
            masses(lib, z, out, stats)
            actual = dense.masses(lib, mode, w, x, y, wm)[2]
            assert np.array_equal(actual[r < 16], factors(r[r < 16]))
        radius.append(r)
    for r in radius:
        valid = (r < 16) & (radius[2] < 16)
        gains(r[valid], radius[2][valid], out, stats)


def t_cases(lib, out, stats):
    rng = np.random.default_rng(250091)
    for d in (16, 32, 80, 896, 1024):
        w = dense.bf16(rng.standard_normal((3, d)).astype(np.float32)/8)
        x = rng.standard_normal((5, d)).astype(np.float32)/2
        x[0] = 0
        head(lib, w, x, out, stats)
    w = np.zeros((1, 16), np.float32)
    w[0, :3] = 4096, 1, -4096
    x = w.copy()
    x[0, 2] = 4096
    # Middle term is lost by the binary32 and binary64 reductions respectively.
    for val in (1, 2.**-30):
        x[0, 1] = val
        head(lib, w, x, out, stats)
    w.fill(0)
    w[0, 0] = 1
    x.fill(0)
    x[0, 0] = 1025/1024
    head(lib, w, x, out, stats)
    masses(lib, np.array([[0., -256., -np.nextafter(256., 0.), -2.**-110, 0.],
                          [128., -128., 128., -127.75, 0.]]), out, stats)
    bad = np.array([[0., -np.nextafter(256., np.inf)]])
    assert lib.masses(1, 2, bad) != 0
    stats["span_over_rejected"] += 1
    r = np.array([0., 2.**-105, 1., 7., np.nextafter(16., 0.)])
    gains(r, r, out, stats)


def c_bank(rows, weights, out, stats, *, timed=True):
    cols = transpose(rows)
    d = len(cols)
    keys = ref_keys(cols, sum(dot(a, a) for a in cols)/(50*d))
    kept = summary(rows)
    if timed:
        state = one.check_matrix(np.array(rows, np.float64))
        assert (state is None) == (kept is None)
        if kept is not None:
            assert state.tolist() == kept
    for raw in weights:
        ref, _ = ref_path(keys, scale(raw))
        prefix, visits = screen(kept, raw)
        count = len(visits) if kept is not None else 1
        assert prefix == ref[:len(prefix)]
        if timed:
            actual = one.read(state, np.array([raw], np.float64))
            assert (actual is not None) == (len(prefix) == d and kept is not None)
            if actual is not None:
                assert actual.tolist() == [ref]
            stats["integer_readouts"] += 1
        print("C", matrix(cols), row(raw), int(kept is not None), row(prefix), count, row(ref),
              sep="|", file=out)
        stats["one_row"] += 1
        stats["examined"] += count
        stats["complete"] += len(prefix) == d
        stats["matrix_rejected"] += kept is None
        stats["margin_stop"] += kept is not None and len(prefix) < d
        stats["restart_checks"] += len(prefix)+1


def c_cases(out, stats):
    for h in range(1, 4):
        for signs in product((-1, 1), repeat=h):
            c_bank(*instance(signs, Random(677+h)), out, stats)
    rng = Random(46033)
    for d in (1, 2, 3, 4, 6):
        eye = [[F(i == j) for j in range(d)] for i in range(d)]
        weights = [[0]*d, *[[rng.randint(-20, 20) for _ in range(d)] for _ in range(10)]]
        for _ in range(3):
            kept = [F(rng.randint(-1, 1)) for _ in range(d)]
            c_bank([kept, *eye], weights, out, stats)
            c_bank([kept, *eye, *eye], weights[:2], out, stats)
    eye = [[F(i == j) for j in range(3)] for i in range(3)]
    c_bank([[F(0)]*3, *eye], [[1, -3, 6], [19, 19, 120]], out, stats)
    c_bank([[F(0), F(3, 2), F(3, 2)], *eye], [[19, 19, 120]], out, stats, timed=False)
    c_bank([[F(0), F(0)], [F(3), F(1)]], [[1, 4]], out, stats, timed=False)


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lib", type=Path, required=True)
    args = parser.parse_args()
    lib = dense.load_kernel(args.lib)
    with TemporaryDirectory() as directory:
        src = Path(directory).resolve()/"replay.txt"
        stats = Counter()
        with src.open("w") as out:
            t_cases(lib, out, stats)
            c_cases(out, stats)
        print(stats)
        print(lean("Arithmetic", str(src)).strip())


if __name__ == "__main__":
    main()
