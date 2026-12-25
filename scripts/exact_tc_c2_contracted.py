#!/usr/bin/env python3
"""Short exact C2 continuation using precontracted columns.

The common prefix must already be certified on the same stable binary32 arrays.
See drafts/tc-short-tail.md for the count and the small-width restriction.
"""
import argparse
import json
from math import isfinite
from pathlib import Path
from time import monotonic

import numpy as np

import exact_tc_c2_tail as direct
import tc_tail_native as native


def estimate(n, d, m, cut):
    """Use the same accounting convention, including both limbs of each dot."""
    old = direct.estimate(n, d, m, cut)
    w = d-cut
    if not 1 <= w <= 4:
        raise ValueError("need 1 to 4 remaining columns")
    counts = old["counts"].copy()
    updates = m*w*(w-1)//2 + (w+1)*w*(w-1)//6
    counts.update(gram_scales=w*(w+1)//2+m*w, update_muls=2*updates, update_divisions=updates,
                  contraction_terms=m*w*(w-1)//2, frozen_terms=2*m*w*cut)
    return dict(n=n, d=d, m=m, cut=cut, width=w, counts=counts, work=sum(counts.values()),
                direct_work=old["work"])


def repair(lib, x, raw, prefix, cap, *, timeout=5.):
    """Return all grid codes. Failure, including any cap stop, gives no bank."""
    if type(cap) is not int or cap < 0:
        raise ValueError("invalid work cap")
    if type(timeout) not in (int, float) or not (0 < timeout and isfinite(timeout)):
        raise ValueError("invalid deadline")
    end = monotonic()+timeout
    for a in (x, raw, prefix):
        if type(a) is not np.ndarray or a.ndim != 2:
            raise ValueError("need three matrices")
    n, d = x.shape
    m, p = prefix.shape
    detail = estimate(n, d, m, p)
    if detail["work"] > cap:
        raise RuntimeError("contracted repair exceeds budget")

    def check():
        if monotonic() >= end:
            raise TimeoutError("contracted repair timed out")

    check()
    energy, gram, cross, b, peaks, meta = native.contract(lib, x, raw, prefix)
    check()
    w = d-p
    # Rows are [frozen contractions for all m weights, lower suffix triangle].
    # The contraction columns already contain B*q - 3*b, with no division.
    h = [[50*d*z for z in a+r] for a, r in zip(cross, gram, strict=True)]
    for r in h:
        r[-1] += energy
    high = max(abs(z).bit_length() for r in h for z in r)
    den, update, pivot = 1, 0, 0
    for j in reversed(range(w)):
        r = h[j]
        if r[-1] <= 0:
            raise ArithmeticError("nonpositive principal minor")
        pivot = max(pivot, r[-1].bit_length())
        for i in range(j):
            check()
            row = h[i]
            for k, z in enumerate(row):
                value = z*r[-1]-r[m+i]*r[k]
                update = max(update, value.bit_length())
                row[k], rem = divmod(value, den)
                if rem:
                    raise ArithmeticError("inexact division")
        den = r[-1]
    result = np.empty((m, d), np.int8)
    result[:, :p] = prefix
    score_bits = 0
    for i, weights in enumerate(b):
        check()
        peak = peaks[i]
        f = []
        for j, r in enumerate(h):
            u = 3*weights[j]
            num = u*r[-1] - r[i] - sum(r[m+k]*z for k, z in enumerate(f))
            bot = peak*r[-1]
            score_bits = max(score_bits, num.bit_length(), bot.bit_length())
            q = direct._round(num, bot)
            result[i, p+j] = q
            if j+1 < w:
                f.append(peak*q-u)
    check()
    detail.update(meta, cap=cap, energy_bits=energy.bit_length(), initial_bits=high,
                  pivot_bits=pivot, update_bits=update, score_bits=score_bits)
    return result, detail


def test(lib):
    rng = np.random.default_rng(15217)
    checked = calls = stops = 0
    for d in (1, 2, 3, 4, 5, 7, 13, 21):
        for n in (1, 3, 6):
            m = 5
            x = rng.integers(-8, 9, (n, d)).astype(np.float32)/8
            x[0, 0] = 3
            b = rng.integers(-11, 12, (m, d)).astype(np.float32)/4
            b[0].fill(0)
            if d >= 2:
                # One very small entry extends the common integer lattice.
                x[-1, -1] = 2.**-46
                b[-1, -1] = 2.**-25
            reference, _ = direct.repair(x, b, [[] for _ in b], 10**7)
            ref = np.array(reference, np.int8)
            for width in range(1, min(4, d)+1):
                cut = d-width
                need = estimate(n, d, m, cut)["work"]
                pre = np.ascontiguousarray(ref[:, :cut])
                got, record = repair(lib, x, b, pre, need)
                assert np.array_equal(got, ref)
                assert record["work"] == need == sum(record["counts"].values())
                checked += width*m
                calls += 1
                try:
                    repair(lib, x, b, pre, need-1)
                except RuntimeError as exc:
                    assert str(exc) == "contracted repair exceeds budget"
                    stops += 1
    assert calls == stops
    x = np.array([[3, 1]], np.float32)
    b = np.array([[169, 180], [-169, -180]], np.float32)
    shape = estimate(1, 2, 2, 1)
    for direction, code in ((-np.inf, 2), (None, 2), (np.inf, 3)):
        raw = b.copy()
        if direction:
            a = np.nextafter(b[0, 0], np.float32(direction))
            raw[:, 0] = (a, -a)
        pre = np.array([[3], [-3]], np.int8)
        got, _ = repair(lib, x, raw, pre, shape["work"])
        assert got.tolist() == [[3, code], [-3, -code]]
    return dict(seed=15217, calls=calls, codes=checked, cap_stops=stops, signed_neighbors=6,
                work=[estimate(248, 896, 16, 896-w)["work"] for w in range(1, 5)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lib", type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    print(json.dumps(test(native.load(args.lib)), sort_keys=True))
