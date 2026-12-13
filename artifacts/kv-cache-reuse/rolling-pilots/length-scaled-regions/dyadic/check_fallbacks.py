"""Independently reconstruct all 512 emitted FP32 words on every dense exit.

The sparse complete-tape shadow tests every reached candidate before the
fallback. This check reconstructs the final dense coefficients, integer
reductions and rounding without calling terminal.py's dense implementation.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
import json

import numpy as np

from aggregate import CASES, stream
from audit_paid import audit, checked_dots
from inputs import digest, iv
from lifecycle import trajectory


def nearest(value):
    guess = np.float32(float(value))
    candidates = (guess, np.nextafter(guess, np.float32(-np.inf)),
                  np.nextafter(guess, np.float32(np.inf)))
    best = min(candidates, key=lambda a: (abs(value-F(float(a))), int(a.view("<u4")) & 1))
    assert np.isfinite(best)
    return best if best != 0 else np.float32(0.)


def check(q, k, v, mpfr, expected):
    n = len(k)
    dots, e = checked_dots(q, *audit.integer_operands(k))
    delta = dots - dots.max(axis=1, keepdims=True)
    lower, upper = audit.mpfr_reader(mpfr.resolve())(delta, e)
    # Replay only the specified lower-endpoint selection on independent dots.
    # Every native operand here takes the fast relative enclosure branch.
    raw = delta.astype(object) << (266+e)
    a, b = iv.exp_bounds(*iv.shifted_dot_bounds(raw, np.zeros(4, dtype=object), 128))
    assert np.all((a <= lower) & (upper <= b))
    assert np.all(b <= np.nextafter(a * (1025./1024.), -np.inf))
    bits = n.bit_length()+24
    assert bits < 53
    coeff = np.ldexp(a, bits).astype("<i8")
    assert np.all(coeff.max(axis=1) == 1 << bits)
    assert np.all(np.ldexp(lower, bits) >= coeff)
    assert np.all(np.ldexp(upper, bits) <= coeff + 2)
    v_int, shift = audit.integer_operands(v)
    numer = np.zeros((4, 128), dtype=object)
    for start in range(0, n, 1024):
        numer += coeff[:, start:start+1024].astype(object) @ v_int[start:start+1024].astype(object)
    den = [int(s) << shift for s in coeff.astype(object).sum(axis=1)]
    out = np.array([[nearest(F(int(x), d)) for x in row]
                    for row, d in zip(numer, den, strict=True)], dtype="<f4")
    assert digest(out) == expected
    return dict(visible=n, bits=bits, output_sha256=expected, coefficients_sha256=digest(coeff),
                sharper_floor_differences=int((coeff != np.ldexp(lower, bits).astype("<i8")).sum()))


def run(raw, nested, walk, mpfr):
    result = []
    for case in (*CASES, "nested"):
        count = 1152 if case == "nested" else 384
        rows = [json.loads(line) for line in stream(walk, f"{case}-0-{count}").splitlines()]
        assert len(rows) == count
        k, v, windows, _ = trajectory(nested if case == "nested" else raw, case)
        for index, row in enumerate(rows):
            if row["issued"]:
                continue
            size, q, pos = windows[index//384]
            off = index%384
            n = int(pos[off])+1
            assert (row["nominal"], row["offset"], row["visible"]) == (size, off, n)
            assert row["reason"] == "grid exhaustion" and row["raw_K_B"] == row["V_B"] == n*256
            witness = check(q[off], k[:n], v[:n], mpfr, row["output_sha256"])
            result.append(dict(case=case, nominal=size, offset=off, **witness))
    return dict(calls=len(result), dense_words=512*len(result), exits=result)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    for name in ("raw", "nested", "walk", "mpfr"):
        p.add_argument(name, type=Path)
    args = p.parse_args()
    print(json.dumps(run(args.raw, args.nested, args.walk, args.mpfr), indent=2, sort_keys=True))
