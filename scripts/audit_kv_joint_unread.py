#!/usr/bin/env python3
"""Numerical and indistinguishability checks for the two joint unread-key policies."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from kv_cert_intervals import norm_bounds
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_joint_unread import (
    BASE,
    MIXED,
    PAGE,
    RANK,
    WIDTH,
    bf16_words,
    read_policy,
    seal,
)
from kv_joint_unread_anchor import HEADER, pack_weighted, try_anchor


def audit():
    heads = 6
    dims = np.arange(RANK, dtype=np.uint8)
    result = {}

    def page_case(keys, values, q, *, identical=None):
        kw, vw = bf16_words(keys), bf16_words(values)
        b, j = seal(kw[:-1], vw[:-1], dims)
        cap = np.asarray([a.max() for a in norm_bounds(values)], dtype="<f8").tobytes()
        dense = dense_reference_bounds(q, keys, values)
        out = {}
        for key, extra in (("centers", None), ("mixed8", j)):
            x, bound, cost = read_policy(q, kw, vw, b, extra, dims.tobytes(), cap)
            error = reference_error_bounds(x, dense)[1]
            if np.any(error > bound) or np.any(bound > 0.05):
                raise ArithmeticError("fixture failed its independent exact-dot audit")
            out[key] = dict(**cost, upper=bound.tolist(), directed_error=error.tolist())
        if identical is not None and (b, j, cap) != identical:
            raise ArithmeticError("signed completion changed packed synopsis bytes")
        return out, (b, j, cap)

    q = np.zeros((heads, WIDTH))
    q[:, 0] = 1.25
    keys = np.zeros((8 * PAGE + 1, WIDTH))
    values = np.zeros_like(keys)
    keys[:-1:2, 0] = 1.0
    keys[1:-1:2, 0] = -1.0
    values[:] = keys
    result["small_span_correlation"], _ = page_case(keys, values, q)
    if (
        result["small_span_correlation"]["mixed8"]["opened_pages"] != 0
        or result["small_span_correlation"]["centers"]["opened_pages"] == 0
    ):
        raise AssertionError("fixture must distinguish the first mixed term from marginal means")
    # Eight independent copies of the prior three-score, two-completion example.
    keys[:-1, 0] = np.tile([-1.0, 0.0, 0.0, 1.0], 2 * PAGE)
    values[:-1, 0] = np.tile([1.0, -1.0, -1.0, 1.0], 2 * PAGE)
    q[:, 0] = 64.0
    result["quadratic_plus"], original = page_case(keys, values, q)
    result["quadratic_minus"], _ = page_case(
        keys, np.where(values == 0.0, 0.0, -values), q, identical=original
    )
    qref = dense_reference_bounds(q, keys, values)
    result["quadratic_one_sided_output_lower"] = float(qref.lower[0, 0])
    result["quadratic_packed_sha256"] = sha256(b"".join(original)).hexdigest()
    # Mixed extreme magnitudes: huge equal key score makes the ordinary
    # absolute-score frame unusable and triggers the exact-integer retry.
    keys.fill(0.0)
    keys[:, 0] = 2.0**60
    keys[:-1:2, 1] = 4.0
    q.fill(0.0)
    q[:, :2] = [2.0**60, 1.0]
    result["large_common_shift"], _ = page_case(keys, values, q)
    if not all(x["exact_retries"] for x in result["large_common_shift"].values()):
        raise AssertionError("expected an explicitly billed dense exact-dot retry")
    for exponent in (-133, 0, 120):
        keys.fill(0.0)
        keys[:-1:2, 0] = 1.0
        keys[1:-1:2, 0] = -1.0
        values = np.zeros_like(keys)
        values[:, 1] = keys[:, 0] * 2.0**exponent
        q.fill(0.0)
        q[:, 0] = 0.125
        anchors = np.zeros_like(q)
        n = len(keys) - 1
        header = np.frombuffer(pack_weighted(anchors, keys[:n], values[:n]), HEADER)
        caps = [z.max() for z in norm_bounds(values)]
        estimate = try_anchor(q, anchors, header, keys[n:], values[n:], caps)
        if estimate is None:
            raise AssertionError("known small tilt should pass at all three value exponents")
        x, upper, *_ = estimate
        real = reference_error_bounds(x, dense_reference_bounds(q, keys, values))[1]
        if np.any(real > upper):
            raise AssertionError("tilted transfer missed the reference")
        result[f"anchor_exponent_{exponent}"] = dict(upper=upper.tolist(), exact=real.tolist())
    # One very large common score can make its shifted partition lower bound
    # zero. Other columns from the same publication must remain usable.
    keys = np.zeros((PAGE + 1, WIDTH))
    keys[:, 0] = 2.0**60
    values = np.zeros_like(keys)
    values[:, 1] = 1.0
    ordinary = np.zeros((heads, WIDTH))
    extreme = ordinary.copy()
    extreme[0, 0] = 2.0**60
    separate = np.frombuffer(pack_weighted(ordinary, keys[:-1], values[:-1]), HEADER)
    packed = pack_weighted(np.vstack((ordinary, extreme)), keys[:-1], values[:-1])
    paired = np.frombuffer(packed, HEADER)
    if np.flatnonzero(paired["zl"] == 0.0).tolist() != [heads]:
        raise AssertionError("an invalid partition affected another column")
    cap = [x.max() for x in norm_bounds(values)]
    tail = keys[-1:], values[-1:], cap
    for header in (separate, paired[:heads]):
        estimate = try_anchor(ordinary, ordinary, header, *tail)
        if estimate is None or np.any(estimate[0] != values[-1]):
            raise AssertionError("an ordinary anchor lost its constant-value return")
    if try_anchor(extreme, extreme, paired[heads:], *tail) is not None:
        raise AssertionError("a six-head query accepted an invalid partition")
    result["independent_anchor_columns"] = dict(
        invalid_column=heads, valid_columns=len(paired) - 1,
        ordinary_lower_partition=float(paired["zl"][0]),
        ordinary_upper=max(estimate[1]).item(),
    )
    result["layout"] = dict(centers=BASE.itemsize, mixed_increment=MIXED.itemsize, anchor=HEADER.itemsize)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(audit(), sort_keys=True, indent=2, allow_nan=False) + "\n")
