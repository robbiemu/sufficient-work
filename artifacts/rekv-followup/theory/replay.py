#!/usr/bin/env python3
"""Paid Eq. 4 refresh versus arbitrary switches among initial Eq. 4 lists."""
from fractions import Fraction as F
import json
import os
from pathlib import Path
import sys

import numpy as np

from bounds import (A, B, C, H, P, PAGE_BYTES, WITNESS, bill, dense_interval,
                    grid, sufficient, sweep, witness_bounds)

ROOT = Path(__file__).resolve().parents[3]
os.environ["REKV_REPO"] = str(ROOT)
sys.path.insert(0, str(ROOT / "artifacts" / "kv-summary-sprint"))
from policy_replay_v2 import (Group, Header, Reader, bf16_eq4_stop, emit_bf16,
                              normalizers, score_planes)

PREFIX = 32 * P
IDS = np.arange(P)
TAILS = IDS[A:A + 4 * B].reshape(4, B)
COMMON = IDS[-C:]


def fixture(world, params):
    a, b, c, value = map(float, params)
    q = np.zeros((H, 128))
    q[np.arange(H), np.arange(H) % 4] = [8, 8, 8, 8, -8, -8]
    k = np.zeros((PREFIX + 1, 128))
    v = np.zeros_like(k)
    keys = k[:-1].reshape(P, 32, 128)
    vals = v[:-1].reshape(P, 32, 128)
    sign = np.tile([1., -1.], 16)
    keys[:A, :, :4] = a * sign[:, None]
    keys[:A, 2:, world] = 0.
    for j in range(4):
        keys[TAILS[j], :, j] = b * sign
    keys[-C:, :, :4] = c * sign[:, None]
    vals[:, :, 0] = sign
    vals[A:-C, :, 0] *= value
    for x in (q, k, v):
        assert np.array_equal(x, emit_bf16(x))
    return Group(Header.build(k, v, PREFIX), q, k, v, PREFIX)


def check_output(output, bounds, params, world):
    """Independent rational dense enclosure, including the emitted BF16 bits."""
    assert not output[:, 1:].any()
    errors = []
    for h, row in enumerate(output):
        interval = dense_interval(params, world == h % 4)
        signed = F(float(row[0])) * (1 if h < 4 else -1)
        err = max(abs(signed - z) for z in interval)
        assert err <= F(float(bounds[h])) < F(1, 20)
        errors.append(err)
    return max(errors)


def run(g, mode, step, needed):
    """No world argument. Only opened observations can alter the continuation."""
    r = Reader(g, "two" if mode == "refresh" else "fixed")
    order, _ = r.rank(initial=True)
    assert np.array_equal(order[:A], IDS[:A])
    assert np.array_equal(order[A:A+C], COMMON)
    initial = score_planes(g, IDS, normalizers(r))
    for scores in initial:
        assert min(scores[:A]) > max(scores[-C:])
        assert min(scores[-C:]) > max(scores[A:-C])
    if mode == "common":
        # Arbitrary permutation supplied before the first opening.
        order = np.r_[IDS[:A], TAILS[:, :needed].ravel(),
                      TAILS[:, needed:].ravel(), COMMON]
    for count in range(0, P + 1, step):
        result = bf16_eq4_stop(r)
        if result is not None:
            output, bound, error = result
            return r.report(output, bound, error), output
        if count == A and mode != "common":
            # The largest current guard identifies a light head.
            head = int(np.argmax(r.bounds()[2]))
            if mode == "refresh":
                order, _ = r.rank()
                assert np.array_equal(order[:B], TAILS[head % 4])
            elif mode == "switch":
                ranked = np.lexsort((IDS, -initial[head]))
                order = ranked[r.closed[ranked]]
                assert np.array_equal(order[:C], COMMON)
                assert np.array_equal(order[C:C+B], TAILS[head % 4])
        r.expand(order[:step])
        order = order[step:]
    raise AssertionError("no certified return")


def replay(params):
    needed = sufficient(params)
    assert needed is not None
    summaries = {}
    for w in range(4):
        g = fixture(w, params)
        assert g.range_failure is None and g.vscale == 1.
        # Compare every field, including centroid-error bounds, byte for byte.
        visible = {key: x.tobytes() for key, x in vars(g.header).items()}
        for name, x in (("q", g.q), ("suffix_k", g.keys[PREFIX:]),
                        ("suffix_v", g.values[PREFIX:]), ("coeff", g.coeff),
                        ("exponent", g.exponent), ("shift", g.shift)):
            visible[name] = x.tobytes()
        if w == 0:
            first = visible
        assert first == visible
        for mode, ideal in (("refresh", A + needed), ("switch", A + C + needed),
                            ("common", A + (w + 1) * needed)):
            for step in (1, 16):
                row, output = run(g, mode, step, needed)
                err = check_output(output, row["issued_per_head"], params, w)
                k = row["opened_blocks"]
                assert k == (ideal if step == 1 else grid(ideal))
                assert row["ledger"]["candidate_passes"] == 1
                assert row["traffic_bytes"] == bill(k, mode == "refresh")
                # The switch gets every other transfer for free, including
                # initial lists. The common order gets the same concession.
                charged = row["traffic_bytes"] if mode == "refresh" else k * PAGE_BYTES
                s = summaries.setdefault(f"{mode}_{step}", {
                    "opened": [], "charged_bytes": [], "max_issued": 0.,
                    "max_dense_error_upper": 0.})
                s["opened"].append(k)
                s["charged_bytes"].append(charged)
                s["max_issued"] = max(s["max_issued"], row["max_bound"])
                s["max_dense_error_upper"] = max(s["max_dense_error_upper"],
                                                  float(np.nextafter(float(err), np.inf)))
                if mode == "refresh" and step == 16:
                    s["ledger"] = row["ledger"]
                    s["state_bytes"] = row["state_bytes"]
                    s["resident_totals_bytes"] = row["resident_totals_bytes"]
                    s["spill_bytes_if_totals_reload_each_batch"] = (
                        row["spill_bytes_if_totals_reload_each_batch"])
    refresh = summaries["refresh_16"]["charged_bytes"][0]
    switched = min(summaries["switch_1"]["charged_bytes"])
    common = sum(summaries["common_1"]["charged_bytes"]) // 4
    # Optional cost of reading and writing packed 12-byte records at every
    # binary merge level, in addition to the original transfer model.
    merge = sum(24 * s * (s - 1).bit_length() for s in (P, P - A))
    assert min(switched, common) > refresh + merge
    return {"parameters": list(map(str, params)), "results": summaries,
            "raw_switch_minus_grid_refresh": switched - refresh,
            "raw_common_mean_minus_grid_refresh": common - refresh,
            "extra_merge_bytes": merge}


if __name__ == "__main__":
    witness_bounds()
    report = {"sweep": sweep(), "witness": replay(WITNESS),
              "second_witness": replay((16, 12, F(3, 2), F(1, 8)))}
    print(json.dumps(report, indent=2))
