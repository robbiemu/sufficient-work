"""Independent directed checks for partial stops and hard numerical completion."""

from decimal import Context, Decimal
from fractions import Fraction
import json

import numpy as np

from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_refinekv_rescore import Group, Header, LN2_HI, LN2_LO, PAGE
from replay_kv_refinekv_rescore import summarize_rows


MODES = ("tau01", "tau10", "fixed", "two", "four", "every")


def fixture(keys, values, q, prefill):
    reference = dense_reference_bounds(q, keys, values)
    header = Header.build(keys, values, prefill)
    group = Group(header, q, keys, values, prefill, reference)
    result, methods = {}, {}
    for mode in MODES:
        row, emitted = group.run(mode)
        methods[mode] = row
        _, directed = reference_error_bounds(emitted, reference)
        if np.any(directed > row["issued_per_head"]) or np.any(directed > .05):
            raise AssertionError("emitted vector failed exact integer/Decimal audit")
        result[mode] = {
            "opened_blocks": row["opened_blocks"],
            "raw_bf16_bytes": row["ledger"]["raw_bf16_bytes"],
            "issued_bound": row["max_bound"], "exact_reference_error_upper": float(max(directed)),
            "precision_completion": row.get("precision_completion"),
            "skipped_prefix_checks": row.get("skipped_prefix_checks"),
        }
    summary = summarize_rows([{"dense_bytes": len(keys)*4*q.shape[1], "prefill": prefill,
                               "blocks": group.npages, "position": len(keys)-1, "methods": methods,
                               "max_wide_exponent": int(group.exponent.max()),
                               "integer_decimal_candidates": group.directed_candidates}])
    for mode, row in methods.items():
        report = summary["methods"][mode]
        if mode.startswith("tau"):
            if row["one_shot"] is None and report["pre_fallback_diagnostic_groups"] != 0:
                raise AssertionError("unavailable initial threshold counted in the summary")
        else:
            for i, check in report["prefix_checks"].items():
                if i not in row["prefix_checks"] and (check["diagnostic_groups"] != 0 or check["error"] is not None):
                    raise AssertionError("unavailable checkpoint counted in the summary")
    return header, result


def audit():
    ctx = Context(prec=96)
    ln2 = ctx.ln(Decimal(2))
    if not Decimal.from_float(LN2_LO) <= ctx.next_minus(ln2) <= ctx.next_plus(ln2) <= Decimal.from_float(LN2_HI):
        raise AssertionError("wide-exponent logarithm bounds do not enclose ln(2)")
    n = PAGE * 32
    q = np.tile([2., 0., 0., 0.], (6, 1))
    values = np.zeros((n + 1, 4))
    values[:, 0] = 1.
    values[np.arange(n + 1), 1] = np.where(np.arange(n + 1) % 5, -.25, .5)
    keys = np.zeros_like(values)
    keys[:16, 0], keys[16:PAGE, 0] = 12., -12.
    _, partial = fixture(keys, values, q, n)
    if any(v["opened_blocks"] != 1 or v["precision_completion"] for v in partial.values()):
        raise AssertionError("one heterogeneous block should be sufficient")

    # The short block's means are both 1/3, which is inexact in stored FP32.
    nshort = 35
    keys = np.zeros((nshort + 1, 4))
    values = np.ones_like(keys)
    keys[32, 0] = 1.
    values[32:35, 1] = [1., 0., 0.]
    header, short = fixture(keys, values, q * 0, nshort)
    for center, radius, j in ((header.key, header.key_error, 0), (header.value, header.value_error, 1)):
        gap = abs(Fraction(1, 3) - Fraction.from_float(float(center[-1, j])))
        if gap == 0 or gap > Fraction.from_float(float(radius[-1])):
            raise AssertionError("stored radius missed the exact rational mean")
    if any(v["opened_blocks"] for v in short.values()):
        raise AssertionError("zero logits should accept the representatives")

    # In a 128-wide BF16 head these deviations give cosh(delta) rounded to
    # one, even though cosh(delta) - 1 is positive.
    tiny_query = np.zeros((6, 128))
    tiny_query[:, 0] = 1.
    tiny_keys = np.zeros((2 * PAGE + 1, 128))
    tiny_keys[:PAGE, 0] = np.tile([-2.**-26, 2.**-26], PAGE // 2)
    unit_values = np.zeros_like(tiny_keys)
    unit_values[:, 0] = 1.
    _, tiny = fixture(tiny_keys[:PAGE+1], unit_values[:PAGE+1], tiny_query, PAGE)
    if any(v["opened_blocks"] or v["precision_completion"] for v in tiny.values()):
        raise AssertionError("tiny deviations with constant values should accept every representative")

    # The zero-value first page has only the mass term, which exceeds both
    # one-shot thresholds when the second page sets the global value scale.
    scaled_values = np.zeros_like(tiny_keys)
    scaled_values[PAGE:2*PAGE, 0] = 2.**58
    _, threshold = fixture(tiny_keys, scaled_values, tiny_query, 2 * PAGE)
    for mode, result in threshold.items():
        expected_opens = int(mode in ("tau01", "tau10"))
        if result["opened_blocks"] != expected_opens or result["precision_completion"]:
            raise AssertionError("tiny mass term changed a threshold or certified stop")

    # Here exp(800) cannot be held at the shared centroid shift. If a block
    # with such a weight is reached, retain its charged read before retrying.
    nwide = 64
    keys = np.zeros((nwide + 1, 4))
    values = np.ones_like(keys)
    values[16:32, 1] = -1.
    keys[:16, 0], keys[16:PAGE, 0] = 800., -800.
    _, late = fixture(keys, values, q, nwide)
    dense = len(keys) * 4 * q.shape[1]
    if any(v["precision_completion"] is None or v["raw_bf16_bytes"] <= dense for v in late.values()):
        raise AssertionError("range failure must charge prior reads as well as dense completion")
    keys[:PAGE, 0], keys[PAGE:nwide, 0] = 800., -800.
    _, cold = fixture(keys, values, q, nwide)
    if any(v["precision_completion"] is None or v["raw_bf16_bytes"] <= dense for v in cold.values()):
        raise AssertionError("vanishing centroid must charge dense precision completion")
    keys = np.full((33, 1), 2.**44)
    _, common = fixture(keys, np.ones_like(keys), np.ones((6, 1)), 32)
    if any(v["precision_completion"] is None for v in common.values()):
        raise AssertionError("large common offset should retry every uncertified full output")
    prefix = 64 * PAGE
    keys = np.r_[np.tile([-704., 704.], prefix // 2), 0.][:, None]
    unit = np.ones((6, 1))
    _, mass = fixture(keys, np.full_like(keys, 2.**-10), unit, prefix)
    _, numerator = fixture(keys, np.ones_like(keys), unit, prefix)
    if (any(v["precision_completion"] != "aggregate exceeds binary64" for v in mass.values())
            or any(v["precision_completion"] != "aggregate value numerator exceeds binary64"
                   for v in numerator.values())):
        raise AssertionError("aggregate overflow did not charge full precision completion")
    keys = np.r_[np.tile([-704., 704.], 16), np.tile([-696., 696.], 16), 0.][:, None]
    values = np.r_[np.ones(32), np.full(32, 2.**20), 1.][:, None]
    _, diagnostic = fixture(keys, values, unit, 64)
    for mode in ("fixed", "two", "four", "every"):
        item = diagnostic[mode]
        if item["opened_blocks"] != 1 or item["precision_completion"] or not item["skipped_prefix_checks"]:
            raise AssertionError("offline diagnostic replaced an already certified partial result")
    return {"one_in_32_open": partial, "nonrepresentable_short_block_means": short,
            "tiny_deviation": tiny, "tiny_deviation_thresholds": threshold,
            "out_of_range_on_expansion": late, "out_of_range_at_initial_scoring": cold,
            "large_common_offset": common, "finite_blocks_overflow_total_mass": mass,
            "finite_blocks_overflow_total_numerator": numerator, "out_of_range_after_partial_stop": diagnostic}


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2, allow_nan=False))
