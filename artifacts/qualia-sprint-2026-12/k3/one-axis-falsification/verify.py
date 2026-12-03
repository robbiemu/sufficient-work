#!/usr/bin/env python3
"""Test the frozen certificate with zero remainder residual and maximal mass credit."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "result.json"
SOURCE_SHA256 = "a3d560346a678e93edcd361e46d28868258f75d7e31521dfa9bcd1b31031af9a"


def main():
    data = SOURCE.read_bytes()
    if hashlib.sha256(data).hexdigest() != SOURCE_SHA256:
        raise ValueError("frozen replay JSON differs from the completed CPU audit")
    frozen = json.loads(data)
    case = next(c for c in frozen["cases"] if c["workload"] == "ruler")
    full = case["full_pages"]
    dense = case["first"]["packed_packed"]["dense_historical_bytes"]
    cold_full = case["stock_fp64"]["cold128"]
    if cold_full != case["first"]["packed_packed"]["modeled_cold128_bytes"]:
        raise ArithmeticError("frozen cold byte ledgers disagree")
    history = full * case["page_rows"] + case["historical_tail_rows"]
    if dense % history or history != case["position"]:
        raise ArithmeticError("unexpected historical byte denominator")
    page_bytes = dense // history * case["page_rows"]
    # The JSON numbers round-trip to the original binary64 endpoints.
    h_relaxed = Fraction(1, 20) * Fraction(case["norm_lower"])
    rows = []
    exact_ratios = {}
    for checkpoint in case["checkpoints"]:
        opened = checkpoint["opened_pages"]
        cold = cold_full - (full - opened) * page_bytes
        residual = list(map(Fraction, checkpoint["affine_residual_upper"]))
        denominator = list(map(Fraction, checkpoint["affine_denominator_lower"]))
        mass_lower = list(map(Fraction, checkpoint["true_remainder_mass_lower"]))
        mass_upper = list(map(Fraction, checkpoint["true_remainder_mass_upper"]))
        if any(not 0 <= lower <= upper for lower, upper in zip(mass_lower, mass_upper, strict=True)):
            raise ArithmeticError("invalid remainder mass enclosure")
        # Any valid remainder mass credit is bounded by the true mass and thus by R_upper.
        budget = [h_relaxed * (z + upper) for z, upper in zip(denominator, mass_upper, strict=True)]
        ratios = [r / b for r, b in zip(residual, budget, strict=True)]
        head = max(range(len(ratios)), key=ratios.__getitem__)
        exact_ratios[opened] = ratios[head]
        rows.append(dict(
            opened_pages=opened,
            modeled_cold_bytes=cold,
            headroom_before_dense=dense - cold,
            bottleneck_head=case["heads"][head],
            bottleneck_affine_residual_over_relaxed_budget=float(ratios[head]),
            affine_residual_upper=checkpoint["affine_residual_upper"],
            relaxed_budget_per_head=[float(b) for b in budget],
            zero_remainder_residual_can_pass=ratios[head] <= 1,
        ))

    cheaper = [row for row in rows if row["modeled_cold_bytes"] < dense]
    feasible = [row for row in rows if row["zero_remainder_residual_can_pass"]]
    easiest = min(cheaper, key=lambda row: exact_ratios[row["opened_pages"]])
    report = dict(
        source_sha256=SOURCE_SHA256,
        prompt=case["prompt"],
        layer_sha256=case["layer_sha256"],
        dense_historical_bytes=dense,
        check="exact rational A <= (M_lower / 20) * (Z_lower + R_upper) with zero remainder residual",
        byte_feasible_checkpoints=len(cheaper),
        latest_byte_feasible_checkpoint=cheaper[-1]["opened_pages"],
        easiest_byte_feasible_checkpoint=easiest["opened_pages"],
        best_below_dense_residual_budget_ratio=easiest["bottleneck_affine_residual_over_relaxed_budget"],
        first_affine_feasible_checkpoint=feasible[0]["opened_pages"],
        first_affine_feasible_modeled_bytes_over_dense=-feasible[0]["headroom_before_dense"],
        any_byte_feasible_checkpoint_accepts_zero_remainder_residual=any(
            row["zero_remainder_residual_can_pass"] for row in cheaper
        ),
        checkpoints=rows,
    )
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
