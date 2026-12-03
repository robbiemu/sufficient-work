#!/usr/bin/env python3
"""Test whether the frozen certificate can pass with zero remainder residual."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "result.json"
SOURCE_SHA256 = "291d52528a6b09b296e6f5cc5ac786eeee35ff52e2ed94246a5725569fe07e5a"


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
    # The exact unrounded 5% product gives the tested stopping rule extra room.
    h_relaxed = Fraction(1, 20) * Fraction(case["norm_lower"])
    rows = []
    for checkpoint in case["checkpoints"]:
        opened = checkpoint["opened_pages"]
        cold = cold_full - (full - opened) * page_bytes
        residual = list(map(Fraction, checkpoint["affine_residual_upper"]))
        budget = [h_relaxed * Fraction(z) for z in checkpoint["affine_denominator_lower"]]
        ratios = [r / b for r, b in zip(residual, budget, strict=True)]
        head = max(range(len(ratios)), key=ratios.__getitem__)
        rows.append(dict(
            opened_pages=opened,
            modeled_cold_bytes=cold,
            headroom_before_dense=dense - cold,
            bottleneck_head=case["heads"][head],
            bottleneck_affine_residual_over_relaxed_budget=float(ratios[head]),
            affine_residual_upper=checkpoint["affine_residual_upper"],
            relaxed_budget_per_head=[float(b) for b in budget],
            zero_remainder_residual_can_pass=all(r <= b for r, b in zip(residual, budget, strict=True)),
        ))

    cheaper = [row for row in rows if row["modeled_cold_bytes"] < dense]
    feasible = [row for row in rows if row["zero_remainder_residual_can_pass"]]
    report = dict(
        source_sha256=SOURCE_SHA256,
        prompt=case["prompt"],
        layer_sha256=case["layer_sha256"],
        dense_historical_bytes=dense,
        check="exact rational comparison against 0.05 times stored M_lower times stored Z_lower",
        byte_feasible_checkpoints=len(cheaper),
        latest_byte_feasible_checkpoint=cheaper[-1]["opened_pages"],
        easiest_byte_feasible_checkpoint=min(
            cheaper, key=lambda row: row["bottleneck_affine_residual_over_relaxed_budget"],
        )["opened_pages"],
        first_affine_feasible_checkpoint=feasible[0]["opened_pages"],
        any_byte_feasible_checkpoint_accepts_zero_remainder_residual=any(
            row["zero_remainder_residual_can_pass"] for row in cheaper
        ),
        checkpoints=rows,
    )
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
