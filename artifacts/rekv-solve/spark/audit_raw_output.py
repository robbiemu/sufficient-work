#!/usr/bin/env python3
"""Audit BF16 output words without importing or running the proxy reader."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from kv_cert_intervals import down, exp_bounds, norm_bounds, positive_sum_bounds, scores_shifted_exact, sum_bounds, up


def read_bf16(words):
    if words.dtype != np.uint16:
        raise ValueError("BF16 words must be stored as uint16")
    wide = (words.astype(np.uint32) << 16).view(np.float32).astype(np.float64)
    if not np.isfinite(wide).all():
        raise ValueError("non-finite BF16 words")
    return wide


def reference(q, k, v):
    sl, su = scores_shifted_exact(q, k)
    lower, upper = exp_bounds(sl, su)
    z_lower = positive_sum_bounds(lower)[0]
    v_lower = norm_bounds(v)[0].max()
    return v, lower, upper, z_lower, v_lower


def error_upper(dense, y):
    v, lower, upper, z_lower, v_lower = dense
    if v_lower == 0:
        if np.any(y):
            raise ValueError("nonzero result for zero values")
        return np.zeros(len(y))
    result = []
    for h in range(len(y)):
        value_lower, value_upper = down(v - y[h]), up(v - y[h])
        w_low = np.where(value_lower < 0., upper[h, :, None], lower[h, :, None])
        w_high = np.where(value_upper < 0., lower[h, :, None], upper[h, :, None])
        num_lower = sum_bounds(down(w_low * value_lower).T)[0]
        num_upper = sum_bounds(up(w_high * value_upper).T)[1]
        radius = norm_bounds(np.maximum(np.abs(num_lower), np.abs(num_upper)))[1]
        result.append(up(up(radius / z_lower[h]) / v_lower))
    return np.asarray(result)


def audit(path, raw_path, receipt_row, target):
    digest = sha256(path.read_bytes()).hexdigest()
    if receipt_row and digest != receipt_row["input_sha256"]:
        raise ValueError(f"{path.name}: receipt input hash differs")
    with np.load(path, allow_pickle=False) as source:
        q, k, v = [read_bf16(source[name]) for name in ("q", "k", "v")]
    dense = reference(q, k, v)
    arms = {}
    raw_words = {}
    suffix = "_output_bf16"
    with np.load(raw_path, allow_pickle=False) as tape:
        for key in tape.files:
            if not key.endswith(suffix):
                continue
            name = key.removesuffix(suffix)
            words = tape[key]
            y = read_bf16(words)
            if y.shape != q.shape:
                raise ValueError(f"{path.name}: wrong {name} output shape")
            exact = error_upper(dense, y)
            pressure_name = name + "_pressure"
            pressure = tape[pressure_name] if pressure_name in tape else None
            if pressure is not None and (pressure.shape != exact.shape or not np.isfinite(pressure).all()):
                raise ValueError(f"{path.name}: malformed pressure for {name}")
            picks = tape[name + "_selected_tiles"]
            picks = picks[picks >= 0].tolist()
            if receipt_row:
                arm = receipt_row["validation"][name]
                if not np.allclose(exact, arm["directed_dense_normalized_l2_upper"], rtol=0., atol=1.0e-12):
                    raise ValueError(f"{path.name}: derived error and receipt differ for {name}")
                if not np.array_equal(pressure, arm["prototype_pressure"]) or picks != arm["selected_tiles"]:
                    raise ValueError(f"{path.name}: tape and receipt state differ for {name}")
            if pressure is not None and np.any((pressure <= target) & (exact > target)):
                raise ValueError(f"{path.name}: a passing device diagnostic exceeded the exact cap")
            arms[name] = {
                "directed_dense_normalized_l2_upper": exact.tolist(),
                "directed_dense_pass": bool(np.all(exact <= target)),
                "selected_tiles": picks,
                "output_word_sha256_le_u16": sha256(words.astype("<u2").tobytes()).hexdigest(),
            }
            raw_words[name] = words
    if not arms or (receipt_row and set(arms) != set(receipt_row["validation"])):
        raise ValueError(f"{path.name}: mismatched audited and receipt arms")
    equal = False
    if {"adaptive_operator", "fixed_mass"} <= set(raw_words):
        equal = np.array_equal(raw_words["adaptive_operator"], raw_words["fixed_mass"])
    return {
        "input": path.name,
        "input_sha256": digest,
        "raw_sha256": sha256(raw_path.read_bytes()).hexdigest(),
        "adaptive_and_fixed_output_word_equal": equal,
        "arms": arms,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("raw_dir", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--receipt", type=Path)
    args = parser.parse_args()
    receipt = json.loads(args.receipt.read_text()) if args.receipt else {}
    rows = {row["file"]: row for row in receipt.get("rows", [])}
    target = receipt.get("per_head_normalized_l2_target", .05)
    inputs = sorted(args.inputs.glob("*.npz")) if args.inputs.is_dir() else [args.inputs]
    if not inputs or (rows and set(rows) != {path.name for path in inputs}):
        raise ValueError("selected inputs do not match receipt")
    checks = []
    for path in inputs:
        raw_path = args.raw_dir / (path.stem + ".raw.npz")
        checks.append(audit(path, raw_path, rows.get(path.name), target))
        print(path.name, {arm: round(max(result["directed_dense_normalized_l2_upper"]), 8)
                          for arm, result in checks[-1]["arms"].items()}, flush=True)
    output = {"target": target, "rows": checks}
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
