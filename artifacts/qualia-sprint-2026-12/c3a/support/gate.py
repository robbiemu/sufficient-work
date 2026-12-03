#!/usr/bin/env python3
"""Pin and independently verify the packed C3a prose comparison."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np


ARCHIVED_BF16 = "ed817262ab85c5d70b931b007a8941f773a119c991a7a953f9aa48f86002d3be"
DOCUMENT_SHA = "1aa585b5859261c3e778dcab0ef47e77f749de19fef22bc629f0819b714631cc"
WINDOW_SHA = "0dae20d2a9e41be23325e2fa17d58205a9e39e37493a8b7be26a400f7c067432"
BANK_SHA = "def62424b1e4def19ded2d82d208edf438bbf92d367f530af8a4dc87e1b9c8a7"
ARCHIVED_GAINS_SHA = "db5cc8b47172418f34847d47caace3d4a57e46e7ba9bc9439bb1b0d9d3ae129d"
SHAPE, WIDTH, LEVELS, FINITE_CODES = (1152, 4864), 16, 7, 0x7F80


def require(condition, message):
    if not condition:
        raise ValueError(message)


def units(code):
    """BF16 magnitude in units of 2**-149."""
    exponent, fraction = divmod(code, 128)
    return (128 + fraction) << (exponent + 15) if exponent else fraction << 16


def inspect(trace):
    with np.load(trace, allow_pickle=False) as fixture:
        values = fixture["activations"]
    require(values.dtype == np.float32 and values.shape == SHAPE and np.isfinite(values).all(),
            "expected finite float32 layer-12 activation rows")

    # Convert raw FP32 words without PyTorch, including signs and tie-to-even.
    f32 = np.asarray(values, dtype="<f4", order="C")
    words = f32.view("<u4")
    bf16 = ((words + 0x7FFF + ((words >> 16) & 1)) >> 16).astype("<u2")
    counts = np.bincount((bf16 & 0x7FFF).ravel(), minlength=FINITE_CODES).tolist()
    require(len(counts) == FINITE_CODES, "BF16 conversion yielded a nonfinite word")
    digest = sha256(bf16.tobytes()).hexdigest()
    bank = np.geomspace(2.0**-5, 32.0, 32).astype("<f4")
    require(sha256(bank.tobytes()).hexdigest() == BANK_SHA, "unexpected binary32 scale bank")

    terms = [(units(code), count) for code, count in enumerate(counts) if count]
    cells = []
    for start in range(0, FINITE_CODES, WIDTH):
        cell_counts = counts[start:start + WIDTH]
        population = sum(cell_counts)
        if population:
            first, last = 2 * units(start), 2 * units(start + WIDTH - 1)
            moment = sum(2 * units(start + offset) * count for offset, count in enumerate(cell_counts))
            cells.append((first, last, population, moment))

    gains, bounds = [], []
    for scale in bank:
        numerator, denominator = float(scale).as_integer_ratio()
        step = (numerator << 149) // denominator
        gain = 0
        for value, count in terms:
            nearest = min(LEVELS, (2 * value + step) // (2 * step)) * step
            gain += count * nearest * (2 * value - nearest)
        lower = upper = 0
        for level in range(LEVELS):
            threshold = (2 * level + 1) * step
            for first, last, population, moment in cells:
                if threshold <= first:
                    lower += moment - threshold * population
                    upper += moment - threshold * population
                elif threshold < last:
                    lower += max(0, moment - threshold * population)
                    upper += (last - threshold) * (moment - first * population) // (last - first)
        gains.append(gain)
        bounds.append((step * lower, step * upper))

    require(all(lo <= gain <= hi for gain, (lo, hi) in zip(gains, bounds)),
            "a coarse interval excludes the exact nearest-grid gain")
    order = sorted(range(len(bank)), key=lambda i: (-gains[i], i))
    winner, runner_up = order[:2]
    gap = gains[winner] - gains[runner_up]
    margin = bounds[winner][0] - max(bounds[i][1] for i in order[1:])
    require(winner == 5 and gap > 0 and margin > 0, "scale 5 must win strictly with zero reread")
    gain_digest = sha256(json.dumps(gains, separators=(",", ":")).encode()).hexdigest()
    if digest == ARCHIVED_BF16:
        require(gain_digest == ARCHIVED_GAINS_SHA, "archive exact-gains digest changed")
    return {
        "capture": "archived-realization" if digest == ARCHIVED_BF16 else "distinct-realization",
        "activation_f32le_sha256": sha256(f32.tobytes()).hexdigest(),
        "input_bf16_sha256": digest,
        "bank_sha256": BANK_SHA,
        "gain_sha256": gain_digest,
        "samples": f32.size,
        "support": len(terms),
        "occupied_cells": len(cells),
        "winner": winner,
        "winner_step": float(bank[winner]),
        "runner_up": runner_up,
        "gain_gap_integer": str(gap),
        "certificate_margin_integer": str(margin),
        "gain_gap_mse": math.ldexp(gap, -298) / f32.size,
        "certificate_margin_mse": math.ldexp(margin, -298) / f32.size,
        "accumulator_bytes": {"histogram": 8 * FINITE_CODES, "stock": 16 * FINITE_CODES // WIDTH,
                              "packed": 8 * FINITE_CODES // WIDTH},
        "reread_bf16_bytes": 0,
    }


def read_json(path):
    return json.loads(path.read_text())


def freeze(trace, capture_path, repeat_capture):
    result = inspect(trace)
    capture = read_json(capture_path)
    require(capture["document_identities_sha256"] == DOCUMENT_SHA and
            capture["token_windows_i64le_sha256"] == WINDOW_SHA, "public document or token-window identity changed")
    for key in ("capture", "activation_f32le_sha256", "input_bf16_sha256"):
        require(capture[key] == result[key], f"reconstruction receipt disagrees on {key}")

    if repeat_capture is None:
        require(result["input_bf16_sha256"] == ARCHIVED_BF16, "archived BF16 digest mismatch")
    else:
        require(result["input_bf16_sha256"] != ARCHIVED_BF16, "this run reproduces the archive")
        repeated = read_json(repeat_capture)
        require({k: v for k, v in repeated.items() if k != "elapsed_seconds"} ==
                {k: v for k, v in capture.items() if k != "elapsed_seconds"},
                "two clean captures did not agree on the realized operand and runtime")
    return result


def verify(trace, pin, report, device):
    expected = inspect(trace)
    require(read_json(pin) == expected, "operand or certificate differs from the frozen receipt")
    raw = report.read_bytes()
    rows = [json.loads(line) for line in raw.splitlines()]
    require([row["summary"] for row in rows] == ["stock", "packed"], "missing matched arms")
    stock, packed = rows
    require(stock["histogram"] == packed["histogram"], "arms did not share the exact histogram")
    samples = expected["samples"]
    for row in rows:
        required = {
            "device": device, "repeats": 13, "warmups": 3, "cell_width_codes": WIDTH,
            "levels": LEVELS, "bank_size": 32, "bank_sha256": BANK_SHA,
            "shape": list(SHAPE), "bf16_samples": samples, "input_bf16_bytes": 2 * samples,
            "input_bf16_sha256": expected["input_bf16_sha256"], "trace": trace.name,
            "winner_index": expected["winner"], "winner_step": expected["winner_step"], "exact_tie_count": 1,
            "runner_up_mse_gap": expected["gain_gap_mse"],
            "coarse_winner_lower_minus_other_upper_mse": expected["certificate_margin_mse"],
        }
        for key, value in required.items():
            require(row[key] == value, f"{row['summary']} disagrees on {key}")
        histogram, coarse = row["histogram"], row["coarse"]
        require(histogram["winner"] == coarse["winner"] == expected["winner"], "wrong exact or coarse winner")
        require(histogram["observed_support"] == expected["support"], "wrong exact support")
        require(histogram["accumulator_bytes"] == expected["accumulator_bytes"]["histogram"],
                "wrong histogram size")
        require(coarse["cells"] == FINITE_CODES // WIDTH and coarse["occupied_cells"] == expected["occupied_cells"],
                "wrong width-16 cell population")
        require(coarse["certified"] and coarse["contenders"] == 1, "certificate refused or changed the winner")
        for key in ("refined_cells", "refined_samples", "fallback_read_bf16_bytes", "fallback_read_samples",
                    "fallback_count_bytes", "fallback_lookup_bytes", "fallback_ms"):
            require(coarse[key] == 0, f"unexpected {key}")
        size = expected["accumulator_bytes"][row["summary"]]
        require(coarse["accumulator_bytes"] == coarse["peak_summary_bytes"] == size, "wrong summary size")
        require(all(math.isfinite(v) and v >= 0 for phase in (histogram, coarse)
                    for k, v in phase.items() if k.endswith("_ms")), "invalid timing")

    require(packed["packing_radix"] == 1 << (samples * (WIDTH - 1)).bit_length(), "packing radix changed")
    require(stock["backend"] == "torch", "unexpected stock backend")
    if device.startswith("cuda"):
        require(packed["backend"] == "triton" and packed["triton"] and packed["cuda_device"] == stock["cuda_device"],
                "missing matched Triton and CUDA device receipt")
    else:
        require(packed["backend"] == "torch" and packed["cuda_device"] is None, "unexpected CPU backend")
    phases = {"histogram": stock["histogram"], "stock": stock["coarse"], "packed": packed["coarse"]}
    return {
        **expected, "report_sha256": sha256(raw).hexdigest(), "pin_sha256": sha256(pin.read_bytes()).hexdigest(),
        "device": device, "gpu": packed["cuda_device"], "triton": packed["triton"], "torch": packed["torch"],
        "p50_ms": {name: {key: phase[key] for key in ("setup_ms", "build_ms", "query_ms", "total_ms")}
                   for name, phase in phases.items()},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subcommands = parser.add_subparsers(dest="command", required=True)
    preflight = subcommands.add_parser("freeze")
    preflight.add_argument("trace", type=Path)
    preflight.add_argument("capture", type=Path)
    preflight.add_argument("--repeat-capture", type=Path, help="explicit distinct-runtime path with two clean receipts")
    finished = subcommands.add_parser("verify")
    finished.add_argument("trace", type=Path)
    finished.add_argument("pin", type=Path)
    finished.add_argument("report", type=Path)
    finished.add_argument("--device", choices=("cpu", "cuda:0"), required=True)
    args = parser.parse_args()
    if args.command == "freeze":
        require(args.repeat_capture is None or args.capture.resolve() != args.repeat_capture.resolve(),
                "distinct-runtime path requires separate capture receipts")
        result = freeze(args.trace, args.capture, args.repeat_capture)
    else:
        result = verify(args.trace, args.pin, args.report, args.device)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
