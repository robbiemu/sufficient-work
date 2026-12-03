#!/usr/bin/env python3
"""Independently pin the natural refinement branch and its exact counts."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

from gate import FINITE_CODES, LEVELS, SHAPE, WIDTH, require, units
import numpy as np


HERE = Path(__file__).resolve().parent
BANK_RECEIPT_SHA = "cf94afbde163971d5f1f10d5e53244ce3355031d80d57ea69fab907769d16d66"
PRIOR_PIN_SHAS = {
    "mac-archived": "aa2d44ff0de7787fe42698e73651c53bba37f63ad19bca9a0c0aebdf58e79184",
    "mac-distinct": "748532a1488e4c54e24703e7b08f717cb6cb69f97b56654b1c60cfa5a6add345",
    "workspace": "af1d39f9f46ebedd36409e90bd1f1f32f117f3df54219caeee62bf659fc44cec",
}
CELLS = FINITE_CODES // WIDTH


def digest(value):
    return sha256(json.dumps(value, separators=(",", ":"), sort_keys=True).encode()).hexdigest()


def file_sha(path):
    return sha256(path.read_bytes()).hexdigest()


def load_bank():
    path = HERE / "bank.json"
    require(file_sha(path) == BANK_RECEIPT_SHA, "calibration bank receipt changed")
    receipt = json.loads(path.read_bytes())
    require(receipt["protocol_sha256"] == file_sha(HERE / "protocol.json") and
            receipt["fit_source_sha256"] == file_sha(HERE / "capture_cal.py"), "frozen calibration source changed")
    raw = bytes.fromhex(receipt["bank_f32le_hex"])
    bank = np.frombuffer(raw, dtype="<f4")
    require(len(bank) == 129 and np.all(np.isfinite(bank)) and np.all(np.diff(bank) > 0) and bank[0] > 0 and
            sha256(raw).hexdigest() == receipt["bank_sha256"], "calibration bank words changed")
    return bank, receipt["bank_sha256"]


def load_trace(trace):
    with np.load(trace, allow_pickle=False) as archive:
        values = np.ascontiguousarray(archive["activations"])
    require(values.dtype == np.float32 and values.shape == SHAPE and np.isfinite(values).all(),
            "unexpected public activation array")
    raw = values.astype("<f4", copy=False).view("<u4")
    words = ((raw + 0x7FFF + ((raw >> 16) & 1)) >> 16).astype("<u2")
    require(np.max(words & 0x7FFF) < FINITE_CODES, "nonfinite BF16 activation word")
    return values, words


def case_oracle(words, bank):
    counts = np.bincount((words & 0x7FFF).ravel(), minlength=FINITE_CODES)
    support = [(units(int(code)), int(counts[code])) for code in np.flatnonzero(counts)]
    by_cell = counts.reshape(CELLS, WIDTH)
    cells = []
    for cell in np.flatnonzero(by_cell.sum(axis=1)):
        cell = int(cell)
        start = cell * WIDTH
        values = [2 * units(code) for code in range(start, start + WIDTH)]
        populations = by_cell[cell].tolist()
        cells.append((cell, values[0], values[-1], sum(populations),
                      sum(value * n for value, n in zip(values, populations))))

    gains, bounds, ambiguous = [], [], []
    for scale in bank:
        numerator, denominator = float(scale).as_integer_ratio()
        step = (numerator << 149) // denominator
        gain = 0
        for value, population in support:
            # Evaluate the nearest-grid squared error directly in integer units.
            grid = min(LEVELS, (value + step // 2) // step) * step
            gain += population * (value**2 - (value - grid)**2)
        gains.append(gain)
        lower, upper, touched = 0, 0, set()
        for j in range(LEVELS):
            threshold = (2 * j + 1) * step
            for cell, first, last, population, mass in cells:
                if threshold <= first:
                    lower += mass - threshold * population
                    upper += mass - threshold * population
                elif threshold < last:
                    lo = max(0, mass - threshold * population)
                    hi = (last - threshold) * (mass - first * population) // (last - first)
                    lower += lo
                    upper += hi
                    if hi > lo:
                        touched.add(cell)
        bounds.append((step * lower, step * upper))
        ambiguous.append(touched)

    require(all(lo <= gain <= hi for (lo, hi), gain in zip(bounds, gains)), "exact gain excluded by an interval")
    order = sorted(range(len(gains)), key=lambda i: (-gains[i], i))
    winner, second = order[:2]
    pivot = max(range(len(bounds)), key=lambda i: (bounds[i][0], -i))
    contenders = [i for i, (_, hi) in enumerate(bounds) if (hi, -i) >= (bounds[pivot][0], -pivot)]
    refined = sorted(set.union(*(ambiguous[i] for i in contenders))) if len(contenders) > 1 else []
    require(winner in contenders and (len(contenders) == 1 or refined), "invalid independent refinement plan")
    gap = gains[winner] - gains[second]
    margin = bounds[winner][0] - max(hi for i, (_, hi) in enumerate(bounds) if i != winner)
    refined_count_words = by_cell[refined].astype("<i8", copy=False)
    return {
        "samples": words.size,
        "support": int(np.count_nonzero(counts)),
        "input_bf16_sha256": sha256(words.tobytes()).hexdigest(),
        "winner": winner,
        "winner_step": float(bank[winner]),
        "runner_up": second,
        "gain_sha256": digest(gains),
        "paired_gain_gap_mse": math.ldexp(gap, -298) / words.size,
        "worst_certificate_margin_mse": math.ldexp(margin, -298) / words.size,
        "bounds_sha256": digest(bounds),
        "contenders": contenders,
        "certified_without_reread": not refined,
        "occupied_cells": len(cells),
        "refined_cells": refined,
        "refined_samples": int(refined_count_words.sum()),
        "refined_count_words_sha256": sha256(refined_count_words.tobytes()).hexdigest(),
        "refined_gains_sha256": digest({i: gains[i] for i in contenders} if refined else {}),
        "reread_bf16_bytes": 2 * words.size if refined else 0,
    }


def freeze(trace, prior_pin):
    prior_sha = file_sha(prior_pin)
    runtime = next((name for name, expected in PRIOR_PIN_SHAS.items() if expected == prior_sha), None)
    require(runtime is not None, "the held-out stream needs a previously verified public pin")
    prior = json.loads(prior_pin.read_bytes())
    bank, bank_sha = load_bank()
    values, words = load_trace(trace)
    require(sha256(words.tobytes()).hexdigest() == prior["input_bf16_sha256"] and
            sha256(values.astype("<f4", copy=False).tobytes()).hexdigest() == prior["activation_f32le_sha256"],
            "held-out words differ from the public reference")
    half = SHAPE[0] // 2
    cases = {name: case_oracle(part, bank) for name, part in
             (("all_96", words), ("first_48", words[:half]), ("last_48", words[half:]))}
    eligible = all(case["paired_gain_gap_mse"] > 0 and 0 < case["winner"] < len(bank) - 1
                   for case in cases.values())
    return {"runtime": runtime, "prior_pin_sha256": prior_sha, "bank_sha256": bank_sha,
            "audit_source_sha256": file_sha(Path(__file__)), "cases": cases,
            "qualifies_for_cpu_replay": bool(eligible and cases["all_96"]["reread_bf16_bytes"] > 0)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace", type=Path, required=True)
    parser.add_argument("--prior-pin", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(freeze(args.trace, args.prior_pin), indent=2, sort_keys=True))
