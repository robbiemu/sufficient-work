#!/usr/bin/env python3
"""Replay fixed-bank scalar calibration on finite BF16 magnitudes.

The grid is {0, ±s, ..., ±levels*s}. Midpoints go away from zero, and
equal total losses choose the smallest step. Every positive step is
binary32. The boundary sketch and deferred histogram both return exact
integer losses, in units of 2**-298. Direct scoring is vectorized in FP64
with an exact histogram fallback when the winner is too close.
"""

from __future__ import annotations

import argparse
from bisect import bisect_left
import hashlib
import json
import math
from pathlib import Path
import statistics
import time

import numpy as np
import torch


UNIVERSE = 0x7F80  # Unsigned finite BF16 codes, including zero.
BF16_UNIT_EXPONENT = 133
STEP_UNIT_EXPONENT = 149
SHIFT = STEP_UNIT_EXPONENT - BF16_UNIT_EXPONENT
LOSS_UNIT_EXPONENT = 2 * STEP_UNIT_EXPONENT


def bf16_units(code):
    """Decode a nonnegative BF16 code in units of 2**-133."""
    exponent, fraction = divmod(code, 128)
    if exponent == 0:
        return fraction
    return (128 + fraction) << (exponent - 1)


BF16_MAGNITUDES = tuple(bf16_units(code) for code in range(UNIVERSE))
MAGNITUDES = tuple(value << SHIFT for value in BF16_MAGNITUDES)


def step_units(step):
    numerator, denominator = step.as_integer_ratio()
    return numerator << (STEP_UNIT_EXPONENT - denominator.bit_length() + 1)


def cutoff(step, level):
    # 2*x >= (2*j-1)*step at the jth threshold, including midpoint ties.
    return ((2 * level - 1) * step + 1) // 2


def magnitude_codes(chunk):
    return chunk.view(torch.int16).bitwise_and(0x7FFF).to(torch.int64)


def suffix(values):
    result = [0] * (len(values) + 1)
    for i in range(len(values) - 1, -1, -1):
        result[i] = values[i] + result[i + 1]
    return result


def exact_scores(square_sum, tail_counts, tail_magnitudes, steps, regions):
    scores = []
    for step, boundaries in zip(steps, regions):
        gain = 0
        for level, region in enumerate(boundaries, 1):
            gain += 2 * (tail_magnitudes[region] << SHIFT)
            gain -= (2 * level - 1) * step * tail_counts[region]
        scores.append((square_sum << (2 * SHIFT)) - step * gain)
    return scores


def packed_bits(length, mantissa_bits):
    # A limb stores a shifted mantissa without carry. Its largest sum
    # fits signed int64 under the declared upper bound on stream length.
    max_bits = min(32, 64 - mantissa_bits - (length - 1).bit_length())
    if max_bits < 1:
        raise ValueError("stream too large for the integer accumulator layout")
    return 1 << (max_bits.bit_length() - 1)


def integer_from_limbs(limbs, group_bits):
    return sum(digit << (i * group_bits) for i, digit in enumerate(limbs))


class BoundarySummary:
    def __init__(self, steps, levels, length, device):
        cuts = [
            tuple(
                bisect_left(MAGNITUDES, cutoff(step, j))
                for j in range(1, levels + 1)
            )
            for step in steps
        ]
        distinct = sorted({c for row in cuts for c in row if c < UNIVERSE})
        self.bin_count = len(distinct) + 1
        index = {code: i for i, code in enumerate(distinct, 1)}
        index[UNIVERSE] = self.bin_count
        self.regions = [[index[code] for code in row] for row in cuts]
        self.steps = steps
        self.cuts = torch.tensor(distinct, dtype=torch.int64, device=device)
        self.mag_bits = packed_bits(length, 8)
        self.square_bits = packed_bits(length, 16)
        self.mag_limbs = 253 // self.mag_bits + 1
        self.square_limbs = 506 // self.square_bits + 1
        self.mag_offset = self.bin_count
        self.square_offset = self.bin_count * (1 + self.mag_limbs)
        self.state = torch.zeros(
            self.square_offset + self.square_limbs, dtype=torch.int64, device=device
        )
        self.ones = torch.ones(1, dtype=torch.int64, device=device)

    def update(self, chunk):
        codes = magnitude_codes(chunk)
        bins = torch.bucketize(codes, self.cuts, right=True)
        exponent = codes >> 7
        mantissa = (codes & 127) + ((exponent != 0).to(torch.int64) << 7)
        shift = (exponent - 1).clamp_min_(0)
        self.state.scatter_add_(0, bins, self.ones.expand_as(bins))
        mag_index = self.mag_offset + bins * self.mag_limbs + shift // self.mag_bits
        mag_digit = mantissa << (shift & (self.mag_bits - 1))
        self.state.scatter_add_(0, mag_index, mag_digit)
        shift *= 2
        square_index = self.square_offset + shift // self.square_bits
        square_digit = (mantissa * mantissa) << (shift & (self.square_bits - 1))
        self.state.scatter_add_(0, square_index, square_digit)

    def query(self):
        data = self.state.tolist()
        counts = data[:self.mag_offset]
        mag_sums = [
            integer_from_limbs(data[start:start + self.mag_limbs], self.mag_bits)
            for start in range(self.mag_offset, self.square_offset, self.mag_limbs)
        ]
        squares = integer_from_limbs(data[self.square_offset:], self.square_bits)
        scores = exact_scores(squares, suffix(counts), suffix(mag_sums), self.steps, self.regions)
        return scores, {
            "occupied_boundary_cells": sum(c != 0 for c in counts),
            "boundary_cells": self.bin_count,
            "magnitude_limbs": self.mag_limbs,
            "square_limbs": self.square_limbs,
            "numeric_plan_bytes": (
                8 * (self.cuts.numel() + sum(map(len, self.regions))) + 4 * len(self.steps)
            ),
        }


class CountedHistogram:
    def __init__(self, device):
        self.state = torch.zeros(UNIVERSE, dtype=torch.int64, device=device)
        self.ones = torch.ones(1, dtype=torch.int64, device=device)

    def update(self, chunk):
        codes = magnitude_codes(chunk)
        self.state.scatter_add_(0, codes, self.ones.expand_as(codes))

    def query(self, steps, levels):
        dense = self.state.cpu().numpy()
        support = np.flatnonzero(dense)
        counts = dense[support].tolist()
        values = [BF16_MAGNITUDES[i] for i in support]
        products = [value * count for value, count in zip(values, counts)]
        squares = sum(value * product for value, product in zip(values, products))
        scaled_values = [value << SHIFT for value in values]
        regions = [
            [bisect_left(scaled_values, cutoff(step, j)) for j in range(1, levels + 1)]
            for step in steps
        ]
        scores = exact_scores(squares, suffix(counts), suffix(products), steps, regions)
        return scores, {
            "observed_support": len(support),
            "packed_sparse_count_bytes": 10 * len(support),
            "max_atom_fraction": max(counts) / sum(counts),
        }


class DirectScoring:
    def __init__(self, steps, levels, block, device):
        self.steps = torch.tensor(steps, dtype=torch.float64, device=device)
        self.levels = levels
        self.block = block
        self.state = torch.zeros_like(self.steps)

    def update(self, chunk):
        x = chunk.to(torch.float64).abs_()
        for offset in range(0, self.steps.numel(), self.block):
            steps = self.steps[offset:offset + self.block, None]
            residual = x / steps
            residual.add_(0.5).floor_().clamp_max_(self.levels)
            residual.mul_(steps).sub_(x).square_()
            self.state[offset:offset + len(steps)].add_(residual.sum(dim=1))

    def query(self, length, chunk_count):
        scores = self.state.tolist()
        order = sorted(range(len(scores)), key=scores.__getitem__)
        best = order[0]
        if len(order) == 1 or scores[best] == 0:
            return scores, best, True
        # All reductions sum nonnegative FP64 losses. This margin inflates
        # their worst-case depth and the rounding in subtract/square.
        relative = 32 * 2**-53 * (length + chunk_count + 8)
        runner_up = scores[order[1]]
        decided = runner_up - scores[best] > relative * (runner_up + scores[best])
        return scores, best, decided


def timed(device, operation):
    if device.type == "cuda":
        torch.cuda.synchronize(device)
    start = time.perf_counter()
    result = operation()
    if device.type == "cuda":
        torch.cuda.synchronize(device)
    return result, (time.perf_counter() - start) * 1000


def ingest(summary, chunks):
    for chunk in chunks:
        summary.update(chunk)


def fallback(device, chunks, steps, levels):
    histogram = CountedHistogram(device)
    ingest(histogram, chunks)
    return histogram.query(steps, levels)[0]


def one_run(method, device, chunks, scales, steps, levels, block, length):
    kwargs = {}
    if method == "boundary":
        make = lambda: BoundarySummary(steps, levels, length, device)
    elif method == "histogram":
        make = lambda: CountedHistogram(device)
    else:
        make = lambda: DirectScoring(scales, levels, block, device)
    summary, setup_ms = timed(device, make)
    _, build_ms = timed(device, lambda: ingest(summary, chunks))
    fallback_ms = 0.0
    if method == "direct":
        (scores, winner, decided), query_ms = timed(
            device, lambda: summary.query(length, len(chunks))
        )
        kwargs["second_pass"] = not decided
        kwargs["largest_score_tile_bytes"] = 8 * min(block, len(scales)) * chunks[0].numel()
        if not decided:
            exact, fallback_ms = timed(device, lambda: fallback(device, chunks, steps, levels))
            winner = min(range(len(exact)), key=exact.__getitem__)
    else:
        query = summary.query if method == "boundary" else lambda: summary.query(steps, levels)
        (scores, kwargs), query_ms = timed(device, query)
        winner = min(range(len(scores)), key=scores.__getitem__)
    return {
        **kwargs,
        "winner": winner,
        "scores": scores,
        "accumulator_bytes": summary.state.numel() * summary.state.element_size(),
        "setup_ms": setup_ms,
        "build_ms": build_ms,
        "query_ms": query_ms,
        "fallback_ms": fallback_ms,
        "total_ms": setup_ms + build_ms + query_ms + fallback_ms,
    }


def rational_spot_check():
    # Includes subnormals, both signs, midpoint ties, saturation,
    # unused regions, and the largest finite BF16 value.
    patterns = [
        0, 1, 127, 128, 0x3E80, 0x3F00, 0x3F80, 0x3FC0,
        -0x4000, -0x3FE0, 0x407F, 0x4100, 0x7F7F,
    ]
    scales = [2.0**-149, 0.5, 1.0, 2.0, float(np.finfo(np.float32).max)]
    steps = [step_units(s) for s in scales]
    codewords = torch.tensor(patterns, dtype=torch.int16).view(torch.bfloat16)
    magnitudes = [MAGNITUDES[c & 0x7FFF] for c in patterns]
    for levels in (1, 7):
        reference = [
            sum(min((value - j * step)**2 for j in range(levels + 1)) for value in magnitudes)
            for step in steps
        ]
        device = torch.device("cpu")
        for method in ("boundary", "histogram"):
            run = one_run(method, device, codewords.split(4), scales, steps, levels, 4, len(patterns))
            if run["scores"] != reference:
                raise AssertionError(f"{method} failed the exact BF16 spot check")


def replay(tensor, metadata, args, scales, levels):
    length = tensor.numel()
    chunks = tensor.flatten().split(args.chunk_size)
    steps = [step_units(step) for step in scales]
    trials = {method: [] for method in ("boundary", "histogram", "direct")}
    for iteration in range(args.warmup + args.repeat):
        methods = list(trials)
        methods = methods[iteration % len(methods):] + methods[:iteration % len(methods)]
        for method in methods:
            row = one_run(
                method, tensor.device, chunks, scales, steps, levels, args.direct_block, length
            )
            if iteration >= args.warmup:
                trials[method].append(row)

    reference = trials["histogram"][0]
    exact = reference["scores"]
    expected = reference["winner"]
    report = {}
    for method, runs in trials.items():
        row = runs[0]
        for run in runs:
            if run["winner"] != expected:
                raise AssertionError(f"{method} winner differs from exact histogram")
            if method != "direct" and run["scores"] != exact:
                raise AssertionError(f"{method} losses differ from exact histogram")
        report[method] = {k: v for k, v in row.items() if k != "scores"}
        for key in row:
            if key.endswith("_ms"):
                report[method][key] = statistics.median(run[key] for run in runs)

    exact_fp = np.array([math.ldexp(score, -LOSS_UNIT_EXPONENT) / length for score in exact])
    direct_fp = np.array(trials["direct"][0]["scores"]) / length
    runner_up = sorted(range(len(exact)), key=exact.__getitem__)[1:2]
    gap = (
        math.ldexp(exact[runner_up[0]] - exact[expected], -LOSS_UNIT_EXPONENT) / length
        if runner_up else None
    )
    return {
        **metadata,
        "device": str(tensor.device),
        "cuda_device": torch.cuda.get_device_name(tensor.device) if tensor.is_cuda else None,
        "torch": str(torch.__version__),
        "threads": torch.get_num_threads(),
        "bf16_samples": length,
        "replay_resident_bf16_bytes": tensor.numel() * tensor.element_size(),
        "chunk_size": args.chunk_size,
        "chunk_count": len(chunks),
        "direct_block": args.direct_block,
        "repeats": args.repeat,
        "warmups": args.warmup,
        "levels": levels,
        "bank_size": len(steps),
        "step_range": [scales[0], scales[-1]],
        "bank_sha256": hashlib.sha256(np.asarray(scales, dtype="<f4").tobytes()).hexdigest(),
        "winner_index": expected,
        "winner_step": scales[expected],
        "winner_mse": float(exact_fp[expected]),
        "exact_tie_count": sum(score == exact[expected] for score in exact),
        "runner_up_mse_gap": gap,
        "direct_max_absolute_mse_error": float(np.max(np.abs(direct_fp - exact_fp))),
        "methods": report,
    }


def synthetic(distribution, count, seed):
    rng = np.random.default_rng(seed)
    if distribution == "tie":
        return np.full(count, 1.5, dtype=np.float32)
    if distribution == "sparse":
        return rng.choice([0, 0.25, -0.5, 1.5, -3], size=count, p=[0.93, 0.03, 0.02, 0.01, 0.01])
    if distribution == "wide":
        codes = rng.integers(0, UNIVERSE, size=count, dtype=np.uint32)
        return (codes << 16).view(np.float32)
    x = rng.standard_normal(count, dtype=np.float32)
    if distribution == "heavy-tail":
        x[::127] *= 32
    return x


def csv_numbers(value, value_type):
    return [value_type(part) for part in value.split(",")]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace", type=Path, help="NPZ with an activations array of shape [tokens, width]")
    parser.add_argument("--device", default="cpu", help="cpu, cuda, or cuda:N")
    parser.add_argument(
        "--distribution", action="append", choices=("gaussian", "sparse", "heavy-tail", "wide", "tie")
    )
    parser.add_argument("--samples", type=int, default=262144)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--banks", default="8,32,128", help="comma-separated bank sizes")
    parser.add_argument("--levels", default="1,7", help="comma-separated maximum positive codes, from 1 to 7")
    parser.add_argument("--steps", help="explicit comma-separated steps, replacing the geometric banks")
    parser.add_argument("--step-min", type=float, default=2.0**-5)
    parser.add_argument("--step-max", type=float, default=32.0)
    parser.add_argument("--chunk-size", type=int, default=65536)
    parser.add_argument("--direct-block", type=int, default=16)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--warmup", type=int, default=1)
    args = parser.parse_args()
    if min(args.samples, args.chunk_size, args.direct_block, args.threads, args.repeat) < 1 or args.warmup < 0:
        parser.error("samples, chunk size, direct block, threads, and repeat must be positive")
    levels = csv_numbers(args.levels, int)
    if any(level < 1 or level > 7 for level in levels):
        parser.error("levels must be integers from 1 to 7")
    if args.steps:
        banks = [csv_numbers(args.steps, float)]
    else:
        sizes = csv_numbers(args.banks, int)
        if min(sizes) < 1 or not (0 < args.step_min < args.step_max):
            parser.error("specify positive bank sizes and 0 < step-min < step-max")
        banks = [np.geomspace(args.step_min, args.step_max, size) for size in sizes]
    banks = [np.asarray(scales, dtype=np.float32).astype(np.float64).tolist() for scales in banks]
    for bank in banks:
        if not all(math.isfinite(step) and step > 0 for step in bank) or sorted(set(bank)) != bank:
            parser.error("steps must remain positive, finite, and strictly increasing in binary32")

    device = torch.device(args.device)
    if device.type not in ("cpu", "cuda"):
        parser.error("expected a CPU or CUDA device")
    torch.set_num_threads(args.threads)
    rational_spot_check()
    if args.trace:
        with np.load(args.trace, allow_pickle=False) as fixture:
            activations = fixture["activations"]
        if activations.ndim != 2:
            parser.error("trace activations must have shape [tokens, width]")
        cases = [({"trace": args.trace.name, "shape": list(activations.shape)}, activations)]
    else:
        cases = [
            ({"distribution": distribution, "seed": args.seed}, synthetic(distribution, args.samples, args.seed))
            for distribution in args.distribution or ["gaussian", "sparse", "heavy-tail"]
        ]

    with torch.inference_mode():
        for metadata, source in cases:
            tensor = torch.from_numpy(np.ascontiguousarray(source, dtype=np.float32)).to(torch.bfloat16)
            if tensor.numel() == 0 or not torch.isfinite(tensor).all():
                parser.error("the BF16 activation stream must be nonempty and finite")
            tensor = tensor.to(device)
            for level in levels:
                for bank in banks:
                    print(json.dumps(replay(tensor, metadata, args, bank, level), sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
