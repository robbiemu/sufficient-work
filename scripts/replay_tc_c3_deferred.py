#!/usr/bin/env python3
"""Certify the exact winner of a deferred binary32 scale bank on BF16 input.

A fixed partition stores two int64 values per BF16 magnitude-code cell.
Refinement, when needed, scans the full input again and counts exact codes
only in ambiguous cells of candidates that can still win. JSONL timings
include all of that work, plus exact-histogram timings on the same bank.
"""

from __future__ import annotations

import argparse
from bisect import bisect_left, bisect_right
import hashlib
import json
import math
from pathlib import Path
import statistics
import time
from typing import NamedTuple

import numpy as np
import torch


CODE_COUNT = 0x7F80
LOSS_EXPONENT = 298
CONTROL_STEPS = [1.5078125, 2.0]


def doubled_magnitude(code):
    """Decode 2*x in units of the smallest positive binary32 step."""
    exponent, fraction = divmod(code, 128)
    mantissa = fraction if exponent == 0 else 128 + fraction
    return mantissa << (17 + max(exponent - 1, 0))


DOUBLED = tuple(doubled_magnitude(code) for code in range(CODE_COUNT))


def integer_step(step):
    numerator, denominator = step.as_integer_ratio()
    return numerator << (150 - denominator.bit_length())


def codes_for(chunk):
    return chunk.view(torch.int16).bitwise_and(0x7FFF).to(torch.int64)


def suffix(values):
    values = list(values)
    tails = [0] * (len(values) + 1)
    for i in range(len(values) - 1, -1, -1):
        tails[i] = values[i] + tails[i + 1]
    return tails


def thresholds(step, levels):
    return range(step, 2 * levels * step, 2 * step)


def winner(gains):
    return max(range(len(gains)), key=gains.__getitem__)


def timed(device, operation):
    if device.type == "cuda":
        torch.cuda.synchronize(device)
    start = time.perf_counter()
    value = operation()
    if device.type == "cuda":
        torch.cuda.synchronize(device)
    return value, 1000 * (time.perf_counter() - start)


def ingest(summary, chunks):
    for chunk in chunks:
        summary.update(chunk)


class ExactHistogram:
    def __init__(self, device):
        self.counts = torch.zeros(CODE_COUNT, dtype=torch.int64, device=device)
        self.one = torch.ones(1, dtype=torch.int64, device=device)

    def update(self, chunk):
        codes = codes_for(chunk)
        self.counts.scatter_add_(0, codes, self.one.expand_as(codes))

    def gains(self, steps, levels):
        dense = self.counts.cpu().numpy()
        support = np.flatnonzero(dense)
        counts = dense[support].tolist()
        abscissas = [DOUBLED[code] for code in support]
        tail_n = suffix(counts)
        tail_t = suffix(x * n for x, n in zip(abscissas, counts))

        def hinge(b):
            index = bisect_left(abscissas, b)
            return tail_t[index] - b * tail_n[index]

        return [
            step * sum(hinge(b) for b in thresholds(step, levels))
            for step in steps
        ], len(counts)


class Hinge(NamedTuple):
    lower: int
    upper: int
    tail: int
    ambiguous_cell: int | None


class MomentQuery:
    def __init__(self, counts, offsets, width):
        self.cells = [cell for cell, n in enumerate(counts) if n]
        counts = [counts[cell] for cell in self.cells]
        self.width = width
        self.lower = [DOUBLED[cell * width] for cell in self.cells]
        self.upper = [DOUBLED[(cell + 1) * width - 1] for cell in self.cells]
        self.moments = []
        for cell, lower, upper, n in zip(self.cells, self.lower, self.upper, counts):
            spacing = (upper - lower) // (width - 1)
            self.moments.append(n * lower + offsets[cell] * spacing)
        self.counts = counts
        self.tail_n = suffix(counts)
        self.tail_t = suffix(self.moments)

    def tail(self, index, b):
        return self.tail_t[index] - b * self.tail_n[index]

    def hinge(self, b):
        index = bisect_right(self.upper, b)
        if index == len(self.cells):
            return Hinge(0, 0, 0, None)
        lower, upper = self.lower[index], self.upper[index]
        if b <= lower:
            exact = self.tail(index, b)
            return Hinge(exact, exact, exact, None)

        n, moment = self.counts[index], self.moments[index]
        tail = self.tail(index + 1, b)
        lo = max(moment - b * n, 0)
        # Every hinge sum is an integer, so flooring the chord preserves its bound.
        hi = (upper - b) * (moment - lower * n) // (upper - lower)
        cell = self.cells[index] if hi > lo else None
        return Hinge(tail + lo, tail + hi, tail, cell)


class CoarseMoments:
    def __init__(self, width, length, device):
        if length * (width - 1) > torch.iinfo(torch.int64).max:
            raise ValueError("declared stream length can overflow a cell sum")
        self.width = width
        self.shift = width.bit_length() - 1
        self.cell_count = CODE_COUNT // width
        self.state = torch.zeros((2, self.cell_count), dtype=torch.int64, device=device)
        self.counts, self.offsets = self.state.unbind()
        self.one = torch.ones(1, dtype=torch.int64, device=device)

    def update(self, chunk):
        codes = codes_for(chunk)
        cells = codes >> self.shift
        self.counts.scatter_add_(0, cells, self.one.expand_as(cells))
        self.offsets.scatter_add_(0, cells, codes & (self.width - 1))

    def plan(self, steps, levels):
        counts, offsets = self.state.tolist()
        query = MomentQuery(counts, offsets, self.width)
        hinges = [
            [(b, query.hinge(b)) for b in thresholds(step, levels)]
            for step in steps
        ]
        bounds = [
            (step * sum(h.lower for _, h in row), step * sum(h.upper for _, h in row))
            for step, row in zip(steps, hinges)
        ]
        pivot = max(range(len(bounds)), key=lambda i: (bounds[i][0], -i))
        pivot_key = bounds[pivot][0], -pivot
        contenders = [i for i, (_, upper) in enumerate(bounds) if (upper, -i) >= pivot_key]
        cells = sorted({
            h.ambiguous_cell
            for i in contenders
            for _, h in hinges[i]
            if h.ambiguous_cell is not None
        }) if len(contenders) > 1 else []
        return counts, hinges, bounds, contenders, cells


class CellRefinement:
    def __init__(self, coarse, cells):
        self.width, self.shift = coarse.width, coarse.shift
        self.slots = {cell: slot for slot, cell in enumerate(cells)}
        lookup = [self.slots.get(cell, -1) for cell in range(coarse.cell_count)]
        self.lookup = torch.tensor(lookup, dtype=torch.int64, device=coarse.state.device)
        self.counts = torch.zeros(
            len(cells) * self.width, dtype=torch.int64, device=self.lookup.device
        )
        self.one = coarse.one

    def update(self, chunk):
        codes = codes_for(chunk)
        slots = self.lookup[codes >> self.shift]
        selected = slots >= 0
        flat = slots[selected] * self.width + (codes[selected] & (self.width - 1))
        self.counts.scatter_add_(0, flat, self.one.expand_as(flat))

    def gains(self, steps, hinges, contenders, coarse_counts):
        counts = self.counts.tolist()
        for cell, slot in self.slots.items():
            start = slot * self.width
            if sum(counts[start:start + self.width]) != coarse_counts[cell]:
                raise AssertionError("selective pass refined a different population")

        cache = {}

        def refine(b, h):
            cell = h.ambiguous_cell
            if cell is None:
                return h.lower
            key = cell, b
            if key not in cache:
                start = self.slots[cell] * self.width
                first_code = cell * self.width
                cache[key] = sum(
                    counts[start + offset] * max(DOUBLED[first_code + offset] - b, 0)
                    for offset in range(self.width)
                )
            return h.tail + cache[key]

        return {
            i: steps[i] * sum(refine(b, h) for b, h in hinges[i])
            for i in contenders
        }


def histogram_run(chunks, steps, levels, device):
    histogram, setup_ms = timed(device, lambda: ExactHistogram(device))
    _, build_ms = timed(device, lambda: ingest(histogram, chunks))

    def query():
        gains, support = histogram.gains(steps, levels)
        return gains, support, winner(gains)

    (gains, support, result), query_ms = timed(device, query)
    return {
        "gains": gains,
        "winner": result,
        "observed_support": support,
        "accumulator_bytes": 8 * CODE_COUNT,
        "packed_sparse_count_bytes": 10 * support,
        "setup_ms": setup_ms,
        "build_ms": build_ms,
        "query_ms": query_ms,
        "total_ms": setup_ms + build_ms + query_ms,
    }


def coarse_run(chunks, steps, levels, width, length, device):
    summary, setup_ms = timed(device, lambda: CoarseMoments(width, length, device))
    _, build_ms = timed(device, lambda: ingest(summary, chunks))
    plan, query_ms = timed(device, lambda: summary.plan(steps, levels))
    counts, hinges, bounds, contenders, cells = plan
    certified = len(contenders) == 1
    result = contenders[0]
    extra, fallback_ms = {}, 0.0

    if not certified:
        if not cells:
            raise AssertionError("unresolved candidates require at least one ambiguous cell")

        def fallback():
            refinement = CellRefinement(summary, cells)
            ingest(refinement, chunks)
            gains = refinement.gains(steps, hinges, contenders, counts)
            return gains, max(contenders, key=lambda i: (gains[i], -i))

        (extra, result), fallback_ms = timed(device, fallback)

    state = summary.state.numel() * summary.state.element_size()
    lookup = 0 if certified else 8 * summary.cell_count
    refined_counts = 8 * len(cells) * width
    return {
        "bounds": bounds,
        "refined_gains": extra,
        "winner": result,
        "certified": certified,
        "contenders": len(contenders),
        "cells": summary.cell_count,
        "occupied_cells": sum(n > 0 for n in counts),
        "accumulator_bytes": state,
        "fallback_lookup_bytes": lookup,
        "fallback_count_bytes": refined_counts,
        "peak_summary_bytes": state + lookup + refined_counts,
        "refined_cells": len(cells),
        "refined_samples": sum(counts[cell] for cell in cells),
        "fallback_read_samples": 0 if certified else length,
        "fallback_read_bf16_bytes": 0 if certified else 2 * length,
        "setup_ms": setup_ms,
        "build_ms": build_ms,
        "query_ms": query_ms,
        "fallback_ms": fallback_ms,
        "total_ms": setup_ms + build_ms + query_ms + fallback_ms,
    }


def aggregate(runs, omit=()):
    return {
        key: statistics.median(run[key] for run in runs) if key.endswith("_ms") else value
        for key, value in runs[0].items()
        if key not in omit
    }


def as_mse(gain, length):
    return math.ldexp(gain, -LOSS_EXPONENT) / length


def replay(tensor, metadata, scales, levels, args):
    length, device = tensor.numel(), tensor.device
    chunks = tensor.flatten().split(args.chunk_size)
    steps = [integer_step(s) for s in scales]
    methods = [0, *args.cell_widths]
    trials = {method: [] for method in methods}
    for i in range(args.warmup + args.repeat):
        offset = i % len(methods)
        for width in methods[offset:] + methods[:offset]:
            row = (
                coarse_run(chunks, steps, levels, width, length, device) if width
                else histogram_run(chunks, steps, levels, device)
            )
            if i >= args.warmup:
                trials[width].append(row)

    reference = trials[0][0]["gains"]
    expected = trials[0][0]["winner"]
    if any(run["gains"] != reference or run["winner"] != expected for run in trials[0]):
        raise AssertionError("exact histogram results changed across repetitions")
    competitors = [i for i in range(len(steps)) if i != expected]
    gap = reference[expected] - max(reference[i] for i in competitors) if competitors else None
    for width in args.cell_widths:
        runs = trials[width]
        for row in runs:
            if row["winner"] != expected:
                raise AssertionError("coarse winner differs from exact histogram")
            if any(not lo <= exact <= hi for (lo, hi), exact in zip(row["bounds"], reference)):
                raise AssertionError("coarse interval excludes exact histogram gain")
            if any(reference[i] != gain for i, gain in row["refined_gains"].items()):
                raise AssertionError("refined gain differs from exact histogram")
        bounds = runs[0]["bounds"]
        margin = bounds[expected][0] - max(bounds[i][1] for i in competitors) if competitors else None
        yield {
            **metadata,
            "device": str(device),
            "cuda_device": torch.cuda.get_device_name(device) if tensor.is_cuda else None,
            "torch": str(torch.__version__),
            "threads": torch.get_num_threads(),
            "repeats": args.repeat,
            "warmups": args.warmup,
            "bf16_samples": length,
            "input_bf16_bytes": 2 * length,
            "chunk_count": len(chunks),
            "levels": levels,
            "bank_size": len(steps),
            "bank_sha256": hashlib.sha256(np.asarray(scales, dtype="<f4").tobytes()).hexdigest(),
            "step_range": [scales[0], scales[-1]],
            "winner_index": expected,
            "winner_step": scales[expected],
            "exact_tie_count": sum(gain == reference[expected] for gain in reference),
            "runner_up_mse_gap": as_mse(gap, length) if gap is not None else None,
            "coarse_winner_lower_minus_other_upper_mse": as_mse(margin, length) if margin is not None else None,
            "certified_by_tie_priority": runs[0]["certified"] and margin == 0,
            "cell_width_codes": width,
            "histogram": aggregate(trials[0], ("gains",)),
            "coarse": aggregate(runs, ("bounds", "refined_gains")),
        }


DISTRIBUTIONS = ("gaussian", "sparse", "heavy-tail", "wide", "near-low", "near-high", "tie", "tie-fallback")


def synthetic(distribution, count, seed):
    if distribution == "tie":
        return np.full(count, 1.5, dtype=np.float32)
    if distribution == "tie-fallback":
        result = np.zeros(count, dtype=np.float32)
        result[:count - count % 4].reshape(-1, 4)[:] = [0.75390625, 0.75390625, 1.75, 1.7578125]
        return result
    if distribution in ("near-low", "near-high"):
        result = np.zeros(count, dtype=np.float32)
        # Offsets (-1,1,1,1) and (0,0,0,2) from 0.75390625 have the
        # same first two moments in a single cell, with distinct hinges.
        quartet = [0.75, 0.7578125, 0.7578125, 0.7578125] if distribution == "near-low" else [
            0.75390625, 0.75390625, 0.75390625, 0.76171875
        ]
        result[:4], result[4:12] = quartet, 1.7578125
        end = 12 + 2 * ((count - 12) // 2)
        result[12:end:2], result[13:end:2] = 1.75, 1.7578125
        return result
    rng = np.random.default_rng(seed)
    if distribution == "sparse":
        return rng.choice([0, 0.25, -0.5, 1.5, -3], size=count, p=[0.93, 0.03, 0.02, 0.01, 0.01])
    if distribution == "wide":
        return (rng.integers(0, CODE_COUNT, size=count, dtype=np.uint32) << 16).view(np.float32)
    result = rng.standard_normal(count, dtype=np.float32)
    if distribution == "heavy-tail":
        result[::127] *= 32
    return result


def self_check():
    device = torch.device("cpu")
    patterns = [0, 1, 127, 128, 0x3E80, 0x3F00, 0x3F80, 0x3FC0,
                -0x4000, -0x3FE0, 0x407F, 0x4100, 0x7F7F]
    samples = torch.tensor(patterns, dtype=torch.int16).view(torch.bfloat16)
    x = [DOUBLED[code & 0x7FFF] // 2 for code in patterns]
    steps = [integer_step(s) for s in (2.0**-149, 0.5, 1.0, 2.0, float(np.finfo(np.float32).max))]
    for levels in (1, 7):
        exact = [
            sum(value**2 - min((value - j * step)**2 for j in range(levels + 1)) for value in x)
            for step in steps
        ]
        if histogram_run(samples.split(4), steps, levels, device)["gains"] != exact:
            raise AssertionError("nearest-grid enumeration disagrees with gain identity")
        for width in (2, 8, 32, 128):
            row = coarse_run(samples.split(4), steps, levels, width, len(samples), device)
            if row["winner"] != winner(exact) or any(
                not lo <= gain <= hi for (lo, hi), gain in zip(row["bounds"], exact)
            ):
                raise AssertionError("coarse extreme-value check failed")

    test = [
        torch.from_numpy(synthetic(name, 4096, 0)).to(torch.bfloat16)
        for name in ("near-low", "near-high")
    ]
    steps = [integer_step(s) for s in CONTROL_STEPS]
    squares = [sum(DOUBLED[code]**2 for code in codes_for(samples).tolist()) for samples in test]
    if squares[0] != squares[1]:
        raise AssertionError("near-tie pair must also have identical second moments")
    for width in (8, 32, 128):
        moments = [CoarseMoments(width, len(samples), device) for samples in test]
        for summary, samples in zip(moments, test):
            summary.update(samples)
        if not torch.equal(moments[0].state, moments[1].state):
            raise AssertionError("near-tie pair must have identical coarse summaries")
        for expected, samples in enumerate(test):
            row = coarse_run((samples,), steps, 1, width, len(samples), device)
            if row["certified"] or row["winner"] != expected:
                raise AssertionError("near-tie pair must refine to distinct exact winners")

    for name, scales, certified in (
        ("tie", [1.0, 2.0], True),
        ("tie-fallback", [1.0, CONTROL_STEPS[0]], False),
    ):
        samples = torch.from_numpy(synthetic(name, 16, 0)).to(torch.bfloat16)
        steps = [integer_step(s) for s in scales]
        chunks = samples.split(4)
        gains = histogram_run(chunks, steps, 1, device)["gains"]
        row = coarse_run(chunks, steps, 1, 8, len(samples), device)
        if gains[0] != gains[1] or row["winner"] != 0 or row["certified"] != certified:
            raise AssertionError("exact tie must select the smaller step")


def csv_int(value):
    return [int(item) for item in value.split(",")]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace", action="append", type=Path, help="NPZ with a tokens × width activations array")
    parser.add_argument("--distribution", action="append", choices=DISTRIBUTIONS)
    parser.add_argument("--samples", type=int, default=222208)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--cell-widths", type=csv_int, default=[8, 32, 128])
    parser.add_argument("--banks", type=csv_int, default=[8, 32, 128])
    parser.add_argument("--levels", type=csv_int, default=[1, 7])
    parser.add_argument("--steps", help="explicit comma-separated steps overriding the default banks")
    parser.add_argument("--step-min", type=float, default=2.0**-5)
    parser.add_argument("--step-max", type=float, default=32.0)
    parser.add_argument("--chunk-size", type=int, default=65536)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--warmup", type=int, default=1)
    parser.add_argument("--device", default="cpu", help="cpu, cuda or cuda:N")
    args = parser.parse_args()
    if min(args.samples, args.chunk_size, args.threads, args.repeat, *args.banks, *args.levels) < 1 or args.warmup < 0:
        parser.error("need positive samples, chunk size, threads, repeats, banks, levels and nonnegative warmups")
    if any(width not in (2, 4, 8, 16, 32, 64, 128) for width in args.cell_widths):
        parser.error("cell widths must be powers of two from 2 through 128")
    if len(set(args.cell_widths)) != len(args.cell_widths):
        parser.error("cell widths must be distinct")
    if not 0 < args.step_min < args.step_max:
        parser.error("expected 0 < step-min < step-max")
    if args.samples < 12 and any(name.startswith("near-") for name in args.distribution or []):
        parser.error("near-tie controls need at least twelve samples")
    if args.samples < 4 and "tie-fallback" in (args.distribution or []):
        parser.error("the fallback tie control needs at least four samples")
    device = torch.device(args.device)
    if device.type not in ("cpu", "cuda"):
        parser.error("expected a CPU or CUDA device")
    torch.set_num_threads(args.threads)

    def cases():
        for trace in args.trace or []:
            with np.load(trace, allow_pickle=False) as fixture:
                activations = fixture["activations"]
            if activations.ndim != 2:
                parser.error("trace activations must have shape [tokens, width]")
            yield {"trace": trace.name, "shape": list(activations.shape)}, activations
        distributions = args.distribution or ([] if args.trace else ["gaussian", "sparse", "heavy-tail", "wide"])
        for name in distributions:
            yield {"distribution": name, "seed": args.seed}, synthetic(name, args.samples, args.seed)

    def banks(metadata):
        distribution = metadata.get("distribution", "")
        if args.steps:
            values = [[float(value) for value in args.steps.split(",")]]
        elif distribution.startswith("near-"):
            values = [CONTROL_STEPS]
        elif distribution == "tie":
            values = [[1.0, 2.0]]
        elif distribution == "tie-fallback":
            values = [[1.0, CONTROL_STEPS[0]]]
        else:
            values = [np.geomspace(args.step_min, args.step_max, size) for size in args.banks]
        for bank in values:
            with np.errstate(over="ignore", under="ignore"):
                scales = np.asarray(bank, dtype=np.float32).astype(np.float64).tolist()
            if not all(math.isfinite(s) and s > 0 for s in scales) or sorted(set(scales)) != scales:
                parser.error("steps must remain finite, positive and strictly increasing in binary32")
            yield scales

    with torch.inference_mode():
        self_check()
        for metadata, values in cases():
            tensor = torch.from_numpy(np.ascontiguousarray(values, dtype=np.float32)).to(torch.bfloat16)
            if tensor.numel() == 0 or not torch.isfinite(tensor).all():
                parser.error("activation stream must be nonempty and finite after BF16 rounding")
            tensor = tensor.to(device)
            for scales in banks(metadata):
                for levels in args.levels:
                    for report in replay(tensor, metadata, scales, levels, args):
                        print(json.dumps(report, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
