#!/usr/bin/env python3
"""Compare full and reduced exact queries on the same deferred C3a histogram."""

import argparse
from bisect import bisect_left
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
import platform
import sys

import numpy as np
import torch

import replay as histogram


stock, striped, receipts = histogram.stock, histogram.striped, histogram.receipts
triton = histogram.triton
CODE_COUNT, BLOCK = histogram.CODE_COUNT, histogram.BLOCK
EXPONENT_WIDTH = 128
THREADS, WARMUPS, REPEATS = 1, 5, 20
ARMS = ("exact_one_row", "hinge_one_row", "exact_eight_rows", "hinge_eight_rows", "striped_moments")
PHASES = ("setup_ms", "build_ms", "query_ms", "fallback_ms", "total_ms")
QUALIA_PIN_SHA = "af1d39f9f46ebedd36409e90bd1f1f32f117f3df54219caeee62bf659fc44cec"
MAC_PIN_SHAS = (
    "aa2d44ff0de7787fe42698e73651c53bba37f63ad19bca9a0c0aebdf58e79184",
    "748532a1488e4c54e24703e7b08f717cb6cb69f97b56654b1c60cfa5a6add345",
)
PINNED_SOURCES = {
    "exact_histogram": (histogram, "d262c169f2e86f576796f69ad36a90e61b845291cce180e352a147f9f545f4ec"),
    "striped": (striped, "ba854e760d5fd1983d9c1fddb29f959d161d6535eb97a656f09778fdbacad9f4"),
    "striped_verifier": (receipts, "431db62171a8b93c12acc1bfb83099c9654537bef34a8b16f0dae2019cbbffc8"),
    "stock": (stock, receipts.STOCK_SHA),
    "packed": (striped.packed, receipts.PACKED_SHA),
    "public_gate": (receipts.public_gate, receipts.PUBLIC_GATE_SHA),
}


if triton is not None:
    import triton.language as tl

    @triton.jit
    def reduce_hinge_cells(counts, cuts, moments, width: tl.constexpr):
        cell = tl.program_id(0)
        first = tl.load(cuts + cell)
        limit = tl.load(cuts + cell + 1)
        code = first + tl.arange(0, width)
        population = tl.load(counts + code, mask=code < limit, other=0).to(tl.int64)
        significand = (code & (width - 1)) + tl.where(first < width, 0, width)
        tl.store(moments + 2 * cell, tl.sum(population, axis=0))
        tl.store(moments + 2 * cell + 1, tl.sum(population * significand.to(tl.int64), axis=0))


def checksum(path):
    return sha256(path.read_bytes()).hexdigest()


def source_digests():
    digests = {}
    for name, (module, expected) in PINNED_SOURCES.items():
        digests[name] = checksum(Path(module.__file__))
        receipts.require(digests[name] == expected, f"pinned {name} source changed")
    here = Path(__file__).resolve()
    return {**digests, "runner": checksum(here), "verifier": checksum(here.with_name("verify_hinge.py"))}


def check_pin(pin_path, trace, device):
    eligible = (QUALIA_PIN_SHA, *MAC_PIN_SHAS) if device == "cpu" else (QUALIA_PIN_SHA,)
    receipts.require(checksum(pin_path) in eligible, "expected a frozen public pin for this device")
    return receipts.check_input(pin_path, trace, device)


def gains_digest(gains):
    return sha256(json.dumps(gains, separators=(",", ":")).encode()).hexdigest()


def array_digest(array, dtype="<i8"):
    return sha256(np.asarray(array, dtype=dtype, order="C").tobytes()).hexdigest()


@dataclass(frozen=True)
class HingeLayout:
    cuts: tuple[int, ...]
    hinges: tuple[tuple[tuple[int, int], ...], ...]

    @classmethod
    def build(cls, steps, levels):
        thresholds = [stock.thresholds(step, levels) for step in steps]
        code_at = {b: bisect_left(stock.DOUBLED, b) for row in thresholds for b in row}
        cuts = tuple(sorted(set(range(0, CODE_COUNT + 1, EXPONENT_WIDTH)).union(code_at.values())))
        suffix_index = {code: i for i, code in enumerate(cuts)}
        hinges = tuple(tuple((b, suffix_index[code_at[b]]) for b in row) for row in thresholds)
        return cls(cuts, hinges)

    def gains(self, moments, steps):
        population, significands = zip(*moments.tolist())
        # Convert the small device integers to arbitrary precision before shifting.
        mass = (value << (17 + max(first // EXPONENT_WIDTH - 1, 0))
                for first, value in zip(self.cuts, significands))
        tail_pop, tail_mass = stock.suffix(population), stock.suffix(mass)
        return [step * sum(tail_mass[i] - b * tail_pop[i] for b, i in row)
                for step, row in zip(steps, self.hinges)]


def read_cells(counts, layout):
    if counts.is_cuda:
        cuts = torch.tensor(layout.cuts, dtype=torch.int32, device=counts.device)
        cells = torch.empty((len(layout.cuts) - 1, 2), dtype=torch.int64, device=counts.device)
        reduce_hinge_cells[(len(layout.cuts) - 1,)](counts, cuts, cells, EXPONENT_WIDTH)
        return cells.cpu().numpy()
    values = counts.numpy().astype(np.int64)
    code = np.arange(CODE_COUNT, dtype=np.int64)
    significand = (code % EXPONENT_WIDTH) + EXPONENT_WIDTH * (code >= EXPONENT_WIDTH)
    starts = np.asarray(layout.cuts[:-1])
    return np.column_stack((np.add.reduceat(values, starts), np.add.reduceat(values * significand, starts)))


def reference_states(words, chunk_lengths, cuts):
    """Use NumPy populations and literal BF16 bit fields for the parity check."""
    codes = words.astype(np.uint16, copy=False) & 0x7FFF
    receipts.require(codes.ndim == 1 and bool(np.all(codes < CODE_COUNT)), "expected finite BF16 words")
    planes = np.zeros(8 * CODE_COUNT, dtype=np.int64)
    start = 0
    for length in chunk_lengths:
        stop = start + length
        stripe = (np.arange(length) // BLOCK) % 8
        planes += np.bincount(stripe * CODE_COUNT + codes[start:stop], minlength=planes.size)
        start = stop
    receipts.require(start == len(codes), "chunks do not cover the input words")
    planes = planes.reshape(8, CODE_COUNT)
    counts = planes.sum(axis=0)
    expected = []
    for start, stop in zip(cuts, cuts[1:]):
        receipts.require(start // 128 == (stop - 1) // 128, "a cell crosses a BF16 exponent")
        population, weight = 0, 0
        for code in range(start, stop):
            exponent, fraction = divmod(code, 128)
            count = int(counts[code])
            population += count
            weight += count * (128 + fraction if exponent else fraction)
        expected.append((population, weight))
    return planes, counts, np.asarray(expected, dtype=np.int64)


def state_digests(planes, counts, cells):
    return {"stripe_counts_i64le_sha256": array_digest(planes), "counts_i64le_sha256": array_digest(counts),
            "cells_i64le_sha256": array_digest(cells), "occupied_cells": int(np.count_nonzero(cells[:, 0]))}


def audit_case(chunks, words, layout, steps, expected_gains):
    planes, counts, cells = reference_states(words, [chunk.numel() for chunk in chunks], layout.cuts)
    for rows in (1, 8):
        summary = histogram.ExactHistogram(chunks[0].device, rows, len(words))
        stock.ingest(summary, chunks)
        np.testing.assert_array_equal(summary.planes.cpu().numpy(), counts[None] if rows == 1 else planes)
        summary.merge()
        np.testing.assert_array_equal(summary.counts.cpu().numpy(), counts)
        actual_cells = read_cells(summary.counts, layout)
        np.testing.assert_array_equal(actual_cells, cells)
        receipts.require(gains_digest(layout.gains(actual_cells, steps)) == expected_gains, "reduced gains changed")
    return state_digests(planes, counts, cells)


def controls(device):
    tie = np.full(1025, 0x3FC0, dtype=np.uint16)
    tie[::2] |= 0x8000
    words = {**receipts.sentinel_words(), "tie": tie.view(np.int16)}
    result = {}
    for name, raw in words.items():
        scales = (1.0, 2.0) if name == "tie" else (2.0**-149, 0.5, 1.0, 2.0, float(np.finfo(np.float32).max))
        levels = 1 if name == "tie" else 7
        steps = [stock.integer_step(scale) for scale in scales]
        tensor = torch.from_numpy(raw).view(torch.bfloat16).to(device)
        magnitudes = [receipts.public_gate.units(code) for code in (raw.view(np.uint16) & 0x7FFF).tolist()]
        # Direct nearest-grid enumeration is independent of the hinge identity.
        gains = [sum(x * x - min((x - j * step)**2 for j in range(levels + 1)) for x in magnitudes)
                 for step in steps]
        if name == "tie":
            receipts.require(gains[0] == gains[1] and stock.winner(gains) == 0, "tie priority control changed")
        digest = gains_digest(gains)
        layout = HingeLayout.build(steps, levels)
        result[name] = {**audit_case(tensor.split(2177), raw.view(np.uint16), layout, steps, digest),
                        "gain_sha256": digest, "winner": stock.winner(gains), "samples": len(raw)}
    return result


def timing_arm(arm, chunks, steps, levels, length, device):
    if arm == "striped_moments":
        return striped.coarse_run(chunks, steps, levels, length, device, striped.StripedMoments)
    rows = 8 if arm.endswith("eight_rows") else 1
    summary, setup_ms = stock.timed(device, lambda: histogram.ExactHistogram(device, rows, length))
    _, build_ms = stock.timed(device, lambda: stock.ingest(summary, chunks))

    def score():
        if arm.startswith("hinge_"):
            summary.merge()
            layout = HingeLayout.build(steps, levels)
            gains = layout.gains(read_cells(summary.counts, layout), steps)
        else:
            gains, _ = summary.gains(steps, levels)
        return gains, stock.winner(gains)

    (gains, winner), query_ms = stock.timed(device, score)
    return {"gains": gains, "winner": winner, "setup_ms": setup_ms, "build_ms": build_ms,
            "query_ms": query_ms, "fallback_ms": 0.0, "total_ms": setup_ms + build_ms + query_ms}


def checked_decision(results, pin):
    for arm in ARMS[:-1]:
        result = results[arm]
        receipts.require(result["winner"] == pin["winner"] and gains_digest(result["gains"]) == pin["gain_sha256"],
                         f"{arm} changed a pinned exact gain or winner")
    gains = results["exact_one_row"]["gains"]
    result = results["striped_moments"]
    winner = result["winner"]
    bounds = result["bounds"]
    margin = bounds[winner][0] - max(upper for i, (_, upper) in enumerate(bounds) if i != winner)
    receipts.require(winner == pin["winner"] and result["certified"] and result["contenders"] == 1 and
                     all(result[key] == 0 for key in receipts.FALLBACK_FIELDS) and
                     len(bounds) == len(gains) and all(lo <= g <= hi for g, (lo, hi) in zip(gains, bounds)) and
                     margin == int(pin["certificate_margin_integer"]), "striped certificate changed")
    return {"winner": winner, "gain_sha256": gains_digest(gains), "striped_certificate_margin_integer": str(margin),
            "reread_bf16_bytes": result["fallback_read_bf16_bytes"]}


def arm_order(round_index):
    offset = round_index % len(ARMS)
    return ARMS[offset:] + ARMS[:offset]


def layout_receipt(cuts):
    cells = len(cuts) - 1
    return {"cells": cells, "cuts_i32le_sha256": array_digest(cuts, "<i4"),
            "cut_upload_bytes": 4 * len(cuts), "moment_download_bytes": 16 * cells}


def device_ledger(layout):
    result = {}
    for arm in ARMS[:-1]:
        rows = 8 if arm.endswith("eight_rows") else 1
        histogram_bytes = 4 * CODE_COUNT * (9 if rows == 8 else 1)
        reduced = arm.startswith("hinge_")
        upload = layout["cut_upload_bytes"] if reduced else 0
        download = layout["moment_download_bytes"] if reduced else 4 * CODE_COUNT
        result[arm] = {"accumulator_bytes": histogram_bytes, "auxiliary_scalar_bytes": 0,
                       "query_staging_bytes": upload + download if reduced else 0,
                       "query_host_to_device_bytes": upload, "query_device_to_host_bytes": download}
    result["striped_moments"] = {"accumulator_bytes": receipts.STATE_BYTES["striped"], "auxiliary_scalar_bytes": 8,
                                 "query_staging_bytes": 0, "query_host_to_device_bytes": 0,
                                 "query_device_to_host_bytes": 8 * receipts.CELLS}
    return result


@torch.inference_mode()
def run(args):
    sources = source_digests()
    pin = check_pin(args.pin, args.trace, args.device)
    device = torch.device(args.device)
    torch.set_num_threads(THREADS)
    if device.type == "cuda":
        receipts.require(triton is not None and torch.cuda.device_count() == 1 and
                         torch.cuda.get_device_name(device) == receipts.A100, "expected single pinned A100 and Triton")
    with np.load(args.trace, allow_pickle=False) as archive:
        values = np.ascontiguousarray(archive["activations"])
    tensor = torch.from_numpy(values).to(torch.bfloat16).flatten().to(device)
    words = tensor.view(torch.int16).cpu().numpy().astype("<i2", copy=False).view("<u2")
    receipts.require(array_digest(words, "<u2") == pin["input_bf16_sha256"], "resident BF16 words changed")
    sentinel_results = controls(device)
    print("C3A_HINGE_CONTROL_PASS", file=sys.stderr, flush=True)
    steps = [stock.integer_step(float(scale)) for scale in receipts.scale_bank()]
    levels = receipts.LEVELS
    layout = HingeLayout.build(steps, levels)
    layout_info = layout_receipt(layout.cuts)
    cases = []
    for chunk_size in receipts.CHUNK_SIZES:
        chunks = tensor.split(chunk_size)
        audit = audit_case(chunks, words, layout, steps, pin["gain_sha256"])
        rounds = []
        for trial in range(WARMUPS + REPEATS):
            order = arm_order(trial)
            results = {arm: timing_arm(arm, chunks, steps, levels, tensor.numel(), device) for arm in order}
            decision = checked_decision(results, pin)
            if trial >= WARMUPS:
                timings = {arm: {phase: result[phase] for phase in PHASES} for arm, result in results.items()}
                rounds.append({"order": list(order), "ms": timings})
        cases.append({"chunk_size": chunk_size, "chunk_count": len(chunks), "audit": audit,
                      "decision": decision, "rounds": rounds})
        print(f"C3A_HINGE_CADENCE_PASS {chunk_size}", file=sys.stderr, flush=True)
    return {
        "source_sha256": sources, "pin_sha256": checksum(args.pin), "input_bf16_sha256": pin["input_bf16_sha256"],
        "bank_sha256": pin["bank_sha256"], "samples": pin["samples"], "input_bf16_bytes": 2 * pin["samples"],
        "setup": {"device": args.device, "gpu": torch.cuda.get_device_name(device) if tensor.is_cuda else None,
                  "threads": torch.get_num_threads(), "python": platform.python_version(), "torch": str(torch.__version__),
                  "cuda": torch.version.cuda, "triton": triton.__version__ if triton is not None else None,
                  "shape": list(values.shape), "levels": levels, "cta_values": BLOCK, "query_cell_codes": EXPONENT_WIDTH,
                  "warmups": WARMUPS, "repeats": REPEATS},
        "layout": layout_info, "logical_device_bytes": device_ledger(layout_info),
        "controls": sentinel_results, "cases": cases,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--device", choices=("cpu", "cuda:0"), required=True)
    parser.add_argument("--trace", type=Path, required=True)
    parser.add_argument("--pin", type=Path, required=True)
    print(json.dumps(run(parser.parse_args()), indent=2, sort_keys=True), flush=True)
