#!/usr/bin/env python3
"""Measure the width-16 C3a CTA-striped accumulator against three pinned arms."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import platform
import sys
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import torch

import run_packed as packed
import verify_striped as receipts


stock = packed.stock
triton = packed.triton
WIDTH, CELLS, STRIPES, BLOCK = receipts.WIDTH, receipts.CELLS, receipts.STRIPES, receipts.BLOCK

if triton is not None:
    import triton.language as tl

    @triton.jit
    def accumulate_striped(words, state, length, cells: tl.constexpr, radix: tl.constexpr):
        program = tl.program_id(0)
        index = program * 256 + tl.arange(0, 256)
        live = index < length
        code = tl.load(words + index, mask=live, other=0).to(tl.int32) & 0x7FFF
        stripe = program & 7
        target = state.to(tl.pointer_type(tl.uint64)) + stripe * cells + (code >> 4)
        increment = tl.full((256,), radix, tl.uint64) + (code & 15).to(tl.uint64)
        tl.atomic_add(target, increment, mask=live, sem="relaxed", scope="gpu")

    @triton.jit
    def merge_stripes(state, cells: tl.constexpr):
        cell = tl.program_id(0) * 256 + tl.arange(0, 256)
        live = cell < cells
        merged = tl.full((256,), 0, tl.int64)
        for stripe in tl.static_range(8):
            merged += tl.load(state + stripe * cells + cell, mask=live, other=0)
        tl.store(state + 8 * cells + cell, merged, mask=live)


class StripedMoments:
    """Eight exact packed rows followed by one contiguous row for the scorer."""

    def __init__(self, width, length, device):
        if width != WIDTH:
            raise ValueError("the striped candidate is fixed at width 16")
        self.width, self.shift, self.cell_count = WIDTH, 4, CELLS
        self.length, self.seen = length, 0
        self.radix = packed.radix_for(width, length)
        self.state = torch.zeros((STRIPES + 1, CELLS), dtype=torch.int64, device=device)
        self.stripes, self.merged = self.state[:-1], self.state[-1]
        self.one = torch.ones(1, dtype=torch.int64, device=device)
        self.host_plan = SimpleNamespace(width=width, state=packed.HostMoments(self.merged, self.radix))

    def update(self, chunk):
        length = chunk.numel()
        if self.seen + length > self.length:
            raise ValueError("chunk exceeds the bounded stream population")
        if chunk.ndim != 1 or chunk.dtype != torch.bfloat16 or not chunk.is_contiguous():
            raise ValueError("expected a contiguous one-dimensional BF16 chunk")
        if chunk.device != self.state.device:
            raise ValueError("input and striped state must share a device")
        if length == 0:
            return
        if chunk.is_cuda:
            accumulate_striped[(triton.cdiv(length, BLOCK),)](
                chunk.view(torch.int16), self.state, length, CELLS, self.radix,
            )
        else:
            codes = stock.codes_for(chunk)
            stripe = torch.arange(length, device=chunk.device).div(BLOCK, rounding_mode="floor") % STRIPES
            cells = stripe * CELLS + (codes >> self.shift)
            self.stripes.flatten().scatter_add_(0, cells, (codes & (WIDTH - 1)) + self.radix)
        self.seen += length

    def merge(self):
        if self.seen != self.length:
            raise ValueError("striped state does not cover the declared stream population")
        if self.state.is_cuda:
            merge_stripes[(triton.cdiv(CELLS, BLOCK),)](self.state, CELLS)
        else:
            torch.sum(self.stripes, dim=0, out=self.merged)

    def plan(self, steps, levels):
        self.merge()
        return packed.StockMoments.plan(self.host_plan, steps, levels)


def coarse_run(chunks, steps, levels, length, device, summary_class):
    with patch.object(stock, "CoarseMoments", summary_class):
        return packed.stock_coarse_run(chunks, steps, levels, WIDTH, length, device)


def audit_moments(chunks, words, device):
    """Check both packed words and both decoded limbs against NumPy counts."""
    lengths = [chunk.numel() for chunk in chunks]
    expected = receipts.independent_stripes(words, lengths)
    combined = expected.sum(axis=0)
    samples = sum(lengths)
    baseline, single, striped = (
        make_summary(WIDTH, samples, device)
        for make_summary in (packed.StockMoments, packed.PackedMoments, StripedMoments)
    )
    for summary in (baseline, single, striped):
        stock.ingest(summary, chunks)
    striped.merge()
    reference = expected[:, 0] * striped.radix + expected[:, 1]
    merged = reference.sum(axis=0)
    receipts.require(np.array_equal(baseline.state.cpu().numpy(), combined), "stock moments differ")
    receipts.require(np.array_equal(single.state.cpu().numpy(), merged), "packed words differ")
    receipts.require(np.array_equal(striped.stripes.cpu().numpy(), reference), "stripe placement differs")
    receipts.require(np.array_equal(striped.merged.cpu().numpy(), merged), "stripe merge differs")
    for summary in (single, striped):
        decoded = np.asarray(summary.host_plan.state.tolist(), dtype=np.int64)
        receipts.require(np.array_equal(decoded, combined), "decoded count or offset differs")
    return receipts.moment_receipt(expected, striped.radix)


def sentinel(device):
    states = {}
    for name, words in receipts.sentinel_words().items():
        tensor = torch.from_numpy(words).view(torch.bfloat16).to(device)
        chunks = tensor.split(2177)
        states[name] = audit_moments(chunks, words.view(np.uint16), device)
        bounded = StripedMoments(WIDTH, tensor.numel(), device)
        try:
            bounded.merge()
        except ValueError:
            pass
        else:
            raise AssertionError("an incomplete stream was merged")
        stock.ingest(bounded, chunks)
        bounded.update(tensor[:0])
        try:
            bounded.update(tensor[:1])
        except ValueError:
            pass
        else:
            raise AssertionError("an over-capacity stream was accepted")

    decisions = {}
    for name, scales, winner, certified in receipts.CONTROL_CASES:
        tensor = torch.from_numpy(stock.synthetic(name, 4096, 0)).to(device=device, dtype=torch.bfloat16)
        chunks = tensor.split(1019)
        steps = [stock.integer_step(scale) for scale in scales]
        exact = stock.histogram_run(chunks, steps, 1, device)
        rows = [coarse_run(chunks, steps, 1, tensor.numel(), device, make_summary)
                for make_summary in (packed.StockMoments, packed.PackedMoments, StripedMoments)]
        parity = ("bounds", "refined_gains", "winner", "certified", "fallback_read_bf16_bytes")
        if any(row[key] != rows[0][key] for row in rows for key in parity):
            raise ArithmeticError(f"{name} changed the stock interval or refinement")
        reread_bytes = 0 if certified else 8192
        receipts.require(exact["winner"] == rows[0]["winner"] == winner, f"{name} winner differs")
        receipts.require(rows[0]["certified"] == certified and
                         rows[0]["fallback_read_bf16_bytes"] == reread_bytes, f"{name} refusal differs")
        decisions[name] = {"winner": winner, "certified": certified, "reread_bf16_bytes": reread_bytes}
    return {"moments": states, "decisions": decisions, "limit": packed.check_population_limit(WIDTH)}


def check_round(rows, pin):
    exact = rows["histogram"]
    gains = exact["gains"]
    gain_sha = sha256(json.dumps(gains, separators=(",", ":")).encode()).hexdigest()
    receipts.require(gain_sha == pin["gain_sha256"] and exact["winner"] == pin["winner"],
                     "exact histogram changed a gain or winner")
    receipts.require(exact["observed_support"] == pin["support"], "histogram support differs")
    receipts.require(exact["accumulator_bytes"] == receipts.STATE_BYTES["histogram"], "histogram size differs")
    bounds = rows["stock"]["bounds"]
    winner = pin["winner"]
    margin = bounds[winner][0] - max(hi for index, (_, hi) in enumerate(bounds) if index != winner)
    receipts.require(len(bounds) == len(gains) and all(lo <= v <= hi for (lo, hi), v in zip(bounds, gains)),
                     "coarse interval excludes an exact gain")
    receipts.require(margin == int(pin["certificate_margin_integer"]), "certificate margin changed")
    for name in receipts.ARMS[1:]:
        row = rows[name]
        receipts.require(row["bounds"] == bounds and row["winner"] == winner and
                         row["certified"] and row["contenders"] == 1 and not row["refined_gains"],
                         f"{name} changed the certified decision")
        receipts.require(row["cells"] == CELLS and row["occupied_cells"] == pin["occupied_cells"],
                         f"{name} cell population differs")
        receipts.require(all(row[key] == 0 for key in receipts.FALLBACK_FIELDS),
                         f"{name} unexpectedly reread the input")
        size = receipts.STATE_BYTES[name]
        receipts.require(row["accumulator_bytes"] == row["peak_summary_bytes"] == size,
                         f"{name} peak summary size differs")
    return {"gain_sha256": gain_sha, "winner": winner, "certified": True, "reread_bf16_bytes": 0,
            "certificate_margin_integer": str(margin),
            "state_bytes": {name: row["accumulator_bytes"] for name, row in rows.items()}}


def compare(tensor, words, pin, chunk_size):
    device = tensor.device
    chunks = tensor.split(chunk_size)
    audit = audit_moments(chunks, words, device)
    steps = [stock.integer_step(float(scale)) for scale in receipts.scale_bank()]
    rounds = []
    types = {"stock": packed.StockMoments, "packed": packed.PackedMoments, "striped": StripedMoments}
    for index in range(receipts.WARMUPS + receipts.REPEATS):
        order = receipts.arm_order(index)
        rows = {}
        for name in order:
            if name == "histogram":
                rows[name] = stock.histogram_run(chunks, steps, receipts.LEVELS, device)
            else:
                rows[name] = coarse_run(chunks, steps, receipts.LEVELS, tensor.numel(), device, types[name])
        decision = check_round(rows, pin)
        if index >= receipts.WARMUPS:
            timings = {name: {phase: row.get(phase, 0.0) for phase in receipts.PHASES}
                       for name, row in rows.items()}
            rounds.append({"order": order, "ms": timings})
    return {"chunk_values": chunk_size, "chunk_count": len(chunks), "moments": audit,
            "decision": decision, "rounds": rounds}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--device", choices=("cpu", "cuda:0"), required=True)
    parser.add_argument("--trace", required=True, type=Path)
    parser.add_argument("--pin", required=True, type=Path)
    args = parser.parse_args()
    source = receipts.sources(Path(stock.__file__), Path(packed.__file__))
    device = torch.device(args.device)
    pin = receipts.check_input(args.pin, args.trace, args.device)
    if device.type == "cuda":
        receipts.require(torch.cuda.is_available() and triton is not None, "CUDA and Triton are required")
        receipts.require(torch.cuda.get_device_name(device) == receipts.A100, "expected the pinned A100 SKU")
    torch.set_num_threads(receipts.THREADS)
    with torch.inference_mode():
        controls = sentinel(device)
        print("C3A_STRIPED_SENTINELS_PASS", file=sys.stderr, flush=True)
        with np.load(args.trace, allow_pickle=False) as fixture:
            values = fixture["activations"]
        tensor = torch.from_numpy(np.ascontiguousarray(values)).to(torch.bfloat16).flatten().to(device)
        words = tensor.view(torch.int16).cpu().numpy().astype("<i2", copy=False).view("<u2")
        receipts.require(sha256(words.tobytes()).hexdigest() == pin["input_bf16_sha256"],
                         "timed BF16 word digest differs from the independently frozen input")
        cases = []
        for size in receipts.CHUNK_SIZES:
            cases.append(compare(tensor, words, pin, size))
            print(f"C3A_STRIPED_CADENCE_PASS {size}", file=sys.stderr, flush=True)
    report = {
        "source_sha256": source,
        "pin_sha256": sha256(args.pin.read_bytes()).hexdigest(),
        "input_bf16_sha256": pin["input_bf16_sha256"],
        "bank_sha256": pin["bank_sha256"],
        "input_bf16_bytes": 2 * tensor.numel(),
        "setup": {"shape": list(values.shape), "levels": receipts.LEVELS, "width": WIDTH, "stripes": STRIPES,
                  "cta_values": BLOCK, "warmups": receipts.WARMUPS, "repeats": receipts.REPEATS,
                  "device": args.device, "threads": torch.get_num_threads(),
                  "gpu": torch.cuda.get_device_name(device) if tensor.is_cuda else None,
                  "torch": str(torch.__version__), "cuda": torch.version.cuda,
                  "triton": triton.__version__ if triton is not None else None,
                  "python": platform.python_version()},
        "controls": controls,
        "cadences": cases,
    }
    print(json.dumps(report, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
