#!/usr/bin/env python3
"""Compare C3a moments with exact histograms using the same CUDA launch geometry."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np
import torch

import run_striped as striped
import verify_striped as receipts


stock = striped.stock
triton = striped.triton
BLOCK = receipts.BLOCK
CODE_COUNT = stock.CODE_COUNT
ARMS = ("torch_exact", "cuda_exact_one_row", "cuda_exact_eight_rows", "striped_moments")
WARMUPS, REPEATS = 4, 16

if triton is not None:
    import triton.language as tl

    @triton.jit
    def exact_counts(words, counts, length, bins: tl.constexpr, stripes: tl.constexpr):
        program = tl.program_id(0)
        index = program * 256 + tl.arange(0, 256)
        active = index < length
        magnitude = tl.load(words + index, mask=active, other=0).to(tl.int32) & 0x7FFF
        stripe = program & (stripes - 1)
        tl.atomic_add(counts + stripe * bins + magnitude, 1, mask=active, sem="relaxed", scope="gpu")

    @triton.jit
    def exact_merge(stripes, counts, bins: tl.constexpr, rows: tl.constexpr):
        code = tl.program_id(0) * 256 + tl.arange(0, 256)
        active = code < bins
        count = tl.full((256,), 0, tl.int32)
        for row in tl.static_range(rows):
            count += tl.load(stripes + row * bins + code, mask=active, other=0)
        tl.store(counts + code, count, mask=active)


class ExactHistogram(stock.ExactHistogram):
    """Build nonnegative int32 counts for the existing exact integer scorer."""

    def __init__(self, device, rows, length):
        if rows not in (1, 8) or not 0 < length <= np.iinfo(np.int32).max:
            raise ValueError("expected one or eight rows and an int32-bounded input")
        self.planes = torch.zeros((rows, CODE_COUNT), dtype=torch.int32, device=device)
        self.counts = self.planes[0] if rows == 1 else torch.empty(CODE_COUNT, dtype=torch.int32, device=device)
        self.rows, self.length, self.seen = rows, length, 0

    def update(self, chunk):
        n = chunk.numel()
        if self.seen + n > self.length:
            raise ValueError("histogram input exceeds the checked population")
        if n == 0:
            return
        if chunk.is_cuda:
            exact_counts[(triton.cdiv(n, BLOCK),)](chunk.view(torch.int16), self.planes, n, CODE_COUNT, self.rows)
        else:
            codes = stock.codes_for(chunk)
            shards = torch.arange(n).div(BLOCK, rounding_mode="floor") % self.rows
            indices = shards * CODE_COUNT + codes
            self.planes.flatten().scatter_add_(0, indices, torch.ones(n, dtype=torch.int32))
        self.seen += n

    def merge(self):
        if self.seen != self.length:
            raise ValueError("histogram input is incomplete")
        if self.rows == 1:
            return
        if self.counts.is_cuda:
            exact_merge[(triton.cdiv(CODE_COUNT, BLOCK),)](self.planes, self.counts, CODE_COUNT, self.rows)
        else:
            torch.sum(self.planes, dim=0, dtype=torch.int32, out=self.counts)

    def gains(self, steps, levels):
        self.merge()
        return super().gains(steps, levels)


def check_words(words, chunks, device):
    ids = (words.view(np.uint16) & 0x7FFF).reshape(-1)
    if np.any(ids >= CODE_COUNT):
        raise ValueError("the public input must contain only finite BF16 words")
    expected = np.bincount(ids, minlength=CODE_COUNT)
    n = len(ids)
    for summary in (stock.ExactHistogram(device), ExactHistogram(device, 1, n), ExactHistogram(device, 8, n)):
        stock.ingest(summary, chunks)
        if isinstance(summary, ExactHistogram):
            summary.merge()
        np.testing.assert_array_equal(summary.counts.cpu().numpy(), expected)
    return sha256(expected.astype('<i8').tobytes()).hexdigest()


def check_decision(arm, result, pin):
    if arm == "striped_moments":
        if (not result["certified"] or result["winner"] != pin["winner"]
                or result["fallback_read_bf16_bytes"] != 0):
            raise ArithmeticError("striped moments changed the pinned decision")
        low, _ = result["bounds"][pin["winner"]]
        margin = low - max(high for i, (_, high) in enumerate(result["bounds"]) if i != pin["winner"])
        if margin != int(pin["certificate_margin_integer"]):
            raise ArithmeticError("striped certificate margin changed")
        return
    raw = json.dumps(result["gains"], separators=(",", ":")).encode()
    if sha256(raw).hexdigest() != pin["gain_sha256"] or result["winner"] != pin["winner"]:
        raise ArithmeticError(f"{arm} changed the independently pinned exact scores")


@torch.inference_mode()
def run(args):
    device = torch.device(args.device)
    torch.set_num_threads(1)
    if device.type == 'cuda' and (triton is None or torch.cuda.device_count() != 1
                                  or torch.cuda.get_device_name(device) != receipts.A100):
        raise RuntimeError("expected the pinned single A100 and Triton environment")
    pin = receipts.check_input(args.pin, args.trace, args.device)
    source = receipts.sources(Path(stock.__file__), Path(striped.packed.__file__))
    with np.load(args.trace, allow_pickle=False) as archive:
        values = np.ascontiguousarray(archive["activations"])
    tensor = torch.from_numpy(values).to(torch.bfloat16).flatten().to(device)
    words = tensor.view(torch.int16).cpu().numpy().astype('<i2', copy=False).view('<u2')
    if sha256(words.tobytes()).hexdigest() != pin["input_bf16_sha256"]:
        raise ArithmeticError("histogram input does not match the frozen pin")
    bank = [stock.integer_step(float(scale)) for scale in receipts.scale_bank()]
    cases = []
    for chunk_size in receipts.CHUNK_SIZES:
        chunks = tensor.flatten().split(chunk_size)
        count_digest = check_words(words, chunks, device)

        def measure(arm):
            if arm == "striped_moments":
                return striped.coarse_run(chunks, bank, receipts.LEVELS, tensor.numel(), device, striped.StripedMoments)
            if arm == "torch_exact":
                return stock.histogram_run(chunks, bank, receipts.LEVELS, device)
            rows = 8 if arm == "cuda_exact_eight_rows" else 1
            with patch.object(stock, "ExactHistogram", lambda d: ExactHistogram(d, rows, tensor.numel())):
                return stock.histogram_run(chunks, bank, receipts.LEVELS, device)

        samples = []
        for i in range(WARMUPS + REPEATS):
            offset = i % len(ARMS)
            order = ARMS[offset:] + ARMS[:offset]
            timings = {}
            for arm in order:
                result = measure(arm)
                check_decision(arm, result, pin)
                timings[arm] = {field: result[field] for field in ("setup_ms", "build_ms", "query_ms", "total_ms")}
            if i >= WARMUPS:
                samples.append({"order": list(order), "timings": timings})
        cases.append({"chunk_size": chunk_size, "chunk_count": len(chunks), "count_sha256": count_digest,
                      "samples": samples})
    state = {"torch_exact": 8 * CODE_COUNT, "cuda_exact_one_row": 4 * CODE_COUNT,
             "cuda_exact_eight_rows": 36 * CODE_COUNT, "striped_moments": receipts.STATE_BYTES["striped"]}
    return {"device": args.device, "torch": torch.__version__, "bank_sha256": pin["bank_sha256"], "sources": source,
            "input_bf16_sha256": pin["input_bf16_sha256"], "counted_state_bytes": state,
            "winner": pin["winner"], "cases": cases}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--device', choices=('cpu', 'cuda:0'), required=True)
    parser.add_argument('--trace', required=True, type=Path)
    parser.add_argument('--pin', required=True, type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args), indent=2, sort_keys=True))
