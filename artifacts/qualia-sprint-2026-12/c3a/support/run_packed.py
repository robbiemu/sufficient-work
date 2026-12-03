#!/usr/bin/env python3
"""Compare one-word BF16 moments with stock two-word moments and exact counts."""

import hashlib
import json
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

import torch

import replay_tc_c3_deferred as stock

try:
    import triton
    import triton.language as tl
except ModuleNotFoundError as error:
    if error.name != "triton":
        raise
    triton = None


STOCK_SHA = "7becfea4b726c82c5149103825aae9353267be9c18c139c490239d3f2753eb4e"
WIDTHS = (2, 4, 8, 16, 32, 64, 128)
SIGNED_MAX = (1 << 63) - 1
StockMoments, stock_coarse_run, stock_replay = stock.CoarseMoments, stock.coarse_run, stock.replay


if triton is not None:

    @triton.jit
    def accumulate_packed(words, state, length, width: tl.constexpr,
                          shift: tl.constexpr, radix: tl.constexpr, block: tl.constexpr):
        index = tl.program_id(0) * block + tl.arange(0, block)
        live = index < length
        code = tl.load(words + index, mask=live, other=0).to(tl.int32) & 0x7FFF
        cell = code >> shift
        offset = code & (width - 1)
        increment = tl.full((block,), radix, tl.uint64) + offset.to(tl.uint64)
        targets = state.to(tl.pointer_type(tl.uint64)) + cell
        tl.atomic_add(targets, increment, mask=live, sem="relaxed", scope="gpu")


def radix_for(width, length):
    if width not in WIDTHS or length < 1:
        raise ValueError("invalid moment cell width or stream length")
    offset_max = width - 1
    radix = 1 << (length * offset_max).bit_length()
    if length * (radix + offset_max) > SIGNED_MAX:
        raise ValueError("complete stream can overflow one packed signed word")
    return radix


class HostMoments:
    """Decode one downloaded state for the unmodified stock scoring plan."""

    def __init__(self, words, radix):
        self.words = words
        self.radix = radix

    def tolist(self):
        words = self.words.tolist()
        shift = self.radix.bit_length() - 1
        mask = self.radix - 1
        return [word >> shift for word in words], [word & mask for word in words]


class PackedMoments:
    def __init__(self, width, length, device):
        self.width = width
        self.shift = width.bit_length() - 1
        self.radix = radix_for(width, length)
        self.cell_count = stock.CODE_COUNT // width
        self.length = length
        self.seen = 0
        self.state = torch.zeros(self.cell_count, dtype=torch.int64, device=device)
        # The stock exact refinement path uses this scalar for its own scatter.
        self.one = torch.ones(1, dtype=torch.int64, device=device)
        self.host_plan = SimpleNamespace(width=width, state=HostMoments(self.state, self.radix))

    def update(self, chunk):
        length = chunk.numel()
        if self.seen + length > self.length:
            raise ValueError("chunk exceeds the bounded stream population")
        if chunk.ndim != 1 or chunk.dtype != torch.bfloat16 or not chunk.is_contiguous():
            raise ValueError("expected a contiguous one-dimensional BF16 chunk")
        if chunk.device != self.state.device:
            raise ValueError("input and packed state must share a device")
        if not length:
            return
        if chunk.is_cuda:
            if triton is None:
                raise RuntimeError("the packed CUDA arm requires Triton")
            block = 256
            accumulate_packed[(triton.cdiv(length, block),)](
                chunk.view(torch.int16), self.state, length, self.width, self.shift, self.radix, block,
            )
        else:
            codes = stock.codes_for(chunk)
            self.state.scatter_add_(0, codes >> self.shift, (codes & (self.width - 1)) + self.radix)
        self.seen += length

    def plan(self, steps, levels):
        if self.seen != self.length:
            raise ValueError("packed state does not cover the declared stream population")
        return StockMoments.plan(self.host_plan, steps, levels)


def matched_coarse_run(chunks, steps, levels, width, length, device):
    if width > 0:
        return stock_coarse_run(chunks, steps, levels, width, length, device)
    with patch.object(stock, "CoarseMoments", PackedMoments):
        return stock_coarse_run(chunks, steps, levels, -width, length, device)


def matched_replay(tensor, metadata, scales, levels, args):
    # Negative widths select the packed arm inside the existing three-way rotation.
    options = SimpleNamespace(**vars(args))
    options.cell_widths = [arm for width in args.cell_widths for arm in (width, -width)]
    checked = {}

    def audit_coarse_run(chunks, steps, levels, width, length, device):
        row = matched_coarse_run(chunks, steps, levels, width, length, device)
        keys = ("bounds", "refined_gains", "winner", "certified", "fallback_read_bf16_bytes")
        decisions = tuple(row[key] for key in keys)
        if checked.setdefault(abs(width), decisions) != decisions:
            raise ArithmeticError("packed and stock moments changed the certificate or exact refinement")
        return row

    # This identity check precedes timing, as do input preparation and placement.
    words = tensor.view(torch.int16).cpu().numpy().astype("<i2", copy=False)
    metadata = {**metadata, "input_bf16_sha256": hashlib.sha256(words.tobytes()).hexdigest()}
    del words
    with patch.object(stock, "coarse_run", audit_coarse_run):
        rows = list(stock_replay(tensor, metadata, scales, levels, options))
    for row in rows:
        width = row["cell_width_codes"]
        row["cell_width_codes"] = abs(width)
        row["summary"] = "stock" if width > 0 else "packed"
        row["backend"] = "triton" if tensor.is_cuda and width < 0 else "torch"
        row["triton"] = triton.__version__ if tensor.is_cuda else None
        if width < 0:
            row["packing_radix"] = radix_for(-width, tensor.numel())
        yield row


def check_population_limit(width):
    low, high = 1, SIGNED_MAX
    while high - low > 1:
        mid = (low + high) // 2
        try:
            radix_for(width, mid)
        except ValueError:
            high = mid
        else:
            low = mid
    radix = radix_for(width, low)
    offset_max = width - 1
    largest_word = low * (radix + offset_max)
    assert low * offset_max < radix and largest_word <= SIGNED_MAX
    assert divmod(largest_word, radix) == (low, low * offset_max)
    next_radix = 1 << (high * offset_max).bit_length()
    assert high * (next_radix + offset_max) > SIGNED_MAX
    return {"max_length": low, "max_length_radix": radix, "largest_word": largest_word}


def check(device):
    if device.type not in ("cpu", "cuda"):
        raise ValueError("the packed gate supports CPU and CUDA")
    torch.set_num_threads(1)
    length = 4099
    concentrated = torch.full((length,), 0x7F7F, dtype=torch.int16, device=device)
    concentrated[1::2] = -129  # The same last finite code with the sign bit set.
    mixed = torch.tensor([0, -32768, 1, 127, 128, 0x3F81, -16255, 0x7F7F, -129],
                         dtype=torch.int16, device=device)
    fixture_reports = []
    steps = [stock.integer_step(s) for s in (0.5, 1.0, 2.0)]
    widths = WIDTHS if device.type == "cpu" else (4,)
    for width in widths:
        for words in (concentrated, mixed):
            baseline = StockMoments(width, words.numel(), device)
            packed = PackedMoments(width, words.numel(), device)
            for chunk in words.view(torch.bfloat16).split(1019):
                baseline.update(chunk)
                packed.update(chunk)
            decoded = packed.host_plan.state.tolist()
            assert list(decoded) == baseline.state.tolist()
            assert packed.plan(steps, 7) == baseline.plan(steps, 7)
            if words is concentrated:
                assert decoded[0][-1] == length and decoded[1][-1] == length * (width - 1)
                assert packed.state[-1].item() == length * (packed.radix + width - 1)
            try:
                packed.update(words[:1].view(torch.bfloat16))
            except ValueError:
                pass
            else:
                raise AssertionError("exceeded population was admitted")
        fixture_reports.append(dict(width=width, **check_population_limit(width)))
    if device.type == "cpu":
        with patch.object(stock, "CoarseMoments", PackedMoments):
            stock.self_check()
    for name, scales, certified in (
        ("near-low", stock.CONTROL_STEPS, False),
        ("near-high", stock.CONTROL_STEPS, False),
        ("tie", [1.0, 2.0], True),
        ("tie-fallback", [1.0, stock.CONTROL_STEPS[0]], False),
    ):
        tensor = torch.from_numpy(stock.synthetic(name, 4096, 0)).to(device=device, dtype=torch.bfloat16)
        chunks = tensor.split(1019)
        levels = 1
        steps = [stock.integer_step(s) for s in scales]
        exact = stock.histogram_run(chunks, steps, levels, device)
        packed = matched_coarse_run(chunks, steps, levels, -8, tensor.numel(), device)
        baseline = stock_coarse_run(chunks, steps, levels, 8, tensor.numel(), device)
        for key in ("winner", "certified", "bounds", "refined_gains", "fallback_read_bf16_bytes"):
            assert packed[key] == baseline[key]
        assert packed["winner"] == exact["winner"]
        assert packed["certified"] == certified
        assert packed["fallback_read_bf16_bytes"] == (0 if certified else 2 * tensor.numel())
    return dict(device=str(device), torch=str(torch.__version__), cuda=torch.version.cuda,
                gpu=torch.cuda.get_device_name(device) if device.type == "cuda" else None,
                triton=triton.__version__ if triton is not None else None, stock_sha256=STOCK_SHA,
                concentrated_length=length, mixed_length=mixed.numel(), checked_widths=fixture_reports,
                refinement_and_tie_controls_passed=True)


def main():
    if hashlib.sha256(Path(stock.__file__).read_bytes()).hexdigest() != STOCK_SHA:
        raise ValueError("unexpected stock C3a runner SHA-256")
    if len(sys.argv) == 3 and sys.argv[1] == "--check":
        with torch.inference_mode():
            print(json.dumps(check(torch.device(sys.argv[2])), sort_keys=True), flush=True)
        return
    with patch.object(stock, "replay", matched_replay):
        stock.main()


if __name__ == "__main__":
    main()
