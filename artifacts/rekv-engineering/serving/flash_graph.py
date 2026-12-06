"""Explore a paged vLLM FlashAttention-2 baseline in the pinned Qwen graph."""

import argparse
from importlib.metadata import version
import json
from pathlib import Path
from unittest.mock import patch

import torch
from torch.nn.attention import SDPBackend, sdpa_kernel
import torch.nn.functional as F
import triton
import triton.language as tl

import decode


ARM = "flash_graph"
PAGE_ROWS = 256
SCALE = 128 ** -0.5


@triton.jit
def _append(Key, Value, Keys, Values, Lengths, Position,
            CAPACITY: tl.constexpr, KB: tl.constexpr, KH: tl.constexpr,
            VB: tl.constexpr, VH: tl.constexpr):
    batch = tl.program_id(0)
    row = tl.load(Position).to(tl.int32)
    column = tl.arange(0, 256)
    head, feature = column // 128, column % 128
    dst = (batch * CAPACITY + row) * 256 + column
    tl.store(Keys + dst, tl.load(Key + batch * KB + head * KH + feature))
    tl.store(Values + dst, tl.load(Value + batch * VB + head * VH + feature))
    tl.store(Lengths + batch, row + 1)


class FlashGraphLayer:
    def __init__(self, k, v, capacity):
        from vllm.vllm_flash_attn import flash_attn_varlen_func

        batch, _, rows, _ = k.shape
        self.pages = triton.cdiv(capacity, PAGE_ROWS)
        self.capacity = self.pages * PAGE_ROWS
        self.max_seqlen = capacity
        self.k = k.new_empty((batch, self.capacity, 2, 128))
        self.v = v.new_empty(self.k.shape)
        self.k[:, :rows].copy_(k.transpose(1, 2))
        self.v[:, :rows].copy_(v.transpose(1, 2))
        self.k_pages = self.k.view(-1, PAGE_ROWS, 2, 128)
        self.v_pages = self.v.view(-1, PAGE_ROWS, 2, 128)
        self.blocks = torch.arange(batch * self.pages, device=k.device, dtype=torch.int32)
        self.blocks = self.blocks.view(batch, self.pages)
        self.query_offsets = torch.arange(batch + 1, device=k.device, dtype=torch.int32)
        self.lengths = torch.empty(batch, device=k.device, dtype=torch.int32)
        self.out = k.new_empty((batch, 12, 128))
        self.flash = flash_attn_varlen_func

    def step(self, q, k, v, position, graphed):
        _append[(q.size(0),)](
            k, v, self.k, self.v, self.lengths, position, self.capacity,
            k.stride(0), k.stride(1), v.stride(0), v.stride(1), num_warps=4,
        )
        out = self.flash(
            q=q[:, :, 0].contiguous(), k=self.k_pages, v=self.v_pages,
            max_seqlen_q=1, cu_seqlens_q=self.query_offsets,
            max_seqlen_k=self.max_seqlen, seqused_k=self.lengths,
            block_table=self.blocks, causal=True, softmax_scale=SCALE, out=self.out,
            fa_version=2,
        )
        return out[:, None]


def check_graph(prefix, batch):
    """Check the device cursor and exact used lengths across a page boundary."""
    first_row = max(1, prefix // PAGE_ROWS * PAGE_ROWS - 2)
    stop = first_row + 4
    shape = (batch, 2, stop, 128)
    generator = torch.Generator(device="cuda").manual_seed(314159)

    def random(shape):
        return torch.randn(shape, generator=generator, device="cuda", dtype=torch.bfloat16)

    k, v = random(shape), random(shape)
    layer = FlashGraphLayer(k[:, :, :first_row], v[:, :, :first_row], stop)
    layer.k[:, first_row:].fill_(8)
    layer.v[:, first_row:].fill_(-16)
    q = random((batch, 12, 1, 128)) + 1
    row_k = k[:, :, first_row:first_row + 1].contiguous()
    row_v = v[:, :, first_row:first_row + 1].contiguous()
    position = torch.scalar_tensor(first_row, device="cuda", dtype=torch.int64)
    stream = torch.cuda.Stream()
    stream.wait_stream(torch.cuda.current_stream())
    with torch.cuda.stream(stream):
        layer.step(q, row_k, row_v, position, True)
        layer.k[:, first_row].fill_(8)
        layer.v[:, first_row].fill_(-16)
    torch.cuda.current_stream().wait_stream(stream)
    torch.cuda.synchronize()
    graph = torch.cuda.CUDAGraph()
    with torch.cuda.graph(graph, stream=stream):
        out = layer.step(q, row_k, row_v, position, True)

    errors = []
    for row in range(first_row, stop):
        q.copy_(random(q.shape) + 1)
        row_k.copy_(k[:, :, row:row + 1])
        row_v.copy_(v[:, :, row:row + 1])
        position.fill_(row)
        graph.replay()

        length = row + 1
        expected = F.scaled_dot_product_attention(
            q, k[:, :, :length], v[:, :, :length],
            dropout_p=0., is_causal=False, enable_gqa=True,
        ).transpose(1, 2)
        torch.testing.assert_close(out, expected, rtol=0.02, atol=0.001)
        if layer.lengths.tolist() != [length] * batch:
            raise ArithmeticError("graph did not read the current device position")
        if not (torch.equal(layer.k[:, row], row_k[:, :, 0])
                and torch.equal(layer.v[:, row], row_v[:, :, 0])
                and torch.all(layer.k[:, length:] == 8)
                and torch.all(layer.v[:, length:] == -16)):
            raise ArithmeticError("graph wrote outside the requested cache row")
        errors.append((out.float() - expected.float()).abs().max().item())
    return {"visible_rows": list(range(first_row + 1, stop + 1)), "max_abs_error": max(errors)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkpoint", type=Path, nargs="?")
    parser.add_argument("capture", type=Path, nargs="?")
    parser.add_argument("--prompt", nargs="+")
    parser.add_argument("--prefix", type=int, default=31615)
    parser.add_argument("--steps", type=int, default=256)
    parser.add_argument("--warmup", type=int, default=8)
    parser.add_argument("--arms", nargs="+", choices=(ARM, "raw_split", "packed_lossless", "compact_stagger"),
                        default=("raw_split", "packed_lossless", "compact_stagger", ARM))
    parser.add_argument("--profile-layers", action="store_true")
    parser.add_argument("--check-only", action="store_true")
    parser.set_defaults(execution="graph", feedback="teacher", compact_layers=None, mixed_baseline="raw_split")
    args = parser.parse_args()
    if not 0 < args.warmup < args.prefix or args.steps <= 0 or args.prefix + args.steps >= 32768:
        parser.error("invalid warmup, prefix or continuation length")
    if not args.check_only and (args.checkpoint is None or args.capture is None):
        parser.error("benchmarking requires the checkpoint and capture roots")
    if args.prompt is None:
        protocol = json.loads((decode.HERE / "protocol.json").read_bytes())
        paired = next(job for job in protocol["jobs"] if job["id"] == "long-paired")
        args.prompt = paired["prompts"][1]

    with torch.inference_mode(), sdpa_kernel(SDPBackend.FLASH_ATTENTION):
        check = check_graph(args.prefix, len(args.prompt)) if args.check_only or ARM in args.arms else None
        if args.check_only:
            print(json.dumps({"check": check}), flush=True)
            return

        sources = [decode.HERE / name for name in
                   ("decode.py", "growing.py", "promotion.py", "lossless_control.py", "flash_graph.py")]
        print(json.dumps({"run": {"checkpoint": decode.CHECKPOINT, "revision": decode.REVISION,
                                  "manifest": decode.sha_file(args.capture / "manifest.json"),
                                  "prefix": args.prefix, "steps": args.steps, "warmup": args.warmup,
                                  "arms": args.arms, "execution": args.execution, "feedback": args.feedback,
                                  "profile_layers": args.profile_layers,
                                  "sources_sha256": {path.name: decode.sha_file(path) for path in sources},
                                  "torch": torch.__version__, "transformers": decode.transformers.__version__,
                                  "triton": triton.__version__, "cuda": torch.version.cuda,
                                  "device": torch.cuda.get_device_name(), "vllm": version("vllm"),
                                  "attention": "vllm-fa2", "page_rows": PAGE_ROWS,
                                  "flash_graph_check": check}}), flush=True)
        model = decode.load_model(args.checkpoint)
        tokens = decode.read_tokens(args.capture, args.prompt, args.prefix + args.steps + 1)
        cache, prefill_us = decode.prefill(model, tokens, args.prefix - args.warmup)
        for arm in args.arms:
            if arm == ARM:
                with patch.object(decode, "FlashLayer", FlashGraphLayer):
                    result = decode.run_arm(model, cache, tokens, args, "flash")
                result["arm"] = arm
            else:
                result = decode.run_arm(model, cache, tokens, args, arm)
            print(json.dumps({"prompts": args.prompt, "prefill_us": prefill_us, **result}, allow_nan=False),
                  flush=True)


if __name__ == "__main__":
    main()
