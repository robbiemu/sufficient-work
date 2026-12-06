"""Compare complete attention with both KV groups active at one decoder layer."""

import argparse
import json
from pathlib import Path

import numpy as np
import torch
from torch.nn.attention import SDPBackend, sdpa_kernel
from torch.nn.functional import scaled_dot_product_attention
import triton
import triton.language as tl

from benchmark import (audit, cases, collect, dense_completion, graphs, make_controls, make_reader,
                       metadata_before_append, oracle, ordered, prepare_append, prepare_capture, telemetry)


@triton.jit
def _append_layer(Current, K, V, N: tl.constexpr):
    coordinate = tl.arange(0, 256)
    group, channel = coordinate // 128, coordinate % 128
    source = group * 256 + channel
    index = (group * N + N - 1) * 128 + channel
    tl.store(K + index, tl.load(Current + source))
    tl.store(V + index, tl.load(Current + source + 128))


def layers(root, digest):
    pending = {}
    for item in cases(root, digest):
        identity = item.prompt, item.layer, item.offset, item.position
        if item.group == 0:
            pending[identity] = item
        else:
            yield pending.pop(identity), item
    if pending:
        raise ValueError("missing KV groups in the source panel")


def layer_call(parts, side):
    def launch():
        stream = torch.cuda.current_stream()
        output = []
        for branch, kernel_stream in zip(parts, side):
            kernel_stream.wait_stream(stream)
            with torch.cuda.stream(kernel_stream):
                output.append(branch().reshape(6, 128))
        for kernel_stream in side:
            stream.wait_stream(kernel_stream)
        return torch.cat(output)
    return launch


def dense_group(capture, reader, control, args):
    output = torch.empty_like(reader.q)
    pressure = torch.empty_like(reader.pressure)
    complete = dense_completion(capture, reader, output, pressure, args, force=True)

    def launch():
        control.append()
        complete()
        return output

    return launch, pressure


def observe(captured):
    answers = {}
    for name, (graph, output) in captured.items():
        graph.replay()
        if output.shape != (12, 128) or output.dtype != torch.bfloat16:
            raise ValueError(f"unexpected layer output shape or dtype from {name}")
        answers[name] = output.view(torch.int16).cpu().numpy().view(np.uint16).copy()
    return answers


def run(pair, args):
    captures = [prepare_capture(x, args) for x in pair]
    readers = [make_reader(x, args) for x in captures]
    controls = [make_controls(case.q, case.k, case.v, old.end,
                             dense_tensors=(reader.q, reader.k, reader.v))
                for case, old, reader in zip(pair, captures, readers)]
    for control in controls:
        control.verify_words()
    q = torch.cat([r.q for r in readers]).reshape(1, 12, 1, 128)
    k, v = [torch.stack([getattr(r, name) for r in readers])[None, ...] for name in ("k", "v")]
    current = torch.stack([control.current for control in controls])
    fixed = [ordered(reader.launch, prepare_append(metadata_before_append(old), reader, src.current))
             for old, reader, src in zip(captures, readers, controls)]
    per_group_controls = [control.calls(include_append=True) for control in controls]

    def native():
        _append_layer[(1,)](current, k, v, k.size(2), num_warps=4)
        return scaled_dot_product_attention(q, k, v, dropout_p=0., is_causal=False,
                                            enable_gqa=True).reshape(12, 128)

    side = [torch.cuda.Stream() for _ in readers]
    calls = {"fixed": layer_call(fixed, side), "flash": native}
    for name in ("split_raw", "packed_fused", "packed_flash"):
        calls[name] = layer_call([branch[name] for branch in per_group_controls], side)
    dense = [dense_group(old, reader, control, args)
             for old, reader, control in zip(captures, readers, controls)]
    calls["checked_dense"] = layer_call([call for call, _ in dense], side)
    captured = graphs(calls, {})
    outputs = observe(captured)
    checks = [audit(old) for old in captures]
    trace = [telemetry(r) for r in readers]
    errors = {}
    for name, output in outputs.items():
        errors[name] = []
        for group, (words, check) in enumerate(zip(np.split(output, 2, axis=0), checks)):
            y = oracle.common.widen(words)
            upper = check({"y": y})["y"]
            if not np.all(np.isfinite(y)) or not np.all(np.isfinite(upper)) or np.any(upper > .05):
                raise ArithmeticError(f"{pair[group].provenance()}: uncertified {name} output")
            if not np.any(pair[group].v & 0x7fff) and np.any(words & 0x7fff):
                raise ArithmeticError("nonzero output on an all-zero cache")
            if name in ("fixed", "checked_dense"):
                pressure = trace[group]["pressure"] if name == "fixed" else dense[group][1].tolist()
                if (any(p is None or not 0 <= p <= oracle.PASS for p in pressure)
                        or np.any(upper > pressure)):
                    raise ArithmeticError("layer return misses its stated pressure")
            errors[name].extend(upper.tolist())
    warm, order = collect(captured, args.repeats, args.warmup)
    scratch = torch.zeros(args.scrub_mib * 2**18, device=q.device, dtype=torch.int32)
    after_scrub, _ = collect(captured, args.repeats, args.warmup, scratch)
    reproduced = observe(captured)
    if any(not np.array_equal(output, reproduced[name]) for name, output in outputs.items()):
        raise ArithmeticError("layer output varied across timing")
    if trace != [telemetry(r) for r in readers]:
        raise ArithmeticError("layer schedule varied across timing")
    identity = pair[0].provenance()
    identity["group"] = "both"
    return {**identity, "fixed": trace, "latency": {"warm": warm, "after_scrub": after_scrub},
            "arm_order": order, "directed_normalized_error": errors}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--budget", type=int, default=8)
    parser.add_argument("--schedule", choices=("parallel", "one_then_parallel"), default="parallel")
    parser.add_argument("--tight", action="store_true")
    parser.add_argument("--reciprocal", action="store_true")
    parser.add_argument("--natural-lib", type=Path)
    parser.add_argument("--repeats", type=int, default=48)
    parser.add_argument("--warmup", type=int, default=12)
    parser.add_argument("--scrub-mib", type=int, default=64)
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    if min(args.repeats, args.warmup, args.scrub_mib) < 1 or args.budget < 0:
        parser.error("invalid repetitions, budget or scrub")
    print(json.dumps({"run": {"manifest_sha256": args.manifest,
                      "fixed_schedule": args.schedule, "restoration_budget": args.budget,
                      "cache_scrub_mib": args.scrub_mib, "repeats": args.repeats, "warmup": args.warmup,
                      "append": True, "control_tile_rows": 64, "raw_tile_rows": 128,
                      "slope_and_wider_guard": args.tight, "projected_reciprocal": args.reciprocal,
                      "checked_scalar_cuda_fallback": bool(args.natural_lib),
                      "torch": torch.__version__, "triton": triton.__version__,
                      "device": torch.cuda.get_device_name(), "cuda": torch.version.cuda}}), flush=True)
    with torch.inference_mode(), sdpa_kernel(SDPBackend.FLASH_ATTENTION):
        for index, pair in enumerate(layers(args.capture, args.manifest)):
            if args.limit is not None and index >= args.limit:
                break
            print(json.dumps(run(pair, args), allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
