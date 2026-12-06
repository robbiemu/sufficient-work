#!/usr/bin/env python3
"""Benchmark resident BF16 attention controls on the same pinned groups as the candidate."""

import argparse
import gzip
from hashlib import sha256
from importlib.util import find_spec
import json
from math import ceil
from pathlib import Path
from statistics import median
import sys
from time import perf_counter_ns

import numpy as np

DIRECTORY = Path(__file__).resolve().parent
ROOT = DIRECTORY.parents[2]
PANEL = DIRECTORY.parent / "panel"
SCRIPTS = ROOT / "scripts"
sys.path[:0] = [str(PANEL), str(SCRIPTS)]


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def decode(words):
    return (np.asarray(words, dtype=np.uint32) << 16).view(np.float32).astype(np.float64)


def operand_sha(words):
    return sha256(words.astype("<u2", copy=False).tobytes()).hexdigest()


def stats(samples):
    if not samples or min(samples) <= 0:
        raise ValueError("expected positive timing samples")
    return {
        "p50": median(samples),
        "p95": sorted(samples)[ceil(.95 * len(samples)) - 1],
        "samples": samples,
    }


def timed_arms(arms, *, repeats, warmup, graph, verify=None):
    """Measure individually synchronized, interleaved arms. All durations are µs."""
    import torch

    if graph:
        stream = torch.cuda.Stream()
        graph_calls = {}
        for name, call in arms.items():
            call()
            torch.cuda.synchronize()
            program = torch.cuda.CUDAGraph()
            with torch.cuda.graph(program, stream=stream):
                output = call()

            def replay(program=program, output=output):
                program.replay()
                return output

            graph_calls[name] = replay
        arms = graph_calls

    device = {name: [] for name in arms}
    wall = {name: [] for name in arms}
    names = tuple(arms)
    start = torch.cuda.Event(enable_timing=True)
    stop = torch.cuda.Event(enable_timing=True)
    for rep in range(-warmup, repeats):
        shift = rep % len(names)
        order = names[shift:] + names[:shift]
        if (rep // len(names)) % 2:
            order = order[::-1]
        for name in order:
            torch.cuda.synchronize()
            t0 = perf_counter_ns()
            start.record()
            out = arms[name]()
            stop.record()
            stop.synchronize()
            elapsed = (perf_counter_ns() - t0) / 1000.
            if rep >= 0:
                wall[name].append(elapsed)
                device[name].append(1000. * start.elapsed_time(stop))
            del out

    if verify is not None:
        for name, arm in arms.items():
            verify(name, arm())

    def ratios(clock):
        return {arm: stats([a / b for a, b in zip(samples, clock["flash"])])
                for arm, samples in clock.items() if arm != "flash"}

    return {
        "event_us": {name: stats(samples) for name, samples in device.items()},
        "synchronized_wall_us": {name: stats(samples) for name, samples in wall.items()},
        "paired_event_ratio_to_flash": ratios(device),
        "paired_wall_ratio_to_flash": ratios(wall),
    }


def compare_words(q, k, v, outputs, *, directed):
    """Gold reference uses original BF16 words and treats each query head separately."""
    operands = tuple(map(decode, (q, k, v)))
    if directed:
        from kv_cert_reference import dense_reference_bounds, reference_error_bounds
        ref = dense_reference_bounds(*operands)
        errors = {name: reference_error_bounds(decode(words), ref)[1].tolist()
                  for name, words in outputs.items()}
        method = "independent exact integer dots and directed Decimal weights"
    else:
        query, keys, values = operands
        score = query @ keys.T / np.sqrt(query.shape[1])
        weight = np.exp(score - score.max(axis=1, keepdims=True))
        gold = (weight @ values) / weight.sum(axis=1, keepdims=True)
        scale = np.linalg.norm(values, axis=1).max()
        errors = {name: (np.linalg.norm(decode(words) - gold, axis=1) / (scale or 1.)).tolist()
                  for name, words in outputs.items()}
        method = "independent FP64 dense replay"
    if any(len(e) != 6 or not all(np.isfinite(e)) or max(e) >= .05 for e in errors.values()):
        raise ArithmeticError("a control head exceeds the 5% normalized L2 error limit")
    return {
        "method": method,
        "per_head_normalized_l2": errors,
        "packed_flash_words_differ_from_flash": np.count_nonzero(
            outputs["packed_flash"] != outputs["flash"]).item(),
        "packed_fused_words_differ_from_split_raw": np.count_nonzero(
            outputs["packed_fused"] != outputs["split_raw"]).item(),
    }


def run_case(case, args):
    from packed_exact import bf16_words, make_controls

    q, k, v, sealed, _ = case.operands()
    control = make_controls(q, k, v, sealed, packed_bits=args.bits, tile_rows=args.rows_per_tile,
                            raw_tile_rows=args.raw_rows_per_tile, warps=args.warps)
    words = control.verify_words()
    cfg = dict(repeats=args.repeats, warmup=args.warmup)
    def verify(name, result):
        if not np.array_equal(words[name], bf16_words(result)):
            raise ArithmeticError(f"{name} changed BF16 return during timing")

    results = {
        mode: timed_arms(control.calls(args.append), graph=(mode == "graph"), verify=verify, **cfg)
        for mode in args.mode
    }
    validation = compare_words(q, k, v, words, directed=args.directed)
    validation["packed_fused_words_differ_from_same_layout_raw"] = control.matched_raw_word_differences
    return {
        **case.provenance(),
        "operand_sha256_le_u16": dict(zip(("q", "k", "v"), map(operand_sha, (q, k, v)))),
        "sealed_prefill_rows": sealed,
        "ledger": control.ledger(),
        "verified_gpu_unpacked_bf16_words": k.size + v.size,
        "timing": results,
        "validation": validation,
        "return_words": {name: value.tolist() for name, value in words.items()},
    }


class GroupedNPZ:
    def __init__(self, path):
        self.path = path
        self.digest = digest(path)
        with np.load(path, allow_pickle=False) as data:
            self.q, self.k, self.v = (np.ascontiguousarray(data[name]) for name in ("q", "k", "v"))
            self.sealed = int(data["sealed"])

    def operands(self):
        return self.q, self.k, self.v, self.sealed, self.digest

    def provenance(self):
        return {"file": self.path.name, "capture_file_sha256": self.digest,
                "position": len(self.k) - 1}


def input_cases(inputs, manifest_sha, offsets):
    if manifest_sha:
        from cases import cases
        yield from cases(inputs, manifest_sha, offsets=offsets)
    else:
        paths = sorted(inputs.glob("*.npz")) if inputs.is_dir() else [inputs]
        yield from map(GroupedNPZ, paths)


def write(path, contents):
    payload = (json.dumps(contents, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if path.suffix == ".gz":
        payload = gzip.compress(payload, mtime=0)
    path.write_bytes(payload)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--manifest-sha")
    parser.add_argument("--offsets", type=int, nargs="+", default=(0, 36))
    parser.add_argument("--limit", type=int)
    parser.add_argument("--repeats", type=int, default=48)
    parser.add_argument("--warmup", type=int, default=12)
    parser.add_argument("--bits", type=int, choices=(3, 4), default=3)
    parser.add_argument("--rows-per-tile", type=int, choices=(64, 128, 256), default=64)
    parser.add_argument("--raw-rows-per-tile", type=int, choices=(64, 128, 256), default=128)
    parser.add_argument("--warps", type=int, choices=(4, 8), default=4)
    parser.add_argument("--mode", choices=("eager", "graph"), nargs="+", default=("graph",))
    parser.add_argument("--append", action="store_true")
    parser.add_argument("--directed", action="store_true")
    args = parser.parse_args()
    if args.repeats < 1 or args.warmup < 1 or (args.limit is not None and args.limit < 1):
        parser.error("repeats, warmup, and any case limit must be positive")
    if len(set(args.mode)) != len(args.mode):
        parser.error("timing modes must be distinct")

    import torch
    import triton
    from torch.nn.attention import SDPBackend, sdpa_kernel

    tracked_sources = [Path(__file__), DIRECTORY / "exponent_codec.py", DIRECTORY / "packed_exact.py"]
    if args.manifest_sha:
        tracked_sources.append(PANEL / "cases.py")
    if args.directed:
        tracked_sources.append(SCRIPTS / "kv_cert_reference.py")
    receipt = {
        "schema": 1,
        "device": torch.cuda.get_device_name(),
        "capability": torch.cuda.get_device_capability(),
        "torch": torch.__version__,
        "cuda": torch.version.cuda,
        "triton": triton.__version__,
        "native_flash_backend": "PyTorch Flash SDPA, GQA, BF16, query length 1",
        "optional_native_packages_present": {
            name: find_spec(name) is not None for name in ("flashinfer", "flash_attn")
        },
        "timing_scope": "resident attention with append" if args.append else "resident attention",
        "configuration": {
            "repeats": args.repeats, "warmup": args.warmup, "bits": args.bits,
            "rows_per_tile": args.rows_per_tile, "raw_rows_per_tile": args.raw_rows_per_tile,
            "warps": args.warps,
            "mode": args.mode, "manifest_sha256": args.manifest_sha,
            "offsets": args.offsets if args.manifest_sha else None,
        },
        "sources_sha256": {str(path.relative_to(ROOT)): digest(path) for path in tracked_sources},
        "cases": [],
    }

    with torch.inference_mode(), sdpa_kernel(SDPBackend.FLASH_ATTENTION):
        for case in input_cases(args.inputs, args.manifest_sha, args.offsets):
            row = run_case(case, args)
            receipt["cases"].append(row)
            summary = {mode: {name: round(x["p50"], 3) for name, x in result["event_us"].items()}
                       for mode, result in row["timing"].items()}
            print(case.provenance(), summary, flush=True)
            if args.limit and len(receipt["cases"]) == args.limit:
                break
    if not receipt["cases"]:
        raise ValueError("no inputs selected")
    write(args.output, receipt)


if __name__ == "__main__":
    main()
