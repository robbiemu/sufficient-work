#!/usr/bin/env python3
"""Capture actual greedy queries from the pinned seventh and middle prompt sets."""
import argparse
import importlib.metadata
import json
import platform
from pathlib import Path

import mlx.core as mx
import numpy as np

import capture_kv_fresh_continuations as fresh
from capture_kv_decoder_traces import CHECKPOINT_SHA256, QwenAttentionInputs
from diagnose_kv_generated_anchor_tokens import inference
from prepare_kv_decoder_prompts import MODEL_ID, MODEL_REVISION, sha256_file, verify_files, write_json


def pinned_sources(cases):
    rows = []
    for manifest_path, tokens, context, target in cases:
        pin = json.loads(manifest_path.read_bytes())
        assert (pin["model"], pin["revision"]) == (MODEL_ID, MODEL_REVISION)
        for row in pin["prompts"]:
            if row["id"] != target:
                continue
            path = tokens / row["id"] / "token_ids.npy"
            ids = np.load(path, allow_pickle=False)
            assert ids.dtype == np.dtype("<u4") and ids.ndim == 1
            assert fresh.digest(ids) == row["token_ids_sha256_le_u32"]
            spec = dict(id=row["id"], workload=row["workload"], cohort=f"{context}-pinned-source",
                        split="evaluation", length=len(ids), token_ids_sha256_le_u32=fresh.digest(ids))
            rows.append((spec, ids, context, sha256_file(manifest_path)))
    assert len(rows) == len(cases), "each planned prompt must be present once"
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("checkpoint", "seventh_manifest", "seventh_tokens", "middle_manifest",
                 "middle_tokens", "output", "manifest"):
        p.add_argument(name, type=Path)
    p.add_argument("--generated", type=int, default=64)
    p.add_argument("--middle", action="store_true")
    args = p.parse_args()
    if args.generated < 16 or args.generated > 128:
        p.error("choose 16 to 128 greedy queries")
    planned = [
        (args.seventh_manifest, args.seventh_tokens, 32768, "pg19-test-28988-32768"),
        (args.seventh_manifest, args.seventh_tokens, 32768, "ruler-niah_multikey_1-seed-36-32768"),
    ]
    if args.middle:
        planned += [
            (args.middle_manifest, args.middle_tokens, size, name)
            for size in (16384, 24576)
            for name in (f"pg19-test-26239-{size}", f"ruler-niah_multikey_1-seed-40-{size}")
        ]
    inputs = pinned_sources(planned)
    verify_files(args.checkpoint, CHECKPOINT_SHA256)
    assert mx.is_available(mx.gpu)
    mx.set_default_device(mx.gpu)
    model = QwenAttentionInputs(args.checkpoint)
    fresh.QUERY_OFFSETS = tuple(range(4))
    short = inputs[0][1][:29]
    short_gen, terminal, _ = fresh.greedy(mx, model, short)
    observed = short_gen + ([terminal] if terminal is not None else [])
    cached_reference = inference(model, short, len(observed), use_cache=True)
    if observed != cached_reference:
        raise ArithmeticError(f"Cached wrapper gave {observed}, independent cached driver gave {cached_reference}")
    uncached_reference = inference(model, short, len(observed), use_cache=False)
    fresh.QUERY_OFFSETS = tuple(range(args.generated))
    metadata = dict(
        model=MODEL_ID, revision=MODEL_REVISION, checkpoint_sha256=CHECKPOINT_SHA256,
        kind="actual greedy post-RoPE decoder continuations from pinned prompt prefixes",
        device=mx.device_info()["device_name"], macos=platform.mac_ver()[0],
        python=platform.python_version(), mlx=importlib.metadata.version("mlx"), numpy=np.__version__,
        source_sha256=sha256_file(Path(__file__)), greedy_driver_sha256=sha256_file(Path(fresh.__file__)),
        decoder_sha256=sha256_file(Path(fresh.__file__).with_name("capture_kv_decoder_traces.py")),
        requested_generated=args.generated,
        short_check={"wrapper_cached": observed, "independent_cached": cached_reference,
                     "whole_prefix_uncached": uncached_reference}, layers=list(fresh.CAPTURE_LAYERS),
        primary_offsets=[i for i in (0, 1, 3, 7, 15, 23, 31, 39, 47, 55, 63) if i < args.generated],
        prompts=[]
    )
    for prompt, source, context, pin_sha in inputs:
        fresh.PREFILL_LIMIT = context - args.generated
        row = fresh.capture_prompt(mx, model, args.output, prompt, source)
        row["nominal_context"] = context
        row["source_manifest_sha256"] = pin_sha
        row["token_ids_sha256_le_u32"] = fresh.digest(np.load(args.output / row["id"] / "token_ids.npy",
                                                               allow_pickle=False))
        row["operand_sha256_le_u16"] = {}
        for name in row["layer_file_sha256"]:
            layer = str(int(Path(name).stem.split("_")[-1]))
            with np.load(args.output / row["id"] / name, allow_pickle=False) as arrays:
                row["operand_sha256_le_u16"][layer] = {field: fresh.digest(arrays[field])
                                                       for field in ("q", "k", "v")}
        metadata["prompts"].append(row)
        write_json(args.manifest, metadata)


if __name__ == "__main__":
    main()
