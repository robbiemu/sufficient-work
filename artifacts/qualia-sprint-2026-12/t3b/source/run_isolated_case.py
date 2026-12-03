#!/usr/bin/env python3
"""Checkpoint the stock seed-37 k=5 panel audit before CUDA graph teardown."""

import argparse
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

import numpy as np
import torch

import replay_tc_t_cosine_validation_panels as replay


SEED = 37
K = 5
REPLAY_SHA256 = "6feb0e3a7f6655c53fa334010e769ffba7cfcfdd81710cd8f70e113a23cdb224"
SHORTLIST_SHA256 = "b053283825505e3f9cb9aafe6321490c4f33ad28b9f374b0e2517fbbbd140dec"
SPARK_SHA256 = "86cbe67dbb8479b5706ce5038c658537abfbe2ebab0092a66e05916452a72bc1"


def pinned_bytes(path, expected):
    data = path.read_bytes()
    if sha256(data).hexdigest() != expected:
        raise ValueError(f"pin mismatch for {path}")
    return data


def write_checkpoint(path, record):
    data = (json.dumps(record, indent=2, allow_nan=False) + "\n").encode()
    temporary = path.with_suffix(".tmp")
    with temporary.open("xb") as handle:
        handle.write(data)
        handle.flush()
        os.fsync(handle.fileno())
    temporary.replace(path)
    return sha256(data).hexdigest()


def ordered_digest(scores):
    ids = np.argsort(-scores.numpy(), kind="stable")[:K]
    return sha256(ids.astype("<i8").tobytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--cpu-reference", action="store_true")
    parser.set_defaults(warmup=3, capture_warmup=3, repeats=9, cached_fused=True)
    args = parser.parse_args()

    pinned_bytes(Path(replay.__file__), REPLAY_SHA256)
    pinned_bytes(Path(replay.shortlist.__file__), SHORTLIST_SHA256)
    pinned_bytes(args.digits, replay.t3.DIGITS_SHA256)
    published = Path(replay.__file__).resolve().parents[1] / "artifacts/tc_cosine_topk_spark.json.gz"
    evidence = json.loads(gzip.decompress(pinned_bytes(published, SPARK_SHA256)))
    spark = evidence["changing_validation_panels"]
    expected = next(row for row in spark["results"] if row["details"]["seed"] == SEED)
    expected_case = next(case for case in expected["cases"] if case["k"] == K)

    args.output_dir.mkdir()
    device = torch.device("cpu" if args.cpu_reference else "cuda")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    if device.type == "cuda" and (torch.cuda.device_count() != 1
                                 or not torch.cuda.get_device_name(0).startswith("NVIDIA A100")):
        raise RuntimeError("expected one NVIDIA A100")

    original_capture = replay.shortlist.capture
    original_audit = replay.audit_case
    retained = []

    def retain_capture(operation, *args, **kwargs):
        capture = original_capture(operation, *args, **kwargs)
        retained.append((operation, capture))
        return capture

    def checkpoint_case(fixture, timing_args, device, model, pool, panels, oracles, buffers,
                        k, cache, cache_setup_ms):
        checkpoint = replay.cosine.checkpoint_hash(fixture)
        reference = [(panel.name, panel.index_hash, ordered_digest(oracles[panel.name][0]))
                     for panel in panels]
        expected_reference = [(row["panel"], row["index_sha256"], row["ordered_cpu_fp64_ids_sha256"])
                              for row in expected_case["panels"]]
        if (k != K or fixture.name != expected["fixture"]
                or checkpoint != expected["checkpoint_sha256"]
                or fixture.details["split_sha256"] != expected["details"]["split_sha256"]
                or reference != expected_reference):
            raise ArithmeticError("fixture, split, panel, or CPU order differs from the published case")
        if any(ordered_digest(oracles[name][1]) != order for name, _, order in reference):
            raise ArithmeticError("eager FP32 ordered top-k differs from CPU FP64")

        cache_details = dict(build_wall_ms=cache_setup_ms, **replay.candidate_cache_bytes(cache, pool))
        record = dict(fixture=fixture.name, details=fixture.details, k=k,
                      checkpoint_sha256=checkpoint, panel_count=len(panels),
                      reference=[dict(panel=name, index_sha256=index, ordered_cpu_fp64_ids_sha256=order)
                                 for name, index, order in reference],
                      candidate_cache=cache_details,
                      validation_copy_bytes=sum(t.numel() * t.element_size() for t in buffers),
                      python=sys.version, torch=torch.__version__, numpy=np.__version__,
                      cuda=torch.version.cuda, device=device.type,
                      gpu=torch.cuda.get_device_name(0) if device.type == "cuda" else None,
                      dtype=str(replay.DTYPE), fp32_matmul_precision=torch.get_float32_matmul_precision(),
                      warmup=timing_args.warmup, capture_warmup=timing_args.capture_warmup,
                      repeats=timing_args.repeats, depth=replay.DEPTH, extras=replay.EXTRAS,
                      source_sha256=dict(replay=REPLAY_SHA256, shortlist=SHORTLIST_SHA256,
                                         spark=SPARK_SHA256, digits=replay.t3.DIGITS_SHA256))
        write_checkpoint(args.output_dir / "reference.json", record)
        print("T3B_REFERENCE_MATCH", flush=True)

        if device.type == "cuda":
            case = original_audit(fixture, timing_args, device, model, pool, panels, oracles,
                                  buffers, k, cache, cache_setup_ms)
            record["case"] = case
            matching = (not case["graph_id_mismatches_vs_eager_fp32"]
                        and not case["graph_id_mismatches_vs_cpu_fp64"])
            complete = matching and len(retained) == 2 + 2 * len(replay.EXTRAS)
        else:
            complete = True
        result_sha256 = write_checkpoint(args.output_dir / "case.json", record)
        write_checkpoint(args.output_dir / "status.json", {
            "checkpoint_complete": complete,
            "scope": "stock_cuda_graph_case" if device.type == "cuda" else "cpu_reference_only",
            "case_sha256": result_sha256,
            "retained_graphs": len(retained),
        })
        print(f"T3B_CHECKPOINT_WRITTEN complete={complete} sha256={result_sha256}", flush=True)
        # This disposable process owns the device context. All measured operations and the
        # durable writes are complete, and Python must not tear down the CUDA graphs here.
        os._exit(0 if complete else 1)

    replay.KS = (K,)
    replay.shortlist.capture = retain_capture
    replay.audit_case = checkpoint_case
    with torch.no_grad():
        replay.evaluate(np.loadtxt(args.digits, delimiter=","), SEED, device, args)
    raise AssertionError("the checkpoint boundary did not run")


if __name__ == "__main__":
    main()
