#!/usr/bin/env python3
"""Replay fixed-order rounding with a blocked sample-space ridge factor."""

import argparse
import hashlib
import json
from pathlib import Path
from statistics import median

import numpy as np
import torch

from replay_tc_c2 import LEVELS, code, dense_suffix, margin_to_cell, timed


def sample_factor(x, ridge, block):
    """Columns j hold the solve for x_j using the suffix starting at j."""
    n, width = x.shape
    inverse = torch.eye(n, device=x.device, dtype=x.dtype) / ridge
    coefficient = torch.empty_like(x)
    for end in range(width, 0, -block):
        start = max(0, end - block)
        columns = x[:, start:end].flip(1)
        transformed = inverse @ columns
        gram = columns.T @ transformed
        gram.diagonal().add_(1)
        chol = torch.linalg.cholesky(gram)
        whitened = torch.linalg.solve_triangular(chol, transformed.T, upper=False).T
        coefficient[:, start:end] = (whitened / chol.diagonal()).flip(1)
        if start:
            inverse.addmm_(whitened, whitened.T, alpha=-1)
    return coefficient


def sample_round(x, weights, coefficient, audit=False):
    residual = weights.new_zeros((len(weights), len(x)))
    codes = torch.empty_like(weights, dtype=torch.int8)
    centers = torch.empty_like(weights) if audit else None
    for j in range(weights.shape[1]):
        center = weights[:, j] - residual @ coefficient[:, j]
        codes[:, j] = code(center)
        if audit:
            centers[:, j] = center
        residual += (codes[:, j].double() - weights[:, j])[:, None] * x[:, j]
    return (codes, centers) if audit else codes


def dense_factor(x, ridge):
    gram = x.T @ x
    gram.diagonal().add_(ridge)
    return torch.linalg.cholesky(gram.flip((0, 1))).flip((0, 1))


def dense_round(weights, factor, block, audit=False):
    acc = torch.zeros_like(weights)
    codes = torch.empty_like(weights, dtype=torch.int8)
    centers = torch.empty_like(weights) if audit else None
    d = weights.shape[1]
    for lo in range(0, d, block):
        hi = min(lo + block, d)
        for j in range(lo, hi):
            center = weights[:, j] + acc[:, j] / factor[j, j]
            codes[:, j] = code(center)
            if audit:
                centers[:, j] = center
            delta = codes[:, j].double() - weights[:, j]
            acc[:, j + 1:hi] -= delta[:, None] * factor[j, j + 1:hi]
        if hi < d:
            errors = codes[:, lo:hi].double() - weights[:, lo:hi]
            acc[:, hi:] -= errors @ factor[lo:hi, hi:]
    return (codes, centers) if audit else codes


@torch.inference_mode()
def run(args, path):
    with np.load(path, allow_pickle=False) as data:
        x = torch.tensor(data["activations"], device=args.device, dtype=torch.float64)
        weights = torch.tensor(data["weight"][:args.outputs], device=x.device, dtype=x.dtype)
    if args.rows is not None:
        x = x[:args.rows].contiguous()
    if not (len(x) and len(weights) and x.shape[1] == weights.shape[1]):
        raise ValueError("Empty or mismatched fixture")
    n, width = x.shape
    scale = weights.abs().amax(1, keepdim=True) / LEVELS
    weights /= torch.where(scale == 0, 1, scale)
    ridge = args.damping * float(x.square().sum()) / width
    if ridge <= 0:
        raise ValueError("The replay requires a positive ridge")
    old, plain_ms = timed(lambda: dense_suffix(x, weights, ridge, weights.new_empty((len(weights), 0))), x.device)
    ref, ref_ms = timed(lambda: dense_factor(x, ridge), x.device)
    truth, oracle_centers = dense_round(weights, ref, args.dense_block, audit=True)
    if not torch.equal(old, truth):
        raise AssertionError("Independent weight-space implementations disagree")
    del ref, old
    cases = []
    for mode, blocks in (("weight", [args.dense_block]), ("sample", args.blocks)):
        for block in blocks:
            builds, replays = [], []
            for attempt in range(args.repeats + 1):
                if mode == "weight":
                    factor, setup_ms = timed(lambda: dense_factor(x, ridge), x.device)
                    result, execute_ms = timed(lambda: dense_round(weights, factor, block), x.device)
                else:
                    factor, setup_ms = timed(lambda: sample_factor(x, ridge, block), x.device)
                    result, execute_ms = timed(lambda: sample_round(x, weights, factor), x.device)
                if not torch.equal(result, truth):
                    bad = torch.nonzero(result != truth)[0].tolist()
                    raise AssertionError(f"{mode} factor produced a different code at {bad}")
                if attempt:
                    builds.append(setup_ms)
                    replays.append(execute_ms)
            if mode == "weight":
                _, centers = dense_round(weights, factor, block, audit=True)
            else:
                _, centers = sample_round(x, weights, factor, audit=True)
            cases.append({
                "method": mode, "block": block,
                "setup_ms": median(builds), "round_ms": median(replays),
                "total_ms": median(a+b for a,b in zip(builds,replays,strict=True)),
                "setup_samples_ms": builds, "round_samples_ms": replays,
                "factor_bytes": factor.numel() * factor.element_size(),
                "max_abs_conditional_error_grid_units": float((centers - oracle_centers).abs().max()),
                "disagreed_codes": 0,
            })
            del factor, centers
    print(json.dumps({
        "trace": path.name, "samples": n, "width": width, "outputs": len(weights),
        "damping_fraction": args.damping, "ridge": ridge, "dtype": str(x.dtype),
        "device": str(x.device), "torch": torch.__version__, "repeats": args.repeats,
        "threads": torch.get_num_threads(), "grid": "round-to-even, clipped to [-3,3]",
        "verified_codes": truth.numel(), "codes_sha256": hashlib.sha256(truth.cpu().numpy().tobytes()).hexdigest(),
        "min_dense_margin_grid_units": float(margin_to_cell(oracle_centers, truth).min()),
        "unblocked_weight_space_ms_once": plain_ms, "first_weight_factor_ms": ref_ms,
        "methods": cases,
    }, allow_nan=False), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace", type=Path, nargs="+", required=True)
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    parser.add_argument("--blocks", type=int, nargs="+", default=[32, 128])
    parser.add_argument("--dense-block", type=int, default=128)
    parser.add_argument("--damping", type=float, default=0.02)
    parser.add_argument("--rows", type=int)
    parser.add_argument("--outputs", type=int, default=16)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    if min(*args.blocks, args.dense_block, args.outputs, args.repeats, args.threads) < 1 or args.damping <= 0 or (args.rows is not None and args.rows < 1):
        parser.error("Expected positive damping and counts")
    torch.set_num_threads(args.threads)
    torch.set_float32_matmul_precision("highest")
    for trace in args.trace:
        run(args, trace)
