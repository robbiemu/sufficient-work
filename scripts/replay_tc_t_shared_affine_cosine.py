#!/usr/bin/env python3
"""Check cosine score bounds on two shared affine blocks of a public Qwen checkpoint."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import random

import pyarrow.parquet as pq
import torch
import torch.nn.functional as F
import transformers
from transformers import AutoModelForCausalLM, AutoTokenizer

from capture_hadamard_layers import CHECKPOINT_SHA256, MODEL_ID, REVISION, sha256_file


def token_windows(parquet, tokenizer, seed, tokens, count):
    text = pq.read_table(parquet, columns=["text"]).column(0).to_pylist()
    eligible = [i for i, value in enumerate(text) if value and len(value.strip()) >= 5 * tokens]
    random_source = random.Random(seed)
    random_source.shuffle(eligible)
    windows = []
    for index in eligible:
        sequence = tokenizer.encode(text[index], add_special_tokens=False)
        if len(sequence) < tokens + 1:
            continue
        start = random_source.randrange(len(sequence) - tokens)
        windows.append(sequence[start : start + tokens + 1])
        if len(windows) == count:
            return torch.tensor(windows, dtype=torch.long)
    raise ValueError(f"Only {len(windows)} eligible windows for tokens={tokens}")


def observed_blocks(model, modules, tokens, device, batch_size):
    """Capture actual activations and loss cotangents for disjoint batches."""
    weights = tuple(module.weight for module in modules)
    captures = {}
    observations = [[] for _ in modules]
    verification = []

    def capture(index):
        def save(_module, inputs, output):
            captures[index] = (inputs[0].detach(), output)
        return save

    handles = [module.register_forward_hook(capture(i)) for i, module in enumerate(modules)]
    try:
        for start in range(0, len(tokens), batch_size):
            captures.clear()
            batch = tokens[start : start + batch_size].to(device)
            logits = model(input_ids=batch[:, :-1], use_cache=False).logits.float()
            losses = F.cross_entropy(logits.transpose(1, 2), batch[:, 1:], reduction="none").mean(1)
            if start == 0:
                explicit = torch.autograd.grad(losses[0], weights, retain_graph=True)
            outputs = tuple(captures[i][1] for i in range(len(modules)))
            cotangents = torch.autograd.grad(losses.sum(), outputs)
            for index, cotangent in enumerate(cotangents):
                activations = captures[index][0].to(torch.float64)
                cotangent = cotangent.detach().to(torch.float64)
                if start == 0:
                    contracted = cotangent[0].T @ activations[0]
                    reference = explicit[index].to(torch.float64)
                    error = float(torch.linalg.vector_norm(contracted - reference) /
                                  torch.linalg.vector_norm(reference))
                    if error > 5e-5:
                        raise RuntimeError(f"Layer {index} explicit gradient mismatch: {error:g}")
                    verification.append(error)
                observations[index].append((activations, cotangent))
    finally:
        for handle in handles:
            handle.remove()
    return [
        (torch.cat([a for a, _ in block]), torch.cat([d for _, d in block]))
        for block in observations
    ], verification


def contract_block(activations, deltas, validation_rows, with_projector):
    a, d = activations[:validation_rows], deltas[:validation_rows]
    direction = torch.einsum("vto,vti->oi", d, a) / validation_rows
    a, d = activations[validation_rows:], deltas[validation_rows:]
    injection = a @ direction.T
    dots = (d * injection).sum(dim=(1, 2))
    gram = a @ a.transpose(1, 2)
    grad_sq = (gram * (d @ d.transpose(1, 2))).sum(dim=(1, 2)).clamp_min(0)
    fro_sq = direction.square().sum()
    audit = {}
    if with_projector:
        # Reject ill-conditioned samples rather than understating the direction
        # projection when a token-span mode is hard to resolve.
        eig = torch.linalg.eigvalsh(gram)
        good = eig[:, 0] > 1e-9 * eig[:, -1]
        projection_sq = torch.full_like(dots, float(fro_sq))
        if good.any():
            factor = torch.linalg.cholesky(gram[good])
            solved = torch.cholesky_solve(injection[good], factor)
            projection_sq[good] = (injection[good] * solved).sum(dim=(1, 2)).clamp_min(0)
            selected = torch.nonzero(good, as_tuple=True)[0][:2]
            for index in selected:
                basis, _ = torch.linalg.qr(a[index].T, mode="reduced")
                reference = (direction @ basis).square().sum()
                relative = float((projection_sq[index] - reference).abs() /
                                 fro_sq.clamp_min(torch.finfo(fro_sq.dtype).tiny))
                if relative > 5e-8:
                    raise RuntimeError(f"Token projection disagrees with explicit orthobasis: {relative:g}")
        audit = {
            "well_conditioned_rows": int(good.sum()),
            "min_eigenvalue_ratio": float((eig[:, 0] / eig[:, -1]).min()),
            "median_projection_to_direction_sq": float((projection_sq / fro_sq).median()),
        }
    else:
        projection_sq = torch.full_like(dots, float(fro_sq))
    return dots, grad_sq, projection_sq, float(fro_sq), audit


def order(values, reverse_ids=False):
    return sorted(range(len(values)), key=lambda i: (-values[i], -i if reverse_ids else i))


def norm_queries(numerators, gold_scores, norm_floors, k):
    """Query count with information limited to exact dots and one-sided norm floors."""
    pos = [i for i, num in enumerate(numerators) if num > 0]
    zeros = sum(num == 0 for num in numerators)
    if k < len(pos):
        rows, wanted, sign = pos, k, 1
    elif k > len(pos) + zeros:
        rows = [i for i, num in enumerate(numerators) if num < 0]
        wanted, sign = len(numerators) - k, -1
    else:
        return 0
    if not wanted or wanted == len(rows):
        return 0
    cutoff = sorted((sign * gold_scores[i], -sign * i) for i in rows)[-wanted]
    # A tiny fixed padding is conservative for the counting experiment. The
    # exact real query-count theorem uses the unpadded endpoint with its ID.
    return sum(
        (sign * numerators[i] / norm_floors[i] + 1e-10, -sign * i) >= cutoff
        for i in rows
    )


def run_case(model, modules, tokenizer, args, device, tokens, seed):
    values = token_windows(args.text, tokenizer, seed, tokens, args.rows + args.validation_rows)
    observed, autograd_error = observed_blocks(model, modules, values, device, args.batch_size)
    unread = contract_block(*observed[0], args.validation_rows, True)
    read = contract_block(*observed[1], args.validation_rows, False)
    residual, unread_sq, projected_sq, unread_direction_sq, projection_audit = unread
    head_dot, head_sq, _, read_direction_sq, _ = read
    mean_norm = math.sqrt(unread_direction_sq + read_direction_sq)
    gradient_sq = head_sq + unread_sq
    numerator = head_dot + residual
    scores = numerator / gradient_sq.sqrt() / mean_norm
    partial = head_dot / head_sq.sqrt() / mean_norm
    plain_floor = (head_sq + residual.square() / unread_direction_sq).sqrt()
    projected_floor = (head_sq + residual.square() / projected_sq.clamp_min(1e-300)).sqrt()
    if float(((projected_floor.square() - gradient_sq) / gradient_sq).max()) > 5e-8:
        raise RuntimeError("Projected floor exceeds explicit norm")
    joint_upper = (partial.clamp_min(0).square() + projected_sq / mean_norm**2).sqrt()
    if float((scores - joint_upper).max()) > 5e-8:
        raise RuntimeError("Joint upper bound excludes an observed cosine")
    ranks = order(scores.tolist())
    head_ranks = order(partial.tolist())
    cases = []
    for k in (1, 4, 8, 16):
        if k >= args.rows:
            continue
        anchors = tuple(head_ranks[:k])
        cutoff = min(float(scores[i]) for i in anchors)
        outside = torch.ones(args.rows, dtype=torch.bool, device=device)
        outside[list(anchors)] = False
        ruled_out = outside & (joint_upper < cutoff - 1e-8)
        remaining_ids = [i for i in ranks if not bool(ruled_out[i])]
        if remaining_ids[:k] != ranks[:k]:
            raise RuntimeError("The anchor screen dropped an actual top-k row")
        cases.append({
            "k": k,
            "head_prefix_overlap": len(set(anchors).intersection(ranks[:k])),
            "kth_cosine": float(scores[ranks[k - 1]]),
            "kth_margin": float(scores[ranks[k - 1]] - scores[ranks[k]]),
            "plain_norm_queries": norm_queries(
                numerator.tolist(), (scores * mean_norm).tolist(), plain_floor.tolist(), k,
            ),
            "projected_norm_queries": norm_queries(
                numerator.tolist(), (scores * mean_norm).tolist(), projected_floor.tolist(), k,
            ),
            "joint_pruned_without_full_numerator": int(ruled_out.sum()),
            "topk": ranks[:k],
        })
    return {
        "tokens": tokens,
        "seed": seed,
        "windows_sha256": hashlib.sha256(values.numpy().tobytes()).hexdigest(),
        "explicit_autograd_relative_error_by_layer": autograd_error,
        "projection_audit": projection_audit,
        "max_joint_upper_violation": max(0.0, float((scores - joint_upper).max())),
        "cases": cases,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", type=Path, required=True)
    parser.add_argument("--text", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--device", default="cuda")
    parser.add_argument("--rows", type=int, default=64)
    parser.add_argument("--validation-rows", type=int, default=8)
    parser.add_argument("--batch-size", type=int, default=4)
    parser.add_argument("--tokens", type=int, nargs="+", default=[16, 32, 64])
    parser.add_argument("--seeds", type=int, nargs="+", default=[13, 41])
    args = parser.parse_args()
    if min(args.rows, args.validation_rows, args.batch_size, *args.tokens) < 1:
        parser.error("row, batch, and token counts must be positive")
    for name, expected in CHECKPOINT_SHA256.items():
        if sha256_file(args.checkpoint / name) != expected:
            raise RuntimeError(f"Pinned model file differs: {name}")
    device = torch.device(args.device)
    torch.set_float32_matmul_precision("highest")
    tokenizer = AutoTokenizer.from_pretrained(args.checkpoint, local_files_only=True)
    model = AutoModelForCausalLM.from_pretrained(
        args.checkpoint, local_files_only=True, attn_implementation="eager", dtype=torch.float32,
    ).eval().to(device)
    for parameter in model.parameters():
        parameter.requires_grad_(False)
    layers = model.model.layers
    layer_ids = (len(layers) - 2, len(layers) - 1)
    modules = tuple(layers[index].mlp.down_proj for index in layer_ids)
    for module in modules:
        module.weight.requires_grad_(True)
    results = {
        "script_sha256": sha256_file(Path(__file__)),
        "text_sha256": sha256_file(args.text),
        "model": MODEL_ID,
        "revision": REVISION,
        "layer_ids": layer_ids,
        "layer_blocks": "mlp.down_proj.weight",
        "torch": torch.__version__,
        "transformers": transformers.__version__,
        "device": str(device),
        "model_dtype": str(model.dtype),
        "contraction_dtype": "float64",
        "candidates": args.rows,
        "validation_rows": args.validation_rows,
        "batch_size": args.batch_size,
        "results": [],
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    for tokens in args.tokens:
        for seed in args.seeds:
            result = run_case(model, modules, tokenizer, args, device, tokens, seed)
            results["results"].append(result)
            args.output.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
