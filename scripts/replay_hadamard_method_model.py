#!/usr/bin/env python3
"""Replay frozen activation policies at the same four Qwen projections."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import torch
from torch.nn import functional as F
from transformers import AutoModelForCausalLM

from capture_hadamard_layers import CHECKPOINT_SHA256, REVISION, sha256_file
from replay_hadamard_atom_quarot import atom_quantize_reordered, backend_quantize, quarot_factor, quarot_rotate, source_quantize
from replay_hadamard_flatquant_comparison import numpy_kron_matmul
from replay_hadamard_model_policy import aggregate, document_scores, log_probabilities, projection_replacements
from replay_hadamard_practical import WIDTH, quantized_groups
from replay_hadamard_signs import walsh


class ComparisonLinear(torch.nn.Module):
    def __init__(self, folded_weight, bias, transform, quantize):
        super().__init__()
        self.register_buffer("weight", torch.from_numpy(folded_weight.astype(np.float32)))
        self.register_buffer("bias", bias)
        self.transform = transform
        self.quantize = quantize

    def forward(self, inputs):
        rows = inputs.reshape(-1, inputs.shape[-1]).detach().numpy()
        decoded = self.quantize(self.transform(rows))
        return F.linear(torch.from_numpy(decoded.astype(np.float32)).reshape(inputs.shape), self.weight, self.bias)


def grouped_a4(rows, alpha):
    groups = rows.astype(np.float32).reshape(-1, WIDTH)
    peak = np.max(abs(groups), axis=-1, keepdims=True)
    quantized, _ = quantized_groups(groups, peak, alpha)
    return quantized.reshape(rows.shape)


def flatquant_a4(rows, clip):
    if len(clip) == 1:
        return grouped_a4(rows, float(clip[0]))
    groups = rows.astype(np.float32)
    positive = np.maximum(groups.max(axis=-1, keepdims=True), np.float32(0)) * clip[0]
    negative = np.maximum(-groups.min(axis=-1, keepdims=True), np.float32(0)) * clip[1]
    step = np.maximum(positive, negative) / np.float32(7)
    safe = np.where(step > 0, step, np.float32(1))
    return np.rint(groups / safe).clip(-8, 7).astype(np.float64) * step


def make_module(original, policy):
    weights = original.weight.detach().numpy().astype(np.float64)
    channels = weights.shape[1]
    kind = policy["kind"]
    if kind == "walsh":
        signs = np.asarray(policy["signs"], dtype=np.int64)
        permutation = policy.get("permutation")
        permutation = None if permutation is None else np.asarray(permutation, dtype=np.int64)
        scale = policy.get("scale")
        scale = 1.0 if scale is None else np.asarray(scale, dtype=np.float64)

        def rotate(rows):
            blocks = rows.reshape(len(rows), -1, WIDTH)
            if permutation is not None:
                blocks = np.take_along_axis(blocks, np.broadcast_to(permutation, blocks.shape), axis=-1)
            return (walsh(blocks * signs) / np.sqrt(WIDTH)).reshape(rows.shape)

        def transform(rows):
            return rotate(rows / scale)

        folded = rotate(weights * scale)

        def quantize(rows):
            return grouped_a4(rows, policy["alpha"])

    elif kind == "atom":
        order = np.asarray(policy["order"], dtype=np.int64)

        def transform(rows):
            return rows[:, order]

        folded = transform(weights)

        def quantize(rows):
            return atom_quantize_reordered(rows, keepers=policy["keepers"], matched_backend=policy["matched_backend"])

    elif kind == "quarot":
        factor = quarot_factor(channels)

        def transform(rows):
            return quarot_rotate(rows, factor)

        folded = transform(weights)

        def quantize(rows):
            pack = backend_quantize if policy["matched_backend"] else source_quantize
            return pack(rows, policy["quant_width"])

    elif kind == "flatquant":
        left, right, scale = (np.asarray(policy[name], dtype=np.float64) for name in ("left", "right", "scale"))
        clip = np.asarray(policy["clip"], dtype=np.float32)

        def transform(rows):
            return numpy_kron_matmul(rows * scale, left, right)

        folded = numpy_kron_matmul(weights / scale, np.linalg.inv(left).T, np.linalg.inv(right).T)

        def quantize(rows):
            return flatquant_a4(rows, clip)

    else:
        raise ValueError(f"unknown projection transform {kind}")

    # Check the calibration-independent weight fold before applying the quantizer.
    probes = np.random.default_rng(1327).standard_normal((4, channels))
    np.testing.assert_allclose(transform(probes) @ folded.T, probes @ weights.T, rtol=1e-9, atol=1e-9)
    return ComparisonLinear(folded, original.bias, transform, quantize)


def model_replay(model, methods, windows, names, prefix, count, batch_documents):
    originals = {name: model.get_submodule(name) for name in names}
    arms = {key: {name: make_module(originals[name], arm[name]) for name in names} for key, arm in methods.items()}
    scores = {key: [] for key in ("fp32", *arms)}
    elapsed = dict.fromkeys(scores, 0.0)
    with torch.inference_mode():
        for start in range(0, len(windows), batch_documents):
            batch = windows[start:start + batch_documents]
            inputs = torch.from_numpy(batch[:, :-1].copy())
            targets = torch.from_numpy(batch[:, prefix + 1:].copy())
            begin = perf_counter()
            reference = log_probabilities(model, inputs, count)
            ref_top1, ref_probs = reference.argmax(-1), reference.exp()
            scores["fp32"].append(document_scores(reference, targets, reference, ref_probs, ref_top1))
            elapsed["fp32"] += perf_counter() - begin
            for key, modules in arms.items():
                begin = perf_counter()
                with projection_replacements(model, originals, modules):
                    prediction = log_probabilities(model, inputs, count)
                scores[key].append(document_scores(prediction, targets, reference, ref_probs, ref_top1))
                del prediction
                elapsed[key] += perf_counter() - begin
            del reference, ref_probs
            print(f"Scored {start + len(batch)} of {len(windows)} documents", flush=True)
    return scores, elapsed


def paired_nll_intervals(documents, anchor="dyadic", replicates=10000):
    """Bootstrap paired document deltas within each fixed evaluation domain."""
    methods = tuple(documents[0]["policies"])
    if anchor not in methods:
        return {}
    rng = np.random.default_rng(45739)
    domain_bootstraps, results = {}, {}
    for domain in ("prose", "code"):
        values = np.asarray([[doc["policies"][key]["mean_nll"] - doc["policies"][anchor]["mean_nll"]
                              for key in methods] for doc in documents if doc["domain"] == domain])
        sampled = rng.integers(0, len(values), size=(replicates, len(values)))
        domain_bootstraps[domain] = np.column_stack([values[sampled, i].mean(axis=1) for i in range(len(methods))])
    pooled = (domain_bootstraps["prose"] + domain_bootstraps["code"]) / 2
    for group, values in {**domain_bootstraps, "pooled_equal_domain_weight": pooled}.items():
        interval = np.quantile(values, (0.025, 0.975), axis=0).T
        results[group] = {key: bounds.tolist() for key, bounds in zip(methods, interval)}
    return {"anchor": anchor, "replicates": replicates, "intervals": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("fresh", "checkpoint", "policies", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--batch-documents", type=int, default=12)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--method", action="append", help="Evaluate selected arms plus the reference")
    parser.add_argument("--documents-per-domain", type=int, help="Optional prefix for a small smoke run")
    args = parser.parse_args()
    if args.batch_documents < 1 or args.threads < 1 or (args.documents_per_domain is not None and args.documents_per_domain < 1):
        parser.error("batch size, threads, and optional document count must be positive")
    policy_report = json.loads(args.policies.read_text())
    fixture_sha = sha256_file(args.fresh)
    if policy_report["fresh_sha256"] != fixture_sha:
        raise ValueError("policies belong to a different evaluation fixture")
    methods = policy_report["methods"]
    if args.method:
        methods = {key: methods[key] for key in dict.fromkeys(("reference", *args.method))}
    for name, digest in CHECKPOINT_SHA256.items():
        if sha256_file(args.checkpoint / name) != digest:
            raise ValueError(f"checkpoint digest mismatch for {name}")
    with np.load(args.fresh, allow_pickle=False) as fixture:
        metadata = json.loads(str(fixture["metadata_json"]))
        windows = fixture["token_windows"]
        names = tuple(map(str, fixture["projection_names"]))
        documents = {row["id"]: row["domain"] for row in metadata["documents"]}
        ids = fixture["window_doc_ids"]
    if (metadata["revision"] != REVISION or metadata["original_sha256"] != policy_report["original_sha256"]
            or any(set(arm) != set(names) for arm in methods.values())):
        raise ValueError("projection policies or fixture do not match the pinned checkpoint")
    if "reference" not in methods or "fp32" in methods:
        raise ValueError("expected a named seed-search reference in addition to the built-in FP32 arm")
    domains = np.asarray([documents[doc] for doc in ids])
    prefix = 48
    count = 12
    if windows.dtype != np.int64 or windows.shape != (len(ids), prefix + count + 1):
        raise ValueError("expected a complete 61-token window per document")
    if args.documents_per_domain:
        use = np.concatenate([np.flatnonzero(domains == domain)[:args.documents_per_domain] for domain in ("prose", "code")])
        windows, ids, domains = windows[use], ids[use], domains[use]
    torch.set_num_threads(args.threads)
    torch.set_float32_matmul_precision("highest")
    model = AutoModelForCausalLM.from_pretrained(
        args.checkpoint, dtype=torch.float32, local_files_only=True,
        use_safetensors=True, attn_implementation="eager",
    ).eval()
    scores, elapsed = model_replay(model, methods, windows, names, prefix, count, args.batch_documents)
    summary, docs = aggregate(scores, ids, domains, count)
    report = {"fresh_sha256": fixture_sha, "policies_sha256": sha256_file(args.policies),
              "checkpoint_revision": REVISION, "scored_positions": list(range(prefix, prefix + count)),
              "replaced_projections": names, "summary": summary, "documents": docs,
              "paired_nll_bootstrap_95_percent": paired_nll_intervals(docs),
              "seconds_by_forward": elapsed, "torch_threads": torch.get_num_threads()}
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
