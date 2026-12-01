#!/usr/bin/env python3
"""Run frozen projection A4 policies in teacher-forced Qwen FP32 inference.

Use a fixture from capture_hadamard_corpus.py and a frozen policy report from
replay_hadamard_practical.py. The replay applies dequantized activations to
float32 folded weights at every position in each window. It scores the twelve
designated token positions against the unmodified model and the next token.

    python scripts/replay_hadamard_model_policy.py FIXTURE \
        --checkpoint CHECKPOINT --policies POLICY_REPORT --output MODEL_REPORT \
        --split val
"""

from __future__ import annotations

import argparse
from contextlib import contextmanager
import hashlib
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import torch
import transformers
from torch.nn import functional as F
from transformers import AutoModelForCausalLM

from capture_hadamard_layers import CHECKPOINT_SHA256, MODEL_ID, REVISION, sha256_file
from replay_hadamard_practical import Q, WIDTH, prepared_groups, quantized_groups
from replay_hadamard_signs import walsh


class FrozenA4Linear(torch.nn.Module):
    def __init__(self, folded_weight, bias, signs, alpha):
        super().__init__()
        self.register_buffer("folded_weight", folded_weight)
        self.register_buffer("bias", bias)
        self.signs = signs
        self.alpha = alpha

    def forward(self, inputs):
        rows = inputs.reshape(-1, inputs.shape[-1]).detach().numpy()
        _, groups, peak = prepared_groups(rows, self.signs)
        dequantized, _ = quantized_groups(groups, peak, self.alpha)
        # A binary32 scale times a four-bit integer is exact in binary64.
        # Widen-then-cast therefore gives the binary32 dequantization product.
        rotated = torch.from_numpy(dequantized.astype(np.float32).reshape(inputs.shape))
        return F.linear(rotated, self.folded_weight, self.bias)


def load_fixture(path, split, docs_per_domain):
    with path.open("rb") as source:
        digest = hashlib.sha256()
        for chunk in iter(lambda: source.read(4 * 1024 * 1024), b""):
            digest.update(chunk)
        source.seek(0)
        with np.load(source, allow_pickle=False) as fixture:
            metadata = json.loads(fixture["metadata_json"].item())
            if metadata["model_id"] != MODEL_ID or metadata["revision"] != REVISION:
                raise ValueError("Fixture and checkpoint revisions must agree")
            names = tuple(map(str, fixture["projection_names"]))
            windows = fixture["token_windows"]
            ids, splits, domains = (fixture[f"window_{key}"] for key in ("doc_ids", "splits", "domains"))
    positions = metadata["prefix_tokens"]
    targets = metadata["rows_per_document"]
    if windows.dtype != np.int64 or windows.shape != (len(ids), positions + targets + 1):
        raise ValueError("Fixture windows must include each prefix, scored token and final next-token target")
    if len(ids) != len(splits) or len(ids) != len(domains) or len(set(ids)) != len(ids):
        raise ValueError("Fixture window metadata must contain one unique parent per window")

    selected = []
    for domain in ("prose", "code"):
        eligible = np.flatnonzero((splits == split) & (domains == domain))
        count = len(eligible) if docs_per_domain is None else docs_per_domain
        if not 0 < count <= len(eligible):
            raise ValueError(f"Expected at least {count} documents for {split}/{domain}")
        selected.extend(eligible[:count])
    return names, windows[selected], ids[selected], domains[selected], positions, targets, digest.hexdigest()


def plan_variants(report, names, variants):
    projections = report["projections"]
    if set(projections) != set(names) or report.get("width", WIDTH) != WIDTH or report.get("q", Q) != Q:
        raise ValueError("Policy report and fixture projection names, group width, and levels must agree")

    parameters = {}
    settings = {}
    for variant in variants:
        parameters[variant] = {}
        settings[variant] = {}
        for name in names:
            projection = projections[name]
            policy_key = projection["deployed"] if variant == "deployed" else variant
            policy = projection["policies"][policy_key]
            signs = np.asarray(policy["signs"])
            alpha = float(policy["alpha"])
            if signs.shape != (WIDTH,) or not np.isin(signs, (-1, 1)).all() or not 0 < alpha <= 1:
                raise ValueError(f"Invalid signs or clipping coefficient for {name}/{policy_key}")
            parameters[variant][name] = (signs.astype(np.int64), alpha)
            settings[variant][name] = {"policy": policy_key, "alpha": alpha, "mask": policy.get("mask")}
    return parameters, settings


def fold_variants(originals, parameters):
    for module in originals.values():
        if not isinstance(module, torch.nn.Linear) or module.in_features % WIDTH:
            raise ValueError("A4 policies require linear projections with whole Walsh blocks")
        if module.weight.device.type != "cpu" or module.weight.dtype != torch.float32:
            raise ValueError("A4 policy replay requires float32 CPU projection weights")

    variants = {}
    weights = {}
    modules = {}
    for variant, policies in parameters.items():
        replacements = {}
        for name, (signs, alpha) in policies.items():
            weight_key = (name, signs.tobytes())
            original = originals[name]
            if weight_key not in weights:
                weight = original.weight.detach().numpy()
                rotated = walsh(weight.reshape(len(weight), -1, WIDTH) * signs) / np.sqrt(WIDTH)
                folded = np.ascontiguousarray(rotated.reshape(weight.shape), dtype=np.float32)
                weights[weight_key] = torch.from_numpy(folded)
            module_key = (weight_key, alpha)
            if module_key not in modules:
                bias = original.bias.detach() if original.bias is not None else None
                modules[module_key] = FrozenA4Linear(weights[weight_key], bias, signs, alpha)
            replacements[name] = modules[module_key]
        variants[variant] = replacements
    return variants


@contextmanager
def projection_replacements(model, originals, replacements):
    try:
        for name, module in replacements.items():
            model.set_submodule(name, module)
        yield
    finally:
        for name, module in originals.items():
            model.set_submodule(name, module)


def log_probabilities(model, inputs, scored_tokens):
    logits = model(input_ids=inputs, logits_to_keep=scored_tokens, use_cache=False).logits
    if logits.dtype != torch.float32 or logits.shape[:2] != (len(inputs), scored_tokens):
        raise RuntimeError("Model output does not match the requested float32 token logits")
    return torch.log_softmax(logits, dim=-1, dtype=torch.float64)


def document_scores(log_probs, targets, ref_log_probs, ref_probs, ref_top1):
    nll = -log_probs.gather(-1, targets.unsqueeze(-1)).squeeze(-1)
    if log_probs is ref_log_probs:
        top1 = ref_top1
        kl = torch.zeros_like(nll)
    else:
        top1 = log_probs.argmax(dim=-1)
        # This arm's vocabulary-size log probabilities are released after scoring.
        kl = log_probs.neg_().add_(ref_log_probs).mul_(ref_probs).sum(dim=-1)
    return {
        "mean_nll": nll.mean(dim=1).numpy(),
        "top1_accuracy": (top1 == targets).double().mean(dim=1).numpy(),
        "top1_agreement_fp32": (top1 == ref_top1).double().mean(dim=1).numpy(),
        "mean_kl_fp32_to_policy": kl.mean(dim=1).numpy(),
    }


def run_batches(model, windows, names, parameters, prefix, scored_tokens, batch_documents, split):
    originals = {name: model.get_submodule(name) for name in names}
    folded = fold_variants(originals, parameters)
    representatives = {}
    forwards = {}
    for variant, replacements in folded.items():
        signature = tuple(replacements.values())
        forwards[variant] = representatives.setdefault(signature, variant)
    distinct = {variant: folded[variant] for variant in representatives.values()}
    scores = {key: [] for key in ("fp32", *distinct)}
    elapsed = dict.fromkeys(scores, 0.0)
    with torch.inference_mode():
        for start in range(0, len(windows), batch_documents):
            batch = windows[start:start + batch_documents]
            inputs = torch.from_numpy(np.ascontiguousarray(batch[:, :-1]))
            targets = torch.from_numpy(np.ascontiguousarray(batch[:, prefix + 1:]))
            begin = perf_counter()
            ref_log_probs = log_probabilities(model, inputs, scored_tokens)
            ref_top1 = ref_log_probs.argmax(-1)
            ref_probs = ref_log_probs.exp()
            scores["fp32"].append(document_scores(ref_log_probs, targets, ref_log_probs, ref_probs, ref_top1))
            elapsed["fp32"] += perf_counter() - begin

            for variant, replacements in distinct.items():
                begin = perf_counter()
                with projection_replacements(model, originals, replacements):
                    log_probs = log_probabilities(model, inputs, scored_tokens)
                scores[variant].append(document_scores(log_probs, targets, ref_log_probs, ref_probs, ref_top1))
                del log_probs
                elapsed[variant] += perf_counter() - begin
            del ref_log_probs, ref_probs
            print(f"Scored {start + len(batch)} of {len(windows)} {split} documents", flush=True)
    return {"fp32": scores["fp32"], **{key: scores[rep] for key, rep in forwards.items()}}, elapsed, forwards


def aggregate(scores, ids, domains, scored_tokens):
    metrics = next(iter(scores.values()))[0].keys()
    by_policy = {
        policy: {metric: np.concatenate([batch[metric] for batch in batches]) for metric in metrics}
        for policy, batches in scores.items()
    }
    for row in by_policy.values():
        row["nll_gain_vs_reference"] = by_policy["reference"]["mean_nll"] - row["mean_nll"]
        row["nll_increase_vs_fp32"] = row["mean_nll"] - by_policy["fp32"]["mean_nll"]

    groups = {"pooled": np.ones(len(ids), dtype=bool), "prose": domains == "prose", "code": domains == "code"}
    summary = {}
    for group, selected in groups.items():
        count = int(selected.sum())
        summary[group] = {"documents": count, "tokens": count * scored_tokens, "policies": {}}
        for policy, row in by_policy.items():
            gains = row["nll_gain_vs_reference"][selected]
            summary[group]["policies"][policy] = {
                **{key: float(values[selected].mean()) for key, values in row.items()},
                "documents_with_higher_nll_than_reference": int((gains < 0).sum()),
                "documents_with_lower_nll_than_reference": int((gains > 0).sum()),
            }
    documents = [
        {"doc_id": str(doc_id), "domain": str(domain), "policies": {
            policy: {key: float(values[index]) for key, values in row.items()} for policy, row in by_policy.items()
        }}
        for index, (doc_id, domain) in enumerate(zip(ids, domains))
    ]
    return summary, documents


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("fixture", type=Path)
    parser.add_argument("--checkpoint", type=Path, required=True)
    parser.add_argument("--policies", type=Path, required=True, help="Frozen policy report JSON")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--split", choices=("val", "test"), default="test")
    parser.add_argument("--policy", action="append", default=[], help="Additional named A4 policy for all projections")
    parser.add_argument("--docs-per-domain", type=int, help="Use the first N windows per domain in the split")
    parser.add_argument("--batch-documents", type=int, default=12)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    if args.batch_documents < 1 or args.threads < 1 or "fp32" in args.policy:
        parser.error("Positive batch and thread counts are required, and fp32 is already included")

    names, windows, ids, domains, prefix, scored_tokens, fixture_digest = load_fixture(
        args.fixture, args.split, args.docs_per_domain
    )
    variants = tuple(dict.fromkeys(("reference", "deployed", "reference_absmax", *args.policy)))
    policy_text = args.policies.read_bytes()
    parameters, settings = plan_variants(json.loads(policy_text), names, variants)
    for name, expected_digest in CHECKPOINT_SHA256.items():
        if sha256_file(args.checkpoint / name) != expected_digest:
            raise ValueError(f"Checkpoint digest mismatch for {name}")
    torch.set_num_threads(args.threads)
    torch.set_float32_matmul_precision("highest")
    model, loading_info = AutoModelForCausalLM.from_pretrained(
        args.checkpoint, dtype=torch.float32, attn_implementation="eager", local_files_only=True,
        use_safetensors=True, output_loading_info=True,
    )
    if any(loading_info.values()):
        raise RuntimeError(f"Checkpoint did not load cleanly: {loading_info}")
    model.eval()

    scores, elapsed, forwards = run_batches(
        model, windows, names, parameters, prefix, scored_tokens, args.batch_documents, args.split
    )
    summary, documents = aggregate(scores, ids, domains, scored_tokens)
    report = {
        "model_id": MODEL_ID, "revision": REVISION, "fixture_sha256": fixture_digest,
        "policy_report_sha256": hashlib.sha256(policy_text).hexdigest(), "split": args.split, "scored_positions_zero_based":
        list(range(prefix, prefix + scored_tokens)), "applied_positions_per_window": prefix + scored_tokens,
        "execution": "CPU float32 eager Qwen; dequantized A4 activations and float32 signed Walsh weight folds",
        "policy_settings": settings, "batch_documents": args.batch_documents, "torch_threads": torch.get_num_threads(),
        "versions": {"numpy": np.__version__, "torch": torch.__version__, "transformers": transformers.__version__},
        "seconds_by_distinct_forward": elapsed, "forward_used_for_policy": forwards,
        "summary": summary, "documents": documents,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
