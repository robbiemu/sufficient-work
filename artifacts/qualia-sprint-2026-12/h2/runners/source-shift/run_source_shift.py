#!/usr/bin/env python3
"""Score and verify a standalone source-shift stratum with the frozen H2 replay."""

import argparse
import json
from math import ceil
from pathlib import Path
import platform
from unittest.mock import patch

import numpy as np

from prepare_source_shift import (
    EXPANDED, PROTOCOL, STRATUM, add_prior_arguments, digest, load_selection,
)


UPSTREAM = json.loads((EXPANDED / "protocol.json").read_text())
POLICY_PATH = EXPANDED.parent / "hybrid" / "policy.json"
SHAPES = PROTOCOL["prefix_tokens"], PROTOCOL["scored_tokens_per_parent"], PROTOCOL["batch_documents"]
RAW_FIELDS = ("mean_nll", "mean_kl_fp32_to_policy", "top1_accuracy", "top1_agreement_fp32")


def aggregate_stratum(scores, ids, domains, scored_tokens):
    """Adapt report layout. The archived evaluator has already computed each metric."""
    arrays = {arm: {key: np.concatenate([batch[key] for batch in batches]) for key in RAW_FIELDS}
              for arm, batches in scores.items()}
    means = {arm: {key: float(values.mean()) for key, values in metrics.items()} for arm, metrics in arrays.items()}
    summary = {STRATUM: {"documents": len(ids), "tokens": len(ids) * scored_tokens, "policies": means}}
    documents = [{"doc_id": str(doc_id), "domain": str(domain), "policies": {
        arm: {key: float(values[index]) for key, values in metrics.items()} for arm, metrics in arrays.items()
    }} for index, (doc_id, domain) in enumerate(zip(ids, domains))]
    return summary, documents


def skip_two_domain_analysis(*_args, **_kwargs):
    return {"status": "omitted", "reason": "source-shift analysis uses a single stratum"}


def score(replay, args, schedule):
    if (replay.PREFIX, replay.SCORED, replay.BATCH_DOCUMENTS) != SHAPES:
        raise RuntimeError("Frozen H2 token-scoring shape differs from the protocol")
    # The archived replay owns model setup, all four forwards, and per-parent metrics.
    with patch.multiple(replay, load_cohort=lambda _args: schedule, aggregate=aggregate_stratum,
                        isolated_metrics=skip_two_domain_analysis, paired_tails=skip_two_domain_analysis,
                        paired_nll_intervals=skip_two_domain_analysis):
        replay.run(args)


def checked_scores(path, docs, ids, domains, arms):
    if [doc["doc_id"] for doc in docs] != ids.tolist() or [doc["domain"] for doc in docs] != domains.tolist():
        raise ValueError("Report does not match the ordered source-shift schedule")
    scores = {arm: {key: [] for key in RAW_FIELDS} for arm in arms}
    batch_size = PROTOCOL["batch_documents"]
    start = 0
    with path.open() as stream:
        for line in stream:
            batch = json.loads(line)
            stop = min(start + batch_size, len(ids))
            if start >= stop or batch["doc_ids"] != ids[start:stop].tolist() or batch["scores"].keys() != arms.keys():
                raise ValueError("Unexpected score batch order or policy arms")
            for arm, batch_metrics in batch["scores"].items():
                if set(batch_metrics) != set(RAW_FIELDS):
                    raise ValueError(f"Unexpected score metrics for {arm}")
                for key, values in batch_metrics.items():
                    expected = [doc["policies"][arm][key] for doc in docs[start:stop]]
                    np.testing.assert_array_equal(values, expected)
                    if not np.isfinite(values).all():
                        raise ValueError(f"Nonfinite score for {arm}/{key}")
                    scores[arm][key].extend(values)
            start = stop
    if start != len(ids):
        raise ValueError("A score batch is missing")
    return {arm: {key: np.asarray(values, dtype=np.float64) for key, values in metrics.items()}
            for arm, metrics in scores.items()}


def paired_analysis(scores, families):
    protocol = PROTOCOL["primary"]
    candidate, anchor, nll = (protocol[key] for key in ("candidate", "anchor", "metric"))
    delta = scores[candidate][nll] - scores[anchor][nll]
    reps = protocol["bootstrap_replicates"]
    rng = np.random.default_rng(protocol["parent_seed"])
    draw = rng.integers(0, len(delta), size=(reps, len(delta)))
    parent_interval = np.quantile(delta[draw].mean(axis=1), protocol["interval_quantiles"])
    del draw

    # Keep each directory family intact and retain parent weighting within each draw.
    distinct, family_idx = np.unique(families, return_inverse=True)
    rng = np.random.default_rng(protocol["path_family_seed"])
    draw = rng.integers(0, len(distinct), size=(reps, len(distinct)))
    family_sums = np.bincount(family_idx, weights=delta)
    family_sizes = np.bincount(family_idx)
    family_means = family_sums[draw].sum(axis=1) / family_sizes[draw].sum(axis=1)
    family_interval = np.quantile(family_means, protocol["interval_quantiles"])

    sorted_delta = np.sort(delta)
    tails = {
        str(q): float(sorted_delta[ceil(q * len(delta)) - 1]) for q in protocol["tail_quantiles"]
    }
    threshold = protocol["worsening_threshold_nats_per_token"]
    worsened = int(np.count_nonzero(delta > threshold))
    return {
        "candidate": candidate, "anchor": anchor, "metric": nll, "unit": "nats_per_token",
        "metric_delta_mean": float(delta.mean()),
        "bootstrap_draws": reps, "parent_bootstrap_95": parent_interval.tolist(),
        "path_family_bootstrap_95": family_interval.tolist(),
        "path_families": len(distinct), "largest_path_family_parents": int(family_sizes.max()),
        "maximum_parent_delta": float(sorted_delta[-1]), "empirical_delta_quantiles": tails,
        "tail_quantile_method": protocol["tail_quantile_method"],
        "worsening_threshold": threshold, "parents_above_threshold": worsened,
        "fraction_above_threshold": worsened / len(delta),
        "mean_scores": {arm: {key: float(values.mean()) for key, values in metrics.items()}
                        for arm, metrics in scores.items()},
    }


def verified_receipt(args, schedule, families, checked_inputs):
    output = args.output_dir
    report_path, batches_path = output / "report.json", output / "batches.jsonl"
    report = json.loads(report_path.read_text())
    policy = json.loads(POLICY_PATH.read_text())
    runtime = report["runtime"]
    reference = UPSTREAM["reference_a100_runtime"]
    if (report["policy"] != policy or report["cohort"] != schedule[3]
            or report["checkpoint_sha256"] != checked_inputs["checkpoint_sha256"]
            or {key: runtime[key] for key in reference} != reference or runtime["device"] != "cuda"
            or "A100" not in runtime["hardware"] or runtime["batch_documents"] != SHAPES[2]
            or runtime["program_sha256"] != UPSTREAM["hybrid_file_sha256"]["replay_hybrid.py"]
            or runtime["policy_sha256"] != UPSTREAM["hybrid_file_sha256"]["policy.json"]):
        raise ValueError("Report does not match the pinned cohort, checkpoint, runtime and policy")
    scores = checked_scores(batches_path, report["document_scores"], schedule[1], schedule[2], policy["arms"])
    n = len(schedule[1])
    return {
        "status": "verified", "cohort": schedule[3], "runtime": runtime,
        "scored_parents": n, "scored_positions_per_arm": n * SHAPES[1],
        "checked_metrics": n * len(scores) * len(RAW_FIELDS), "score_summary": paired_analysis(scores, families),
        "evaluation_seconds": report["evaluation_seconds"], "setup_seconds": report["evaluation_setup_seconds"],
        "inputs_receipt_sha256": digest(args.verified_inputs), "runner_sha256": digest(Path(__file__)),
        "report_sha256": digest(report_path), "batches_sha256": digest(batches_path),
    }


def main(args):
    schedule, families = load_selection(args)
    if args.mode != "verify":
        import replay_hybrid as replay

    if args.mode == "check":
        replay.policies_and_costs(args, tuple(replay.POLICY["quantized_sites"]))
        files = ("config.json", "model.safetensors")
        checksums = {name: digest(args.checkpoint / name) for name in files}
        if checksums != {name: replay.CHECKPOINT_SHA256[name] for name in files}:
            raise ValueError("Unexpected pinned Qwen checkpoint checksums")
        print(json.dumps({"status": "verified", "cohort": schedule[3], "checkpoint_sha256": checksums},
                         sort_keys=True), flush=True)
        return

    checked_inputs = json.loads(args.verified_inputs.read_text())
    if checked_inputs["status"] != "verified" or checked_inputs["cohort"] != schedule[3]:
        raise ValueError("The CPU receipt does not cover the loaded source-shift schedule")
    summary_path = args.output_dir / "source-shift-summary.json"
    if args.mode == "verify":
        checked = verified_receipt(args, schedule, families, checked_inputs)
        if checked != json.loads(summary_path.read_text()):
            raise ValueError("Source-shift summary differs from the ordered raw scores")
        print("H2_SOURCE_SHIFT_RECEIPT_VERIFIED", checked["scored_parents"], flush=True)
        return

    runtime = {"torch": replay.torch.__version__, "cuda": replay.torch.version.cuda,
               "transformers": replay.transformers.__version__, "numpy": np.__version__,
               "python": platform.python_version()}
    if runtime != UPSTREAM["reference_a100_runtime"]:
        raise RuntimeError(f"A100 numerical environment differs from the archived H2 runtime: {runtime}")
    config = json.loads((args.checkpoint / "config.json").read_text())
    if (schedule[0].min() < 0 or schedule[0].max() >= config["vocab_size"]
            or checked_inputs["checkpoint_sha256"] != {
                name: replay.CHECKPOINT_SHA256[name] for name in ("config.json", "model.safetensors")}):
        raise ValueError("A token or checkpoint differs from the pinned input")
    args.device, args.threads = "cuda", 1
    score(replay, args, schedule)
    verified = verified_receipt(args, schedule, families, checked_inputs)
    with summary_path.open("x") as stream:
        json.dump(verified, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    print("H2_SOURCE_SHIFT_VERIFIED", verified["scored_parents"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("check", "cuda", "verify"))
    add_prior_arguments(parser)
    for name in ("cohort", "parameters", "fit", "walsh-selection", "output-dir", "verified-inputs"):
        parser.add_argument(f"--{name}", type=Path)
    args = parser.parse_args()
    required = ["cohort"]
    if args.mode in ("check", "cuda"):
        required.extend(("parameters", "fit", "walsh_selection"))
    if args.mode in ("cuda", "verify"):
        required.extend(("output_dir", "verified_inputs"))
    for name in required:
        if getattr(args, name) is None:
            parser.error(f"--{name.replace('_', '-')} is required in {args.mode} mode")
    main(args)
