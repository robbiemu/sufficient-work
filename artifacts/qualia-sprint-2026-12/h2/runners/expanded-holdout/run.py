#!/usr/bin/env python3
"""Run the unchanged four-arm H2 replay with the frozen expanded public schedule."""

import argparse
import json
from pathlib import Path
import platform

import numpy as np

from prepare import HERE, PROTOCOL, digest, previous_cohorts, read_cohort, reserved, validate_schedule, verify_hybrid_sources


DOMAINS = ("prose", "code")
RAW_FIELDS = ("mean_nll", "mean_kl_fp32_to_policy", "top1_accuracy", "top1_agreement_fp32")


def load_holdout(args):
    data, metadata = read_cohort(args.cohort)
    cohorts, _ = previous_cohorts(args)
    used_ids, used_windows = reserved(cohorts)
    checksum = validate_schedule(data, used_ids, used_windows)
    protocol_checksum = digest(HERE / "protocol.json")
    if (metadata["kind"] != "remaining_disjoint_public_parents"
            or metadata["content_sha256"] != checksum or metadata["protocol_sha256"] != protocol_checksum):
        raise ValueError("Unexpected expanded cohort provenance")
    ids, domains, windows = data
    return windows, ids, domains, {
        "input_sha256": digest(args.cohort), "content_sha256": checksum, "protocol_sha256": protocol_checksum,
        "verified_new_parents": len(ids), "scheduled_parents": len(ids), "documents_per_domain": PROTOCOL["documents_per_domain"],
        "reserved_parents": len(used_ids), "reserved_distinct_windows": len(used_windows),
    }


def verified_document_scores(report, output_dir, ids, domains, arms):
    documents = report["document_scores"]
    if [doc["doc_id"] for doc in documents] != ids.tolist() or [doc["domain"] for doc in documents] != domains.tolist():
        raise ValueError("Reported document order differs from the frozen holdout")
    scores = {arm: {metric: [] for metric in RAW_FIELDS} for arm in arms}
    checked = 0
    with (output_dir / "batches.jsonl").open() as stream:
        for line in stream:
            batch = json.loads(line)
            batch_ids, batch_scores = batch["doc_ids"], batch["scores"]
            stop = min(checked + PROTOCOL["batch_documents"], len(ids))
            if stop <= checked or batch_ids != ids[checked:stop].tolist() or set(batch_scores) != set(arms):
                raise ValueError("Unexpected batch order or missing policy arm")
            for arm in arms:
                if set(batch_scores[arm]) != set(RAW_FIELDS):
                    raise ValueError("Missing raw batch score metric")
                for metric in RAW_FIELDS:
                    values = batch_scores[arm][metric]
                    expected = [doc["policies"][arm][metric] for doc in documents[checked:stop]]
                    np.testing.assert_array_equal(values, expected)
                    if not np.isfinite(values).all():
                        raise ValueError(f"Nonfinite document score for {arm}/{metric}")
                    scores[arm][metric].extend(values)
            checked = stop
    if checked != len(ids):
        raise ValueError("Eval did not score every scheduled holdout parent")
    return {arm: {metric: np.asarray(values) for metric, values in metrics.items()} for arm, metrics in scores.items()}


def summarize_primary(scores, domains, expected_intervals):
    primary = PROTOCOL["primary"]
    tail = PROTOCOL["tail"]
    candidate, anchor = primary["candidate"], primary["anchor"]
    delta = scores[candidate][primary["metric"]] - scores[anchor][primary["metric"]]
    rng = np.random.default_rng(primary["bootstrap_seed"])
    by_domain, distributions = {}, {}
    tail_weights = np.empty(len(delta), dtype=np.float64)
    for domain in DOMAINS:
        mask = domains == domain
        values = delta[mask]
        indices = rng.integers(0, len(values), size=(primary["replicates"], len(values)))
        distributions[domain] = values[indices].mean(axis=1)
        tail_weights[mask] = 0.5 / len(values)
        by_domain[domain] = tail_summary(values, np.full(len(values), 1.0 / len(values)))
    distributions["pooled_equal_domain_weight"] = (distributions["prose"] + distributions["code"]) / 2
    intervals = {group: np.quantile(samples, primary["interval_quantiles"]).tolist() for group, samples in distributions.items()}
    for group, interval in intervals.items():
        np.testing.assert_array_equal(interval, expected_intervals[group][candidate])

    def equal_domain_means(metrics):
        return {name: sum(float(values[domains == domain].mean()) for domain in DOMAINS) / 2
                for name, values in metrics.items()}

    return {
        "metric": primary["metric"], "candidate": candidate, "anchor": anchor, "equal_domain_weight": 0.5,
        "nll_delta_and_tail": {**by_domain, "pooled_equal_domain_weight": tail_summary(delta, tail_weights)},
        "paired_bootstrap_95_percent": intervals, "mean_scores_equal_domain_weight": {
            arm: equal_domain_means(metrics) for arm, metrics in scores.items()},
        "tail_threshold_nats_per_token": tail["nll_worsening_nats_per_token"],
        "tail_quantile_method": tail["quantile_method"],
    }


def tail_summary(values, weights):
    tail = PROTOCOL["tail"]
    worsened = values > tail["nll_worsening_nats_per_token"]
    order = np.argsort(values)
    cumulative = np.cumsum(weights[order])
    quantiles = values[order[np.searchsorted(cumulative, tail["quantiles"])]]
    return {"documents": len(values), "mean": float(values @ weights), "max": float(values.max()),
            "quantiles": dict(zip(map(str, tail["quantiles"]), quantiles.tolist())),
            "documents_over_0p05_nats": int(np.count_nonzero(worsened)), "weighted_over_0p05_nats": float(weights[worsened].sum())}


def checkpoint_checksums(replay, args):
    checksums = {name: digest(args.checkpoint / name) for name in ("config.json", "model.safetensors")}
    if checksums != {name: replay.CHECKPOINT_SHA256[name] for name in checksums}:
        raise ValueError("Unexpected pinned Qwen checkpoint checksum")
    return checksums


def run(args):
    verify_hybrid_sources()
    import replay_hybrid as replay

    if (replay.PREFIX, replay.SCORED, replay.BATCH_DOCUMENTS) != (
            PROTOCOL["prefix_tokens"], PROTOCOL["scored_tokens_per_document"], PROTOCOL["batch_documents"]):
        raise ValueError("Unexpected frozen replay shapes")
    if args.mode == "cpu-control":
        args.cohort, args.device, args.smoke = args.prior_additional, "cpu", 2
        replay.run(args)
        return

    schedule = load_holdout(args)
    if args.mode == "check":
        replay.policies_and_costs(args, tuple(replay.POLICY["quantized_sites"]))
        print(json.dumps({"status": "verified", "cohort": schedule[3], "checkpoint_sha256": checkpoint_checksums(replay, args)},
                         sort_keys=True), flush=True)
        return

    actual = {"torch": replay.torch.__version__, "cuda": replay.torch.version.cuda,
              "transformers": replay.transformers.__version__, "numpy": np.__version__, "python": platform.python_version()}
    if actual != PROTOCOL["reference_a100_runtime"]:
        raise RuntimeError(f"A100 runtime differs from the archived H2 environment: {actual}")
    args.device, args.smoke = "cuda", None
    # Bind only the cohort seam. The pinned replay owns policies, forward, and scoring.
    replay.load_cohort = lambda _args: schedule
    replay.run(args)
    report_path = args.output_dir / "report.json"
    report = json.loads(report_path.read_text())
    if report["policy"] != replay.POLICY or report["cohort"] != schedule[3]:
        raise ValueError("Replay report belongs to a different policy or cohort")
    scores = verified_document_scores(report, args.output_dir, schedule[1], schedule[2], replay.POLICY["arms"])
    intervals = report["paired_document_nll_bootstrap"][PROTOCOL["primary"]["anchor"]]["intervals"]
    summary = summarize_primary(scores, schedule[2], intervals)
    verification = {"status": "verified", "cohort": schedule[3], "scored_parents": len(schedule[1]), "runtime": report["runtime"],
                    "score_summary": summary, "runner_sha256": digest(Path(__file__)),
                    "replay_sha256": digest(report_path), "batches_sha256": digest(args.output_dir / "batches.jsonl")}
    with (args.output_dir / "holdout-summary.json").open("x") as stream:
        json.dump(verification, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    print("H2_EXPANDED_HOLDOUT_VERIFIED", sum(PROTOCOL["documents_per_domain"].values()), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("check", "cpu-control", "cuda"))
    for field in ("original", "prior-fresh", "prior-additional", "checkpoint", "parameters", "fit", "walsh-selection"):
        parser.add_argument(f"--{field}", type=Path, required=True)
    parser.add_argument("--cohort", type=Path)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    if args.mode != "cpu-control" and args.cohort is None:
        parser.error("--cohort is required for the expanded holdout")
    if args.mode != "check" and args.output_dir is None:
        parser.error("--output-dir is required when scoring")
    args.threads = 1
    run(args)
