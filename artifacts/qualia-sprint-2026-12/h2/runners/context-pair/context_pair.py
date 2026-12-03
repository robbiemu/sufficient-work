#!/usr/bin/env python3
"""Re-score unchanged public targets with 48 and 512 tokens of context."""

import argparse
from hashlib import sha256
import io
import json
from pathlib import Path
import platform
import sys
from time import perf_counter
import tokenize
from unittest.mock import patch

import numpy as np


HERE = Path(__file__).resolve().parent
DESIGN = json.loads((HERE / "protocol.json").read_text())
ANALYSIS = HERE.parent / "source-shift"
SHORT, LONG, LABELS, BATCH = (DESIGN[key] for key in
                             ("short_context", "long_context", "scored_tokens", "batch_documents"))
ARMS = ("fp32", "dyadic", "one_epoch", "hybrid")

if sha256((ANALYSIS / "run_source_shift.py").read_bytes()).hexdigest() != DESIGN["source_replay_sha256"]:
    raise ValueError("Unexpected source-shift analysis")
sys.path.insert(0, str(ANALYSIS))
from prepare_source_shift import cohort_digest, digest, manifest_digest, read_cohort, read_python_sources
from run_source_shift import RAW_FIELDS, UPSTREAM, aggregate_stratum, checked_scores, skip_two_domain_analysis


def schedule_pins(ids, domains, short, long, manifest):
    n = DESIGN["parents"]
    families = [row["path_family"] for row in manifest]
    if (len(ids) != len(set(ids)) or len(ids) != n or len(set(families)) != DESIGN["path_families"]
            or [row["id"] for row in manifest] != ids.tolist() or set(domains) != {DESIGN["stratum"]}
            or short.shape != (n, SHORT + LABELS + 1) or long.shape != (n, LONG + LABELS + 1)):
        raise ValueError("Unexpected paired document schedule")
    np.testing.assert_array_equal(short, long[:, -short.shape[1]:])
    np.testing.assert_array_equal(short[:, SHORT + 1:], long[:, LONG + 1:])
    return {
        "short_content_sha256": cohort_digest(ids, domains, short),
        "long_content_sha256": cohort_digest(ids, domains, long),
        "selected_source_manifest_sha256": manifest_digest(manifest),
        "parents": n, "path_families": len(set(families)),
    }


def verify_pins(receipt):
    for length in ("short", "long"):
        if receipt[f"{length}_content_sha256"] != DESIGN[f"expected_{length}_schedule_sha256"]:
            raise ValueError(f"Changed {length} schedule pin")
    if receipt["selected_source_manifest_sha256"] != DESIGN["selected_source_manifest_sha256"]:
        raise ValueError("Changed paired source manifest")


def prepare(args):
    from tokenizers import Tokenizer
    (ids, domains, windows), metadata = read_cohort(args.source)
    if (cohort_digest(ids, domains, windows) != DESIGN["source_cohort_sha256"]
            or manifest_digest(metadata["parents"]) != DESIGN["source_manifest_sha256"]):
        raise ValueError("Unexpected source-shift cohort or manifest")
    tokenizer_file = args.checkpoint / "tokenizer.json"
    if digest(args.cpython) != DESIGN["cpython_sha256"] or digest(tokenizer_file) != DESIGN["tokenizer_sha256"]:
        raise ValueError("Unexpected CPython archive or tokenizer")
    tokenizer = Tokenizer.from_file(str(tokenizer_file))
    _, sources = read_python_sources(args.cpython, set())
    extra = LONG - SHORT
    selected = [i for i, row in enumerate(metadata["parents"]) if row["source_token_start"] >= extra]
    manifest = [metadata["parents"][i] for i in selected]
    expanded = []
    for row in manifest:
        data = sources[row["parent"]]
        if sha256(data).hexdigest() != row["source_sha256"]:
            raise ValueError("Public file differs from the frozen source manifest")
        encoding, _ = tokenize.detect_encoding(io.BytesIO(data).readline)
        tokens = tokenizer.encode(data.decode(encoding), add_special_tokens=False).ids
        start = int(row["source_token_start"])
        expanded.append(tokens[start-extra:start + SHORT + LABELS + 1])
    ids, domains, short = ids[selected], domains[selected], windows[selected]
    long = np.asarray(expanded, dtype=np.int64)
    receipt = schedule_pins(ids, domains, short, long, manifest)
    verify_pins(receipt)
    with args.schedule.open("xb") as stream:
        np.savez_compressed(stream, ids=ids, domains=domains, short=short, long=long,
                            source_manifest=np.asarray(json.dumps(manifest, sort_keys=True)))
    return receipt


def load_schedule(path):
    with np.load(path, allow_pickle=False) as packed:
        ids, domains, short, long = (packed[name] for name in ("ids", "domains", "short", "long"))
        manifest = json.loads(str(packed["source_manifest"]))
    receipt = schedule_pins(ids, domains, short, long, manifest)
    verify_pins(receipt)
    return ids, domains, short, long, manifest, receipt


def read_raw(path, ids):
    output = {arm: {field: [] for field in RAW_FIELDS} for arm in ARMS}
    count = 0
    with path.open() as stream:
        for line in stream:
            batch = json.loads(line)
            stop = min(count + BATCH, len(ids))
            if count >= stop or batch["doc_ids"] != ids[count:stop].tolist() or set(batch["scores"]) != set(ARMS):
                raise ValueError("Unexpected scored parents or arms")
            for arm, fields in batch["scores"].items():
                if set(fields) != set(RAW_FIELDS):
                    raise ValueError("Unexpected score fields")
                for field, values in fields.items():
                    if len(values) != stop - count or not np.isfinite(values).all():
                        raise ValueError("Missing or nonfinite scores")
                    output[arm][field].extend(values)
            count = stop
    if count != len(ids):
        raise ValueError("Missing score batch")
    return {arm: {field: np.asarray(values) for field, values in fields.items()} for arm, fields in output.items()}


def archive_error(previous, short_scores, ids):
    if digest(previous) != DESIGN["archived_report_sha256"]:
        raise ValueError("Unexpected prior A100 report")
    past = json.loads(previous.read_text())
    old = {doc["doc_id"]: doc["policies"] for doc in past["document_scores"]}
    return {arm: float(np.max(np.abs(short_scores[arm]["mean_nll"] -
                                   [old[key][arm]["mean_nll"] for key in ids]))) for arm in ARMS}


def score(args):
    import replay_hybrid as replay
    ids, domains, short, long, _, receipt = load_schedule(args.schedule)
    if (replay.PREFIX, replay.SCORED, replay.BATCH_DOCUMENTS) != (SHORT, LABELS, BATCH):
        raise ValueError("Changed archived scorer geometry")
    if args.device == "cuda":
        runtime = {"torch": replay.torch.__version__, "cuda": replay.torch.version.cuda,
                   "transformers": replay.transformers.__version__, "numpy": np.__version__,
                   "python": platform.python_version()}
        if runtime != UPSTREAM["reference_a100_runtime"]:
            raise ValueError(f"Changed A100 runtime {runtime}")
    else:
        ids, domains, short, long = (value[:2] for value in (ids, domains, short, long))
        receipt = dict(receipt, cpu_smoke=True)

    evaluate = replay.evaluate

    def pair(model, originals, arms, _windows, expected_ids, device, progress):
        np.testing.assert_array_equal(expected_ids, ids)
        short_path = args.output_dir / "batches-48.jsonl"
        print("H2_CONTEXT_48_BEGIN", flush=True)
        begin = perf_counter()
        with short_path.open("x") as short_progress:
            short_result = evaluate(model, originals, arms, short, ids, device, short_progress)
        short_elapsed = perf_counter() - begin
        short_times = short_result[1]
        del short_result
        short_gate = {"parents": len(ids), "wall_seconds": short_elapsed, "by_arm": short_times}
        if args.device == "cuda":
            errors = archive_error(args.previous, read_raw(short_path, ids), ids)
            if max(errors.values()) > DESIGN["previous_short_nll_max_abs_error"]:
                raise ValueError(f"The 48-token control differs from the archived A100 replay {errors}")
            short_gate["archive_nll_max_abs_error_by_arm"] = errors
        with (args.output_dir / "context-48.json").open("x") as stream:
            json.dump(short_gate, stream, sort_keys=True, indent=2)
        print("H2_CONTEXT_48_COMPLETE", len(ids), flush=True)
        print("H2_CONTEXT_512_BEGIN", flush=True)
        with patch.object(replay, "PREFIX", LONG):
            scores, long_times, captured = evaluate(model, originals, arms, long, ids, device, progress)
        print("H2_CONTEXT_512_COMPLETE", len(ids), flush=True)
        return scores, {"context_48": short_times, "context_512": long_times}, captured

    args.threads = 1
    with patch.multiple(replay, load_cohort=lambda _args: (long, ids, domains, receipt), evaluate=pair,
                        aggregate=aggregate_stratum, isolated_metrics=skip_two_domain_analysis,
                        paired_tails=skip_two_domain_analysis, paired_nll_intervals=skip_two_domain_analysis):
        replay.run(args)
    print("H2_CONTEXT_PAIR_COMPLETE", len(ids), flush=True)


def analysis(args):
    ids, domains, _, _, manifest, receipt = load_schedule(args.schedule)
    results = args.output_dir
    long_path, short_path = results / "batches.jsonl", results / "batches-48.jsonl"
    report = json.loads((results / "report.json").read_text())
    if report["cohort"] != receipt or report["runtime"]["device"] != "cuda":
        raise ValueError("Unexpected scored cohort or device")
    for key, value in UPSTREAM["reference_a100_runtime"].items():
        if report["runtime"][key] != value:
            raise ValueError("Changed A100 numerical environment")
    short = read_raw(short_path, ids)
    long = checked_scores(long_path, report["document_scores"], ids, domains, dict.fromkeys(ARMS))
    errors = archive_error(args.previous, short, ids)
    short_gate = json.loads((results / "context-48.json").read_text())
    if errors != short_gate["archive_nll_max_abs_error_by_arm"] or max(errors.values()) > DESIGN["previous_short_nll_max_abs_error"]:
        raise ValueError("The 48-token reproduction no longer matches its receipt")
    short_delta = short["hybrid"]["mean_nll"] - short["dyadic"]["mean_nll"]
    long_delta = long["hybrid"]["mean_nll"] - long["dyadic"]["mean_nll"]
    family_keys, membership = np.unique([row["path_family"] for row in manifest], return_inverse=True)
    n, f = len(ids), len(family_keys)
    reps = DESIGN["bootstrap_replicates"]
    parents = np.random.default_rng(DESIGN["parent_seed"]).integers(n, size=(reps, n))
    families = np.random.default_rng(DESIGN["family_seed"]).integers(f, size=(reps, f))
    family_sizes = np.bincount(membership)
    resample_sizes = family_sizes[families].sum(axis=1)
    threshold = DESIGN["worsening_threshold_nats_per_token"]

    def summarize(delta):
        sums = np.bincount(membership, weights=delta)
        return {
            "mean": float(delta.mean()),
            "parent_95": np.quantile(delta[parents].mean(axis=1), [.025, .975]).tolist(),
            "family_95": np.quantile(sums[families].sum(axis=1) / resample_sizes, [.025, .975]).tolist(),
            "p95_p99": np.quantile(delta, [.95, .99], method="inverted_cdf").tolist(),
            "parents_above_0p05": int(np.count_nonzero(delta > threshold)),
        }

    return dict(receipt, context_48=summarize(short_delta), context_512=summarize(long_delta),
                primary_interaction=summarize(long_delta - short_delta), units="nats_per_token",
                runtime=report["runtime"], setup_seconds=report["evaluation_setup_seconds"],
                evaluation_seconds=report["evaluation_seconds"], short_gate=short_gate,
                short_raw_sha256=digest(short_path), long_raw_sha256=digest(long_path))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("prepare", "score", "analyze"))
    for name in ("checkpoint", "cpython", "source", "schedule", "previous", "parameters", "fit",
                 "walsh-selection", "output-dir"):
        parser.add_argument(f"--{name}", type=Path)
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cuda")
    args = parser.parse_args()
    if args.mode == "score":
        score(args)
    else:
        result = prepare(args) if args.mode == "prepare" else analysis(args)
        print(json.dumps(result, sort_keys=True, indent=2, allow_nan=False), flush=True)
