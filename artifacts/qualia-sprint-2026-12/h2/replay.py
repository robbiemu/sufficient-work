#!/usr/bin/env python3
"""Run the archived H2 numerical paths from pinned public inputs and a compact policy snapshot."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import platform
import sys
from unittest.mock import patch

import numpy as np

from verify import ARMS, SOURCE_SHIFT, read_scores


HERE = Path(__file__).resolve().parent
RUNNERS = HERE / "runners"
FACTOR_SHA = "1800d240a527eb4ee3a1891739621c4641adb791550af1cb4a2ed5fd7da0bde4"
NORMALIZED_SCORES_SHA = "fb26403427f0430c9f0b2ae6726ec5ede23655caa6ffe875e542942e48293f6e"
for directory in ("hybrid", "expanded-holdout", "source-shift", "context-pair", "hybrid/backend-sensitivity"):
    sys.path.insert(0, str(RUNNERS / directory))

import context_pair
import prepare as prepare_expanded
import prepare_cohort
import prepare_source_shift
import run as expanded
import run_source_shift as source_shift


def prepare(args):
    args.schedule_dir.mkdir(parents=True, exist_ok=False)
    args.output = args.prior_additional
    prepare_cohort.prepare(args)
    args.output = args.prior_expanded
    prepare_expanded.prepare(args)
    args.output = args.source
    prepare_source_shift.prepare(args)
    print(json.dumps(context_pair.prepare(args), sort_keys=True))


def frozen_policies(_args, names):
    factors = HERE / "frozen-factors.npz"
    if sha256(factors.read_bytes()).hexdigest() != FACTOR_SHA:
        raise ValueError("Changed compact frozen factors")
    policy = json.loads((RUNNERS / "hybrid" / "policy.json").read_text())
    if names != tuple(policy["quantized_sites"]):
        raise ValueError("Unexpected projection list")
    dyadic, learned = {}, {}
    with np.load(factors, allow_pickle=False) as snapshot:
        for i, site in enumerate(names):
            dyadic[site] = {"kind": "walsh", "alpha": policy["dyadic_clip"],
                            "signs": snapshot[f"dyadic_p{i}_signs"].tolist()}
            learned[site] = {"kind": "flatquant", **{
                field: snapshot[f"one_epoch_p{i}_{field}"].tolist() for field in ("left", "right", "scale", "clip")
            }}
    calibration = json.loads((HERE / "summary.json").read_text())["calibration"]
    return {"dyadic": dyadic, "one_epoch": learned}, calibration


def normalized_archive_error(_previous, current, ids):
    scores_path = HERE / "scores.json.gz"
    if sha256(scores_path.read_bytes()).hexdigest() != NORMALIZED_SCORES_SHA:
        raise ValueError("Changed normalized archive")
    # The exact schedule pins are checked before score or analysis. Its selected
    # rows have the same order as the failed 427-parent attempt's raw stream.
    evidence = read_scores()
    indices = evidence["short_context_first_attempt"]["source_rows"]
    if len(ids) != len(indices):
        raise ValueError("Normalized comparison requires the complete paired schedule")
    old = np.asarray(evidence["cohorts"][SOURCE_SHIFT]["scores"])[indices, :, 0]
    return {arm: float(np.max(np.abs(current[arm]["mean_nll"] - old[:, i]))) for i, arm in enumerate(ARMS)}


def assert_cuda_runtime(replay):
    actual = {"torch": replay.torch.__version__, "cuda": replay.torch.version.cuda,
              "transformers": replay.transformers.__version__, "numpy": np.__version__,
              "python": platform.python_version()}
    if actual != expanded.PROTOCOL["reference_a100_runtime"]:
        raise ValueError(f"Numerical runtime differs from the archived A100 stack: {actual}")


def analyze_test_files(args, schedule, families):
    report = json.loads((args.output_dir / "report.json").read_text())
    policy = json.loads((RUNNERS / "hybrid" / "policy.json").read_text())
    # A regenerated NPZ may change the container hash while preserving content.
    archived, current = [{key: value for key, value in item.items() if key != "archive_sha256"}
                         for item in (report["cohort"], schedule[3])]
    if report["policy"] != policy or archived != current:
        raise ValueError("The report does not match the frozen policy and test-file schedule")
    scores = source_shift.checked_scores(args.output_dir / "batches.jsonl", report["document_scores"],
                                         schedule[1], schedule[2], policy["arms"])
    print(json.dumps(source_shift.paired_analysis(scores, families), sort_keys=True))


def replay_model(args):
    import replay_hybrid as replay

    if args.device == "cuda":
        assert_cuda_runtime(replay)
    with patch.object(replay, "policies_and_costs", frozen_policies):
        if args.mode == "additional":
            args.cohort = args.prior_additional
            replay.run(args)
        elif args.mode == "expanded":
            args.cohort = args.prior_expanded
            schedule = expanded.load_holdout(args)
            with patch.object(replay, "load_cohort", lambda _args: schedule):
                replay.run(args)
            report = json.loads((args.output_dir / "report.json").read_text())
            scores = expanded.verified_document_scores(report, args.output_dir, schedule[1], schedule[2], replay.POLICY["arms"])
            expected = report["paired_document_nll_bootstrap"]["dyadic"]["intervals"]
            summary = expanded.summarize_primary(scores, schedule[2], expected)
            print(json.dumps(summary, sort_keys=True))
        elif args.mode == "test-files":
            args.cohort = args.source
            schedule, families = source_shift.load_selection(args)
            source_shift.score(replay, args, schedule)
            analyze_test_files(args, schedule, families)
        elif args.mode == "backend":
            import inspect_backend

            args.cohort = args.prior_additional
            args.output = args.output_dir
            args.paired_cuda = args.device == "cuda"
            args.reference = args.save_reference = None
            with patch.object(inspect_backend, "policies_and_costs", frozen_policies):
                inspect_backend.run(args)
        else:
            from pad_context_pair import evaluate_padded

            with patch.object(replay, "evaluate", evaluate_padded(replay.evaluate)), patch.object(
                context_pair, "archive_error", normalized_archive_error
            ):
                context_pair.score(args)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("prepare", "additional", "expanded", "test-files", "test-analyze", "backend",
                                         "context", "context-analyze", "composition"))
    parser.add_argument("--assets", type=Path, required=True)
    parser.add_argument("--schedule-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, help="Fresh model output directory, or output file for backend mode")
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    parser.add_argument("--smoke", type=int, choices=range(1, 7), help="For additional mode only, parents per domain")
    args = parser.parse_args()
    if args.smoke and args.mode != "additional":
        parser.error("--smoke is only available for the additional mode")
    if args.mode not in ("prepare", "composition") and args.output_dir is None:
        parser.error("--output-dir is required to score or analyze a replay")
    args.checkpoint = args.assets / "checkpoint"
    args.wikitext = args.assets / "wikitext-train.parquet"
    args.cpython = args.assets / "Python-3.12.10.tar.xz"
    args.original = args.assets / "fixture.npz"
    args.prior_fresh = args.assets / "fresh-fixed90.npz"
    args.prior_additional = args.schedule_dir / "additional.npz"
    args.prior_expanded = args.schedule_dir / "expanded.npz"
    args.source = args.schedule_dir / "test-files.npz"
    args.schedule = args.schedule_dir / "context.npz"
    args.previous = None  # The normalized archive supplies this checked input.
    args.threads = 1
    if args.mode == "prepare":
        prepare(args)
    elif args.mode == "composition":
        from verify_padding import check_shape

        ids, _, short, long, _, receipt = context_pair.load_schedule(args.schedule)
        controls = [check_shape(ids, windows, prefix) for windows, prefix in ((short, 48), (long, 512))]
        print(json.dumps({"schedule": receipt, "composition": controls}, sort_keys=True))
    elif args.mode == "context-analyze":
        with patch.object(context_pair, "archive_error", normalized_archive_error):
            result = context_pair.analysis(args)
        print(json.dumps(result, sort_keys=True, indent=2))
    elif args.mode == "test-analyze":
        args.cohort = args.source
        schedule, families = source_shift.load_selection(args)
        analyze_test_files(args, schedule, families)
    else:
        replay_model(args)


if __name__ == "__main__":
    main()
