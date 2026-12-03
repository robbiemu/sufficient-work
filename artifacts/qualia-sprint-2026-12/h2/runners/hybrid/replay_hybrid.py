#!/usr/bin/env python3
"""Evaluate the frozen H2 four-projection hybrid on a disjoint public cohort."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import platform
from statistics import median
import sys
from time import perf_counter

import numpy as np
import torch
from torch.nn import functional as F
import transformers

from prepare_cohort import HERE, SCRIPTS, cohort_digest, digest, verify_previous


POLICY_SHA = "8554809a2bf79101ce947b8bb2d7c6d4ce1038e93c58522f0299a9f35acb54ca"
COHORT_SHA = "76de8f7005c706cc5d88ae369b1f77069c860c154c921d86f840bd28fe0b82b1"
FIELDS = ("left", "right", "scale", "clip")
PREFIX = 48
SCORED = 12
BATCH_DOCUMENTS = 12

if digest(HERE / "policy.json") != POLICY_SHA:
    raise ValueError("Unexpected frozen hybrid policy hash")
POLICY = json.loads((HERE / "policy.json").read_text())
for source, checksum in POLICY["source_replay_sha256"].items():
    if digest(SCRIPTS / source) != checksum:
        raise ValueError(f"Unexpected numerical replay source {source}")
sys.path.insert(0, str(SCRIPTS))

from capture_hadamard_layers import CHECKPOINT_SHA256
from collect_hadamard_method_comparison import compare_domains
from replay_hadamard_flatquant_comparison import GROUPED, score as score_flatquant
from replay_hadamard_layers import squared_norm
from replay_hadamard_method_model import make_module, paired_nll_intervals
from replay_hadamard_model_policy import aggregate, document_scores, log_probabilities, projection_replacements
from replay_hadamard_practical import prepared_groups, score_mask, summarize


class DeviceLinear(torch.nn.Module):
    """Preserve the released NumPy transforms and run their folded linear on the device."""

    def __init__(self, released, device):
        super().__init__()
        self.released = released.to(device)

    def forward(self, inputs):
        rows = inputs.detach().reshape(-1, inputs.shape[-1]).cpu().numpy()
        decoded = self.released.quantize(self.released.transform(rows))
        decoded = torch.from_numpy(decoded.astype(np.float32)).reshape(inputs.shape).to(inputs.device)
        return F.linear(decoded, self.released.weight, self.released.bias)


def indented(data):
    return json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n"


def clock(device):
    if device.type == "cuda":
        torch.cuda.synchronize(device)
    return perf_counter()


def load_cohort(args):
    with np.load(args.cohort, allow_pickle=False) as packed:
        windows, ids, domains = (packed[name] for name in ("token_windows", "window_doc_ids", "window_domains"))
        metadata = json.loads(str(packed["metadata_json"]))
    checksum = cohort_digest(ids, domains, windows)
    if checksum != COHORT_SHA or metadata["content_sha256"] != checksum or metadata["policy_sha256"] != POLICY_SHA:
        raise ValueError("Unexpected additional evaluation cohort")
    if metadata["revision"] != POLICY["revision"] or metadata["kind"] != "additional_disjoint_public_cohort":
        raise ValueError("The evaluation cohort has the wrong provenance")
    previous, fresh, _ = verify_previous(POLICY, args.original, args.prior_fresh)
    used_ids = set(previous[0]) | set(fresh[0])
    used_windows = set(map(tuple, previous[1])) | set(map(tuple, fresh[1]))
    if (windows.dtype != np.int64 or windows.shape != (192, PREFIX + SCORED + 1) or len(set(ids)) != 192
            or len(set(map(tuple, windows))) != 192 or used_ids.intersection(ids)
            or used_windows.intersection(map(tuple, windows))):
        raise ValueError("Repeated or malformed additional evaluation windows")
    if any(np.count_nonzero(domains == name) != 96 for name in ("prose", "code")):
        raise ValueError("Expected 96 documents in each domain")
    if args.smoke:
        use = np.concatenate([np.flatnonzero(domains == name)[:args.smoke] for name in ("prose", "code")])
        windows, ids, domains = windows[use], ids[use], domains[use]
    return windows, ids, domains, {
        "input_sha256": digest(args.cohort), "content_sha256": checksum,
        "reserved_parents": len(used_ids), "reserved_distinct_windows": len(used_windows),
        "verified_new_parents": 192, "scored_parents": len(ids), "smoke_documents_per_domain": args.smoke,
    }


def policies_and_costs(args, names):
    files = {"learned_parameters": args.parameters, "learned_fit": args.fit, "walsh_selection": args.walsh_selection}
    for label, path in files.items():
        if digest(path) != POLICY[f"{label}_sha256"]:
            raise ValueError(f"Unexpected frozen {label} checksum")
    fit = json.loads(args.fit.read_text())
    if fit["parameters_sha256"] != POLICY["learned_parameters_sha256"]:
        raise ValueError("Fit report belongs to a different parameter archive")
    walsh_rows = [json.loads(line) for line in args.walsh_selection.read_text().splitlines()]
    walsh = {row["projection"]: row for row in walsh_rows if row["type"] == "selected"}
    if set(walsh) != set(names) or walsh_rows[0]["input_hashes"] != fit["fixtures"]["input_hashes"]:
        raise ValueError("Prior CUDA policies belong to different data")
    learned, dyadic = {}, {}
    with np.load(args.parameters, allow_pickle=False) as archive:
        if tuple(archive["projection_names"]) != names:
            raise ValueError("Frozen factors belong to different projections")
        for i, name in enumerate(names):
            a, b = (14, 64) if name.endswith("o_proj") else (64, 76)
            transforms = {key: archive[f"one_epoch_p{i}_{key}"] for key in FIELDS}
            for (key, array), shape in zip(transforms.items(), ((a, a), (b, b), (a * b,), (1,))):
                if array.shape != shape or array.dtype != np.float32 or not np.isfinite(array).all():
                    raise ValueError(f"Invalid frozen factor {name}/{key}")
            if np.any(transforms["scale"] <= 0) or not 0 < transforms["clip"][0] <= 1:
                raise ValueError(f"Invalid learned scale or clip for {name}")
            if name.endswith("o_proj") and not np.all(transforms["scale"] == 1):
                raise ValueError("Expected unit attention scale")
            learned[name] = {"kind": "flatquant", **{key: array.tolist() for key, array in transforms.items()}}
            mask = walsh[name]["policies"]["dyadic"]
            if len(mask["signs"]) != 128 or set(mask["signs"]) - {-1, 1} or mask["alpha"] != POLICY["dyadic_clip"]:
                raise ValueError(f"Unexpected dyadic signs or clip for {name}")
            dyadic[name] = {"kind": "walsh", "signs": mask["signs"], "alpha": mask["alpha"]}

    train = {}
    for name, block in fit["fit"].items():
        epoch = block["arms"]["one_epoch"]
        if epoch["selected"]["updates"] != 12 or epoch["selected"]["completed_epochs"] != 1:
            raise ValueError(f"Expected frozen one-epoch selection for {name}")
        train[name] = {"selection": {key: epoch["selected"][key] for key in ("seed", "updates", "validation_sse")},
                       "one_epoch_fit_and_selection_seconds": epoch["both_seeds_seconds"],
                       "original_30_fit_and_selection_seconds": block["arms"]["original_30"]["both_seeds_seconds"]}
    dyadic_seconds = {
        name: {bracket: median(sample["ms"] for sample in case["dyadic"]) / 1e3
               for bracket, case in walsh[name]["timing"]["confirmed"].items()}
        for name in names
    }
    return {"one_epoch": learned, "dyadic": dyadic}, {
        "new_calibration_seconds": 0.0, "reused_flatquant_a100_by_block": train,
        "reused_flatquant_setup_seconds": fit["timings"], "reused_dyadic_a100_p50_seconds_by_projection": dyadic_seconds,
        "hybrid_reuses_dyadic_times_for_down_projections_only": True,
    }


def evaluate(model, originals, arms, windows, ids, device, progress):
    captured = {name: [] for name in originals}

    def collect(name):
        def hook(_module, args):
            captured[name].append(args[0][:, PREFIX:, :].flatten(0, 1).cpu().numpy().copy())
        return hook

    handles = [module.register_forward_pre_hook(collect(name)) for name, module in originals.items()]
    scores = {name: [] for name in ("fp32", *arms)}
    timings = {name: dict(forward_and_transport_seconds=0.0, document_metrics_seconds=0.0) for name in scores}
    try:
        with torch.inference_mode():
            for start in range(0, len(windows), BATCH_DOCUMENTS):
                batch = windows[start:start + BATCH_DOCUMENTS]
                inputs = torch.from_numpy(batch[:, :-1].copy()).to(device)
                targets = torch.from_numpy(batch[:, PREFIX + 1:].copy())
                begin = clock(device)
                reference = log_probabilities(model, inputs, SCORED).cpu()
                timings["fp32"]["forward_and_transport_seconds"] += clock(device) - begin
                begin = perf_counter()
                ref_top1, ref_probs = reference.argmax(-1), reference.exp()
                scores["fp32"].append(document_scores(reference, targets, reference, ref_probs, ref_top1))
                timings["fp32"]["document_metrics_seconds"] += perf_counter() - begin
                for name, replacements in arms.items():
                    begin = clock(device)
                    with projection_replacements(model, originals, replacements):
                        prediction = log_probabilities(model, inputs, SCORED).cpu()
                    timings[name]["forward_and_transport_seconds"] += clock(device) - begin
                    begin = perf_counter()
                    scores[name].append(document_scores(prediction, targets, reference, ref_probs, ref_top1))
                    timings[name]["document_metrics_seconds"] += perf_counter() - begin
                    del prediction
                batch_scores = {name: {metric: value.tolist() for metric, value in scores[name][-1].items()}
                                for name in scores}
                done = start + len(batch)
                progress.write(json.dumps({"doc_ids": ids[start:done].tolist(), "scores": batch_scores}, allow_nan=False) + "\n")
                progress.flush()
                print(f"H2_HYBRID_SCORED {done}/{len(windows)}", flush=True)
                del reference, ref_probs
    finally:
        for handle in handles:
            handle.remove()
    return scores, timings, captured


def paired_tails(documents):
    output = {}
    for group in ("prose", "code", "pooled"):
        rows = [doc["policies"] for doc in documents if group == "pooled" or group == doc["domain"]]
        output[group] = {}
        for anchor in ("dyadic", "one_epoch", "fp32"):
            metrics = {}
            for metric in ("mean_nll", "mean_kl_fp32_to_policy"):
                delta = np.asarray([row["hybrid"][metric] - row[anchor][metric] for row in rows])
                metrics[metric] = {"mean": float(delta.mean()), "median": float(np.median(delta)),
                                   "p95": float(np.quantile(delta, .95)), "p99": float(np.quantile(delta, .99)),
                                   "max": float(delta.max()), "positive_documents": int(np.count_nonzero(delta > 0)),
                                   "documents_over_0p05_nats": int(np.count_nonzero(delta > .05))}
            output[group][f"hybrid_minus_{anchor}"] = metrics
    return output


def isolated_metrics(captured, weights, policies, ids, domains):
    docs, domains = np.repeat(ids, SCORED), np.repeat(domains, SCORED)
    isolated = {}
    for name, chunks in captured.items():
        rows, weight = np.concatenate(chunks), weights[name]
        if rows.shape != (len(docs), weight.shape[1]) or not np.isfinite(rows).all():
            raise ValueError(f"Unexpected clean projection capture for {name}")
        reference = squared_norm(rows @ weight.T)
        row_energy = squared_norm(rows.astype(np.float64))
        walsh = policies["dyadic"][name]
        signs = np.asarray(walsh["signs"], dtype=np.int64)
        out, activation, _ = score_mask(prepared_groups(rows, signs), signs, walsh["alpha"], weight)
        dyadic = summarize(out, activation.sum(axis=-1), reference, row_energy, docs, domains)
        learned = {key: np.asarray(policies["one_epoch"][name][key], dtype=np.float32) for key in FIELDS}
        out, activation = score_flatquant(rows, weight, learned, GROUPED)
        trained = summarize(out, activation, reference, row_energy, docs, domains)
        choice = POLICY["arms"]["hybrid"][POLICY["quantized_sites"].index(name)]
        isolated[name] = {"dyadic": dyadic, "one_epoch": trained, "one_epoch_vs_dyadic": compare_domains(trained, dyadic),
                          "hybrid_uses": choice,
                          "hybrid_vs_dyadic": compare_domains(trained if choice == "one_epoch" else dyadic, dyadic)}
    return isolated


def run(args):
    started = perf_counter()
    torch.set_num_threads(args.threads)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    device = torch.device(args.device)
    if device.type == "cuda" and (not torch.cuda.is_available() or torch.cuda.device_count() != 1
                                  or "A100" not in torch.cuda.get_device_name(0)):
        raise RuntimeError("Expose one CUDA A100 for the bounded evaluation")
    hardware = torch.cuda.get_device_name(0) if device.type == "cuda" else platform.processor()
    args.output_dir.mkdir(parents=True, exist_ok=False)
    names = tuple(POLICY["quantized_sites"])
    runtime = {"device": args.device, "hardware": hardware, "torch": torch.__version__, "cuda": torch.version.cuda,
               "transformers": transformers.__version__, "numpy": np.__version__, "python": platform.python_version(),
               "threads": args.threads, "batch_documents": BATCH_DOCUMENTS, "argv": sys.argv,
               "program_sha256": digest(Path(__file__)), "policy_sha256": POLICY_SHA}
    (args.output_dir / "environment.json").write_text(indented(runtime))
    print(f"H2_HYBRID_RUNTIME_READY {hardware}", flush=True)
    setup = {"torch_setup_seconds": perf_counter() - started}
    begin = perf_counter()
    windows, ids, domains, cohort = load_cohort(args)
    policies, calibration = policies_and_costs(args, names)
    setup["cohort_and_policy_verify_seconds"] = perf_counter() - begin
    print(f"H2_HYBRID_INPUTS_VERIFIED {len(ids)} documents", flush=True)
    begin = perf_counter()
    checksums = {name: digest(args.checkpoint / name) for name in ("config.json", "model.safetensors")}
    if any(CHECKPOINT_SHA256[name] != checksum for name, checksum in checksums.items()):
        raise ValueError("Unexpected pinned Qwen checkpoint checksum")
    setup["checkpoint_verify_seconds"] = perf_counter() - begin
    begin = perf_counter()
    model = transformers.AutoModelForCausalLM.from_pretrained(
        args.checkpoint, attn_implementation="eager", dtype=torch.float32, use_safetensors=True, local_files_only=True,
    ).eval().requires_grad_(False)
    setup["checkpoint_load_cpu_seconds"] = perf_counter() - begin
    begin = clock(device)
    originals = {name: model.get_submodule(name) for name in names}
    if any(module.bias is not None or module.weight.dtype != torch.float32 for module in originals.values()):
        raise ValueError("Unexpected bias or weight dtype at a replaced projection")
    weights = {name: module.weight.detach().numpy().astype(np.float64) for name, module in originals.items()}
    folded = {kind: {name: make_module(originals[name], settings[name]) for name in names}
              for kind, settings in policies.items()}
    setup["policy_weight_folds_seconds"] = clock(device) - begin
    begin = clock(device)
    placed = {kind: {name: DeviceLinear(module, device) for name, module in modules.items()}
              for kind, modules in folded.items()}
    arms = {arm: {name: placed[kind][name] for name, kind in zip(names, choices)}
            for arm, choices in POLICY["arms"].items() if choices}
    model.to(device)
    setup["model_and_policy_device_placement_seconds"] = clock(device) - begin
    (args.output_dir / "setup.json").write_text(indented({"timings": setup, "cohort": cohort, "calibration": calibration}))
    print("H2_HYBRID_MODEL_READY", flush=True)
    begin = clock(device)
    with (args.output_dir / "batches.jsonl").open("x") as progress:
        scores, times, captured = evaluate(model, originals, arms, windows, ids, device, progress)
    evaluator_wall = clock(device) - begin
    begin = perf_counter()
    summary, documents = aggregate({**scores, "reference": scores["dyadic"]}, ids, domains, SCORED)
    for group in summary.values():
        del group["policies"]["reference"]
    for doc in documents:
        del doc["policies"]["reference"]
    isolated = isolated_metrics(captured, weights, policies, ids, domains)
    analysis_seconds = perf_counter() - begin
    report = {"runtime": runtime, "cohort": cohort, "policy": POLICY, "checkpoint_sha256": checksums,
              "summary": summary, "document_scores": documents, "aggregate_reference": "dyadic",
              "paired_document_tails": paired_tails(documents),
              "paired_document_nll_bootstrap": {anchor: paired_nll_intervals(documents, anchor=anchor)
                                                for anchor in ("dyadic", "one_epoch")},
              "isolated_clean_activations": isolated, "calibration": calibration, "evaluation_setup_seconds": setup,
              "evaluation_seconds": {"wall": evaluator_wall, "by_arm": times, "analysis": analysis_seconds},
              "timing_scope": "End-to-end fake-quant evaluation with released CPU transforms, FP32 linear and model "
                              "forward on the named device, transport, and CPU document metrics."}
    (args.output_dir / "report.json").write_text(indented(report))
    print(f"H2_HYBRID_COMPLETE {len(ids)} documents", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("checkpoint", "original", "prior-fresh", "cohort", "parameters", "fit", "walsh-selection", "output-dir"):
        parser.add_argument(f"--{field}", type=Path, required=True)
    parser.add_argument("--device", choices=("cuda", "cpu"), default="cuda")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--smoke", type=int, choices=range(1, 7), help="fixed prefix of each cohort domain for CPU smoke")
    run(parser.parse_args())
