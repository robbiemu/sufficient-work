#!/usr/bin/env python3
"""Trace half-step decisions on fixed public Qwen inputs and paired trajectories."""

from __future__ import annotations

import argparse
from copy import deepcopy
from hashlib import sha256
import json
from pathlib import Path
import sys
from time import perf_counter
from unittest.mock import patch

import numpy as np
import torch
from torch.nn import functional as F
import transformers


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from replay_hybrid import (
    CHECKPOINT_SHA256, COHORT_SHA, POLICY, POLICY_SHA, SCORED, DeviceLinear, cohort_digest, digest,
    document_scores, indented, log_probabilities, make_module, policies_and_costs, projection_replacements,
)
from replay_hadamard_practical import Q, WIDTH, quantized_groups


SITES = sorted(POLICY["quantized_sites"], key=lambda name: (int(name.split(".")[2]), "mlp" in name))
HYBRID = dict(zip(POLICY["quantized_sites"], POLICY["arms"]["hybrid"]))
LANES = ("fp32", "hybrid")


def fingerprint(array, dtype):
    return sha256(np.ascontiguousarray(array, dtype=dtype).tobytes()).hexdigest()


def load_slice(cohort):
    manifest = json.loads((HERE / "slice.json").read_text())
    with np.load(cohort, allow_pickle=False) as data:
        windows = data["token_windows"]
        ids = data["window_doc_ids"]
        domains = data["window_domains"]
    if cohort_digest(ids, domains, windows) != COHORT_SHA or manifest["policy_sha256"] != POLICY_SHA:
        raise ValueError("Unexpected pinned cohort or policy")

    def rank(keys):
        return sha256((manifest["salt"] + "\x00" + "\x00".join(keys)).encode()).hexdigest()

    batches = []
    for domain, row in manifest["batches"].items():
        starts = [pos for pos in range(0, len(ids), 12) if np.all(domains[pos:pos + 12] == domain)]
        begin = min(starts, key=lambda pos: rank(ids[pos:pos + 12]))
        keys = ids[begin:begin + 12].tolist()
        endpoint = min(keys, key=lambda name: rank([name]))
        if (row["start"], row["ids"], row["traced_id"], row["rank"]) != (begin, keys, endpoint, rank(keys)):
            raise ValueError("The fixed slice does not match the predeclared hash rule")
        batches.append((windows[begin:begin + 12], keys, keys.index(endpoint)))
    return batches


def bins(module, rows, alpha):
    rotated = module.transform(rows.reshape(-1, rows.shape[-1]))
    groups = rotated.astype(np.float32).reshape(-1, WIDTH)
    peak = np.max(abs(groups), axis=-1, keepdims=True)
    decoded, scales = quantized_groups(groups, peak, alpha)
    ratio = np.zeros_like(decoded)
    np.divide(decoded, scales, out=ratio, where=scales > 0)
    codes = np.rint(ratio).astype(np.int8)
    np.testing.assert_array_equal(decoded, codes.astype(np.float64) * scales)
    output = decoded.reshape(rows.shape)
    np.testing.assert_array_equal(output.reshape(rotated.shape), module.quantize(rotated))
    return groups, scales, codes, output.astype(np.float32)


def folded_operands(module, rows, device):
    with torch.inference_mode(), patch.object(F, "linear", wraps=F.linear) as observed:
        out = module(torch.from_numpy(rows).to(device)).cpu().numpy()
    if observed.call_count != 1:
        raise ArithmeticError("Unexpected folded linear call count")
    inputs, weight, bias = observed.call_args.args
    if bias is not None:
        raise ArithmeticError("Expected bias-free folded projections")
    return inputs.cpu().numpy(), weight.cpu().numpy(), out


def same_input(released, policy, anchor, device):
    samples = anchor[:, [0, 1, 48, 59], :].copy()
    alpha = policy["clip"][0] if policy["kind"] == "flatquant" else policy["alpha"]
    _, scale, codes, decoded = bins(released, samples, alpha)
    base_x, base_w, base_y = folded_operands(released, samples, "cpu")
    actual_x, actual_w, actual_y = folded_operands(DeviceLinear(deepcopy(released), device), samples, device)
    np.testing.assert_array_equal(decoded, base_x)
    np.testing.assert_array_equal(base_x.view(np.uint32), actual_x.view(np.uint32))
    np.testing.assert_array_equal(base_w.view(np.uint32), actual_w.view(np.uint32))
    if str(device) == "cpu":
        np.testing.assert_array_equal(base_y, actual_y)
    direct = base_x.astype(np.float64) @ base_w.astype(np.float64).T
    return {"payload_exact": True, "folded_weight_transport_exact": True, "codes_checked": int(codes.size),
            "input_sha256": fingerprint(samples, "<f4"), "code_sha256": fingerprint(codes, "i1"),
            "scale_sha256": fingerprint(scale, "<f4"), "decoded_sha256": fingerprint(decoded, "<f4"),
            "folded_weight_sha256": fingerprint(base_w, "<f4"),
            "cpu_linear_vs_float64_max_abs": float(np.max(abs(base_y - direct))),
            "adapter_linear_vs_float64_max_abs": float(np.max(abs(actual_y - direct))),
            "adapter_cpu_linear_max_abs": float(np.max(abs(actual_y - base_y)))}


def trace(model, originals, released, batches, device):
    model.to(device)
    adapters = {name: DeviceLinear(deepcopy(released[name]), device) for name in SITES}
    rows = {arm: {name: [] for name in SITES} for arm in LANES}
    scores = {arm: {} for arm in LANES}

    def run(modules, arm, traced, inputs):
        def collect(name):
            def hook(_module, args):
                sample = args[0][traced].detach().cpu().numpy().copy()
                if sample.shape != (60, originals[name].in_features) or sample.dtype != np.float32:
                    raise ValueError(f"Unexpected capture at {name}")
                rows[arm][name].append(sample)
            return hook

        handles = [mod.register_forward_pre_hook(collect(name)) for name, mod in modules.items()]
        try:
            with projection_replacements(model, originals, modules):
                return log_probabilities(model, inputs, SCORED).cpu()
        finally:
            for handle in handles:
                handle.remove()

    with torch.inference_mode():
        for windows, keys, traced in batches:
            inputs = torch.from_numpy(windows[:, :-1].copy()).to(device)
            targets = torch.from_numpy(windows[:, -SCORED:].copy())
            reference = run(originals, "fp32", traced, inputs)
            top1, probs = reference.argmax(-1), reference.exp()
            outputs = {"fp32": reference, "hybrid": run(adapters, "hybrid", traced, inputs)}
            for arm, logs in outputs.items():
                result = document_scores(logs, targets, reference, probs, top1)
                for i, key in enumerate(keys):
                    scores[arm][key] = {m: float(v[i]) for m, v in result.items()}
    return {arm: {name: np.stack(chunks) for name, chunks in by_site.items()} for arm, by_site in rows.items()}, scores


def pre_level(group, scale):
    safe = np.where(scale == 0, np.float32(1), scale)
    inv = np.float32(1) / safe
    return float(group * inv) if np.isfinite(inv) else float(group / safe)


def difference(released, policies, reference, other):
    panel = {}
    for arm in LANES:
        panel[arm] = {}
        for name in SITES:
            x, y = reference[arm][name], other[arm][name]
            a = policies[name]
            alpha = a["clip"][0] if a["kind"] == "flatquant" else a["alpha"]
            gx, sx, cx, _ = bins(released[name], x, alpha)
            gy, sy, cy, _ = bins(released[name], y, alpha)
            changed = cx != cy
            continuous = y.astype(np.float64) - x
            value = {"input_max_abs": float(np.max(abs(continuous))),
                     "input_relative_l2": float(np.linalg.norm(continuous) / np.linalg.norm(x)),
                     "code_count": int(cx.size), "changed_codes": int(np.count_nonzero(changed)),
                     "changed_group_scales": int(np.count_nonzero(sx != sy))}
            if np.any(changed):
                row, channel = np.unravel_index(np.argmax(changed), cx.shape)
                doc, token, feature = (int(index) for index in np.unravel_index(row * WIDTH + channel, x.shape))
                # Holding the other lane's scales fixed isolates the integer-code contribution.
                bin_jump = ((cy.astype(np.float32) - cx) * sy).reshape(-1, x.shape[-1])
                weight = released[name].weight.detach().numpy().astype(np.float64)
                projected = bin_jump.astype(np.float64) @ weight.T
                value["first_code_change"] = {"traced_document_index": doc, "token_position": token,
                                              "transformed_feature": feature,
                                              "reference_code": int(cx[row, channel]), "other_code": int(cy[row, channel]),
                                              "reference_scaled": pre_level(gx[row, channel], sx[row, 0]),
                                              "other_scaled": pre_level(gy[row, channel], sy[row, 0])}
                value["linear_output_bin_only_max_abs"] = float(np.max(abs(projected)))
            panel[arm][name] = value
    first = {arm: next((name for name in SITES if panel[arm][name]["changed_codes"]), None) for arm in LANES}
    return {"first_changed_code_by_lane": first, "chronological_sites": SITES, "sites": panel}


def save_trace(path, rows, scores, parity):
    payload = {f"{arm}_{i}": rows[arm][name] for arm in LANES for i, name in enumerate(SITES)}
    metadata = {"slice_sha256": digest(HERE / "slice.json"), "policy_sha256": POLICY_SHA,
                "scores": scores, "parity": parity}
    with path.open("xb") as stream:
        np.savez_compressed(stream, metadata=np.asarray(json.dumps(metadata)), **payload)


def load_trace(path):
    with np.load(path, allow_pickle=False) as archive:
        metadata = json.loads(str(archive["metadata"]))
        if metadata["slice_sha256"] != digest(HERE / "slice.json") or metadata["policy_sha256"] != POLICY_SHA:
            raise ValueError("Reference traces are from a different policy or slice")
        rows = {arm: {name: archive[f"{arm}_{i}"] for i, name in enumerate(SITES)} for arm in LANES}
    return rows, metadata["scores"], metadata["parity"]


def score_deltas(reference, other):
    values = {}
    for arm in LANES:
        delta = np.asarray([row["mean_nll"] - reference[arm][key]["mean_nll"] for key, row in other[arm].items()])
        values[arm] = {"documents": len(delta), "mean_nll_delta": float(delta.mean()),
                       "rms_nll_delta": float(np.sqrt(np.mean(delta * delta))),
                       "max_abs_nll_delta": float(np.max(abs(delta)))}
    return values


def run(args):
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    start = perf_counter()
    batches = load_slice(args.cohort)
    for name in ("config.json", "model.safetensors"):
        if digest(args.checkpoint / name) != CHECKPOINT_SHA256[name]:
            raise ValueError(f"Unexpected checkpoint input {name}")
    variants, _ = policies_and_costs(args, tuple(POLICY["quantized_sites"]))
    policies = {name: variants[HYBRID[name]][name] for name in SITES}
    model = transformers.AutoModelForCausalLM.from_pretrained(args.checkpoint, local_files_only=True,
        use_safetensors=True, attn_implementation="eager", dtype=torch.float32).eval().requires_grad_(False)
    originals = {name: model.get_submodule(name) for name in SITES}
    released = {name: make_module(originals[name], policy) for name, policy in policies.items()}
    setup = perf_counter() - start
    start = perf_counter()
    rows, scores = trace(model, originals, released, batches, torch.device("cpu"))
    elapsed = {"cpu_trajectory_seconds": perf_counter() - start}
    own_parity = {name: same_input(released[name], policies[name], rows["fp32"][name], "cpu") for name in SITES}
    result = {"runtime": {"torch": torch.__version__, "numpy": np.__version__, "transformers": transformers.__version__},
              "slice_sha256": digest(HERE / "slice.json"), "source_sha256": digest(Path(__file__)),
              "setup_seconds": setup, "elapsed": elapsed, "cpu_same_input": own_parity, "cpu_scores": scores}
    if args.reference:
        ref_rows, ref_scores, ref_parity = load_trace(args.reference)
        rerun = {name: same_input(released[name], policies[name], ref_rows["fp32"][name], "cpu") for name in SITES}
        fields = ("input_sha256", "code_sha256", "scale_sha256", "decoded_sha256", "folded_weight_sha256")
        result["reference"] = {"trace_sha256": digest(args.reference),
                               "identical_input_fingerprints_match": {
                                   name: {field: rerun[name][field] == ref_parity[name][field] for field in fields}
                                   for name in SITES},
                               "trajectory": difference(released, policies, ref_rows, rows),
                               "score_deltas": score_deltas(ref_scores, scores)}
    if args.paired_cuda:
        if not torch.cuda.is_available() or torch.cuda.device_count() != 1 or "A100" not in torch.cuda.get_device_name(0):
            raise RuntimeError("The paired replay requires one attached A100")
        start = perf_counter()
        device = torch.device("cuda")
        parity = {name: same_input(released[name], policies[name], rows["fp32"][name], device) for name in SITES}
        cuda_rows, cuda_scores = trace(model, originals, released, batches, device)
        torch.cuda.synchronize()
        elapsed["cuda_same_input_and_trajectory_seconds"] = perf_counter() - start
        result["paired_cuda"] = {"hardware": torch.cuda.get_device_name(0), "same_input": parity, "scores": cuda_scores,
                                 "trajectory": difference(released, policies, rows, cuda_rows),
                                 "score_deltas": score_deltas(scores, cuda_scores)}
    if args.save_reference:
        save_trace(args.save_reference, rows, scores, own_parity)
    with args.output.open("x") as stream:
        stream.write(indented(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("checkpoint", "cohort", "parameters", "fit", "walsh-selection", "output"):
        parser.add_argument(f"--{field}", type=Path, required=True)
    parser.add_argument("--reference", type=Path, help="Previously saved CPU trace to compare on identical bytes")
    parser.add_argument("--save-reference", type=Path, help="Optional small CPU trace bundle for another host runtime")
    parser.add_argument("--paired-cuda", action="store_true", help="Reuse the same host library and run one CPU and one A100 pass")
    run(parser.parse_args())
