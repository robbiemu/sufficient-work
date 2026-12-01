#!/usr/bin/env python3
"""Replay the Atom and QuaRot activation methods on four frozen Qwen projections."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
from statistics import median
from time import perf_counter

import numpy as np

from replay_hadamard_matched_clip import ALPHA, digest
from replay_hadamard_practical import DOMAINS, WIDTH, prepared_groups, quantized_groups, score_mask, summarize
from replay_hadamard_signs import walsh


ATOM_KEEPERS = 128
ATOM_PEAK_FLOOR = 1e-5
QUAROT_PALEY_PRIMES = {896: 13, 4864: 37}
THREAD_VARS = ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")
SOURCES = {
    "atom_paper": "https://proceedings.mlsys.org/paper_files/paper/2024/file/5edb57c05c81d04beb716ef1d542fe9e-Paper-Conference.pdf",
    "atom_reorder": "https://github.com/efeslab/Atom/blob/main/model/outlier.py#L8-L29",
    "atom_sort": "https://github.com/efeslab/Atom/blob/main/model/outlier.py#L192-L229",
    "atom_quantizer": "https://github.com/efeslab/Atom/blob/main/model/quant.py#L98-L213",
    "quarot_paper": "https://papers.nips.cc/paper_files/paper/2024/file/b5b939436789f76f08b9d0da5e81af7c-Paper-Conference.pdf",
    "quarot_transform": "https://github.com/spcl/QuaRot/blob/main/fake_quant/hadamard_utils.py#L3-L95",
    "quarot_order28_table": "https://github.com/spcl/QuaRot/blob/main/fake_quant/hadamard_utils.py#L261-L373",
    "quarot_quantizer": "https://github.com/spcl/QuaRot/blob/main/fake_quant/quant_utils.py#L7-L162",
    "quarot_model_setup": "https://github.com/spcl/QuaRot/blob/main/fake_quant/main.py#L22-L43",
    "quarot_model_support": "https://github.com/spcl/QuaRot/blob/main/fake_quant/model_utils.py#L56-L72",
    "qwen_config": "https://huggingface.co/Qwen/Qwen2.5-0.5B/blob/060db6499f32faf8b98477b0a26969ef7d8b9987/config.json",
}


def atom_order(calibration):
    """Sort channels by calibration sum of squares, breaking ties by input index."""
    second_moment = np.einsum("ij,ij->j", calibration, calibration, dtype=np.float64)
    return np.argsort(second_moment, stable=True)


def source_quantize(rows, group_width, *, clip=ALPHA, max_code=7, peak_floor=0.0):
    """Apply the released fake-quantizer range and FP32 scale arithmetic."""
    groups = np.asarray(rows, dtype=np.float32).reshape(-1, group_width)
    peak = np.maximum(np.max(np.abs(groups), axis=-1, keepdims=True), np.float32(peak_floor))
    scale = (peak * np.float32(clip)) / np.float32(max_code)
    divisor = np.where(scale == 0, np.float32(1), scale)
    codes = np.clip(np.rint(groups / divisor), -max_code - 1, max_code)
    return (codes * scale).reshape(rows.shape)


def backend_quantize(rows, group_width):
    """Use the arithmetic and code range of the shared Walsh A4 backend."""
    groups = np.asarray(rows, dtype=np.float32).reshape(-1, group_width)
    dequantized, _ = quantized_groups(groups, np.max(np.abs(groups), axis=-1, keepdims=True), ALPHA)
    return dequantized.reshape(rows.shape)


def atom_quantize_reordered(rows, *, keepers=ATOM_KEEPERS, matched_backend=False):
    """Quantize channels already sorted by Atom's calibration order."""
    normal = rows[..., :-keepers] if keepers else rows
    if matched_backend:
        quantized = backend_quantize(normal, WIDTH)
    else:
        quantized = source_quantize(normal, WIDTH, peak_floor=ATOM_PEAK_FLOOR)
    if not keepers:
        return quantized
    high = source_quantize(rows[..., -keepers:], keepers, clip=1.0, max_code=127, peak_floor=ATOM_PEAK_FLOOR)
    return np.concatenate((quantized, high), axis=-1)


def quarot_factor(width):
    """Construct the small Paley II factor for a full-width local Hadamard."""
    prime = QUAROT_PALEY_PRIMES[width]
    character = np.full(prime, -1, dtype=np.float64)
    character[0] = 0
    nonzero = np.arange(1, prime)
    character[nonzero ** 2 % prime] = 1
    field = np.arange(prime)
    conference = np.ones((prime + 1, prime + 1), dtype=np.float64)
    conference[0, 0] = 0
    conference[1:, 1:] = character[(field[:, None] - field) % prime]
    identity = np.eye(prime + 1)
    plus, minus = conference + identity, conference - identity
    return np.block([[plus, minus], [minus, -plus]])


def quarot_rotate(rows, factor):
    """Apply (Paley factor ⊗ Sylvester factor) / sqrt(width) over the final axis."""
    width = rows.shape[-1]
    size = factor.shape[0]
    if width % size:
        raise ValueError("rotation dimensions differ from the input")
    groups = rows.reshape(-1, size, width // size)
    return (factor @ walsh(groups)).reshape(rows.shape) / np.sqrt(width)


def storage(width, *, group_width=WIDTH, keepers=0):
    low_groups = (width - keepers) // group_width
    high_groups = int(keepers > 0)
    payload_bits = 4 * (width - keepers) + 8 * keepers
    scale_bytes = 2 * (low_groups + high_groups)
    return {
        "int4_channels": width - keepers,
        "int8_channels": keepers,
        "int4_scales_per_token": low_groups,
        "int8_scales_per_token": high_groups,
        "payload_bits_per_token": payload_bits,
        "extra_payload_bits_over_all_a4_per_token": 4 * keepers,
        "assumed_fp16_scale_bytes_per_token": scale_bytes,
        "scale_bytes_delta_vs_all_a4_group128_per_token": scale_bytes - 2 * (width // WIDTH),
        "effective_bits_per_activation_with_fp16_scales": (payload_bits + 8 * scale_bytes) / width,
    }


def measure_setup(setup, repeats):
    setup()  # Warm the numeric path once before timing.
    times = []
    for _ in range(repeats):
        start = perf_counter()
        result = setup()
        times.append(perf_counter() - start)
    return result, {"median_seconds": median(times), "seconds": times}


def paired(candidate, baseline):
    result = {}
    for domain in DOMAINS:
        trial, reference = candidate[domain], baseline[domain]
        docs = trial["doc_sse"]
        if docs.keys() != reference["doc_sse"].keys():
            raise ValueError("unpaired documents")
        result[domain] = {
            "relative_layer_sse": trial["layer_sse"] / reference["layer_sse"],
            "relative_token_p99": trial["token_p99"] / reference["token_p99"],
            "documents_worse_by_over_10_percent": sum(
                error > 1.10 * reference["doc_sse"][doc] for doc, error in docs.items()
            ),
            "n_documents": len(docs),
        }
    return result


def evaluate_projection(calibration, rows, weight, bias, docs, domains, prior, repeats):
    width = rows.shape[-1]
    order, atom_calibration_time = measure_setup(lambda: atom_order(calibration), repeats)
    atom_weight, atom_fold_time = measure_setup(lambda: np.ascontiguousarray(weight[:, order]), repeats)
    factor, quarot_setup_time = measure_setup(lambda: quarot_factor(width), repeats)
    quarot_weight, quarot_fold_time = measure_setup(lambda: quarot_rotate(weight, factor), repeats)
    np.testing.assert_array_equal(factor @ factor.T, np.eye(len(factor)) * len(factor))
    reference_rows = rows @ weight.T + bias
    reference = np.einsum("ij,ij->i", reference_rows, reference_rows)
    del reference_rows
    input_energy = np.einsum("ij,ij->i", rows, rows, dtype=np.float64)
    output_check = rows[:12] @ weight.T
    reordered = rows[:, order]
    rotated = quarot_rotate(rows, factor)
    atom_replay = reordered[:12] @ atom_weight.T
    quarot_replay = rotated[:12] @ quarot_weight.T
    np.testing.assert_allclose(atom_replay, output_check, rtol=1e-10, atol=1e-10)
    np.testing.assert_allclose(quarot_replay, output_check, rtol=1e-10, atol=1e-10)
    np.testing.assert_allclose(quarot_rotate(rotated[:12], factor), rows[:12], rtol=1e-10, atol=1e-10)

    metrics = {}
    layouts = {}

    def store(name, out, activation, *, group_width=WIDTH, keepers=0):
        summary = summarize(out, activation, reference, input_energy, docs, domains)
        for domain, by_domain in summary.items():
            by_domain["activation_sse"] = float(activation[domains == domain].sum())
        metrics[name] = summary
        layouts[name] = storage(width, group_width=group_width, keepers=keepers)

    def score(name, quantized, original, folded_weight, *, group_width=WIDTH, keepers=0):
        residual = np.subtract(quantized, original, dtype=np.float64)
        activation = np.einsum("ij,ij->i", residual, residual)
        if keepers:
            low = residual[:, :-keepers] @ folded_weight[:, :-keepers].T
            high = residual[:, -keepers:] @ folded_weight[:, -keepers:].T
            output = low + high
        else:
            output = residual @ folded_weight.T
        out = np.einsum("ij,ij->i", output, output)
        store(name, out, activation, group_width=group_width, keepers=keepers)
        if keepers:
            for domain, by_domain in metrics[name].items():
                select = domains == domain
                low_part, high_part = low[select], high[select]
                energies = {
                    "a4_layer_sse": float(np.einsum("ij,ij->", low_part, low_part)),
                    "a8_layer_sse": float(np.einsum("ij,ij->", high_part, high_part)),
                    "cross_term": 2 * float(np.einsum("ij,ij->", low_part, high_part)),
                }
                np.testing.assert_allclose(sum(energies.values()), by_domain["layer_sse"], rtol=1e-11)
                by_domain["output_error_components"] = energies
                denominator = float(reference[select].sum())
                by_domain["output_error_components_nmse"] = {
                    name.removesuffix("_sse"): error / denominator for name, error in energies.items()
                }

    score("identity_group128_native", source_quantize(rows, WIDTH, peak_floor=ATOM_PEAK_FLOOR), rows, weight)
    score("identity_group128_backend", backend_quantize(rows, WIDTH), rows, weight)
    for suffix, backend in (("", False), ("_backend", True)):
        for arm, keepers in (("atom_mixed", ATOM_KEEPERS), ("atom_reordered_a4", 0)):
            quantized = atom_quantize_reordered(reordered, keepers=keepers, matched_backend=backend)
            score(arm + suffix, quantized, reordered, atom_weight, keepers=keepers)
        quantize = backend_quantize if backend else source_quantize
        score("quarot_token" + suffix, quantize(rotated, width), rotated, quarot_weight, group_width=width)
        score("quarot_group128" + suffix, quantize(rotated, WIDTH), rotated, quarot_weight)

    for name in ("plain", "dyadic"):
        policy = prior["metrics"][name]
        signs = np.asarray(policy["policy"]["signs"], dtype=np.int64)
        out, activation, _ = score_mask(prepared_groups(rows, signs), signs, ALPHA, weight)
        label = "walsh_" + name
        store(label, out, activation.sum(axis=-1))
        for domain in DOMAINS:
            keys = ("layer_sse", "layer_nmse", "activation_nmse", "token_p99")
            np.testing.assert_allclose([metrics[label][domain][key] for key in keys],
                                       [policy["fresh"][domain][key] for key in keys], rtol=1e-12)

    comparisons = {
        baseline: {name: paired(fresh, metrics[baseline]) for name, fresh in metrics.items() if name != baseline}
        for baseline in ("walsh_plain", "walsh_dyadic", "atom_mixed", "quarot_token")
    }
    return {
        "weight_shape": list(weight.shape),
        "atom_order": order.tolist(),
        "atom_keeper_indices_in_reordered_order": order[-ATOM_KEEPERS:].tolist(),
        "quarot_factor_orders": [len(factor), width // len(factor)],
        "quarot_paley_prime": QUAROT_PALEY_PRIMES[width],
        "quarot_paley_factor_row_major_int8_sha256": sha256(factor.astype(np.int8).tobytes()).hexdigest(),
        "timings": {
            "atom_calibration_from_captured_rows": atom_calibration_time,
            "atom_weight_permutation": atom_fold_time,
            "quarot_data_calibration_seconds": 0,
            "quarot_paley_factor_construction": quarot_setup_time,
            "quarot_weight_rotation": quarot_fold_time,
        },
        "unquantized_fold_max_abs_difference_first_12_tokens": {
            "atom": float(np.max(np.abs(atom_replay - output_check))),
            "quarot": float(np.max(np.abs(quarot_replay - output_check))),
        },
        "activation_storage": layouts,
        "fresh": metrics,
        "paired_against": comparisons,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "fresh", "matched", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--setup-repeats", type=int, default=7)
    args = parser.parse_args()
    if args.setup_repeats < 1:
        parser.error("--setup-repeats must be positive")

    original_sha, fresh_sha, matched_sha = map(digest, (args.original, args.fresh, args.matched))
    matched = json.loads(args.matched.read_text())
    if (matched["original_sha256"], matched["fresh_sha256"], matched["alpha"], matched["group_width"]) != (
        original_sha, fresh_sha, ALPHA, WIDTH
    ):
        raise ValueError("the Walsh report does not match the captures or backend parameters")
    report = {
        "original_sha256": original_sha, "fresh_sha256": fresh_sha, "matched_walsh_sha256": matched_sha,
        "numpy_version": np.__version__, "platform": platform.platform(),
        "blas": np.__config__.CONFIG["Build Dependencies"]["blas"],
        "thread_env": {name: os.environ.get(name) for name in THREAD_VARS},
        "setup_repeats": args.setup_repeats,
        "timing_scope": "One warm-up per operation. Timings start from loaded arrays and exclude capture, accuracy scoring and orthogonality checks.",
        "scope": "Activation-only projection replay. Frozen checkpoint weights and bias, with equivalent column permutation or rotation. Output and squared errors evaluated in FP64.",
        "atom": {
            "selection": "Ascending calibration input sum of squares, stable in input index; the last 128 channels are keepers for atom_mixed.",
            "a4": {"clip": ALPHA, "group_width": WIDTH, "code_range": [-8, 7], "peak_floor": ATOM_PEAK_FLOOR},
            "a8": {"clip": 1.0, "group_width": ATOM_KEEPERS, "code_range": [-128, 127], "peak_floor": ATOM_PEAK_FLOOR},
            "model_support": "Local permutation of the captured Qwen activations and matching checkpoint weights. The official Atom model wrappers target Llama, OPT and Mixtral, with head-width assumptions in their outlier/KV bookkeeping.",
            "identity_control": "Original channel order with the same grouped A4 quantizer as the sorted all-A4 ablation.",
        },
        "quarot": {
            "a4": {"clip": ALPHA, "group_widths": ["full token", WIDTH], "code_range": [-8, 7], "peak_floor": 0},
            "rotation": "Deterministic full-width orthogonal local Hadamard. A symmetric Paley II factor of order 2(p+1) times a power-of-two Walsh factor in natural order, normalized by sqrt(input width).",
            "model_support": "The official fake-quant model loader lacks Qwen support. Its Hadamard helper supports 896, while the 14-head attention fusion path and 4864-wide MLP input require a local adaptation. This replay applies the entire rotation at each measured projection, with frozen upstream activations and weights.",
            "order28_verification": "The generated order-28 factor equals the released QuaRot get_had28() table entry for entry. The linked table has the same row-major INT8 SHA-256 reported here for width 896.",
            "basis_choice": "Captured o_proj and down_proj inputs are internal activations. QuaRot uses fixed Hadamards there and a randomized global rotation in the residual stream. Local Paley factors generate the two widths with one deterministic convention and use no token data.",
        },
        "quantizer_arithmetic": {
            "native": "Nearest ties to even after division by FP32 scale. Scale is FP32 clip*max(abs(group),peak_floor)/positive_max. Dequantized in FP32; zero groups decode to zero.",
            "backend": "All backend-suffixed A4 variants and Walsh controls use the shared FP32 cast, .90 peak/7, reciprocal multiply, ties to even and [-7,7] codes, with FP64 dequantized values in the scoring harness. Atom keepers retain their released A8 quantizer.",
            "scale_accounting": "Two bytes per scale for all layouts, excluding static transform/permutation state and any hardware-specific padding. This is storage accounting, while the replay uses FP32 scale arithmetic.",
        },
        "sources": SOURCES, "projections": {},
    }
    with np.load(args.original, allow_pickle=False) as original, np.load(args.fresh, allow_pickle=False) as fresh:
        metadata = json.loads(str(fresh["metadata_json"]))
        original_meta = json.loads(str(original["metadata_json"]))
        names = original["projection_names"]
        if (metadata["original_sha256"] != original_sha or metadata["revision"] != original_meta["revision"]
                or metadata["revision"] != matched["checkpoint_revision"]
                or not np.array_equal(names, fresh["projection_names"]) or set(names) != set(matched["projections"])):
            raise ValueError("the fresh fixture does not match the original checkpoint or projection list")
        old_ids, new_ids = (set(bundle["window_doc_ids"]) for bundle in (original, fresh))
        old_windows, new_windows = (set(map(tuple, bundle["token_windows"])) for bundle in (original, fresh))
        if (old_ids & new_ids or old_windows & new_windows or len(new_windows) != len(new_ids)
                or len(new_ids) != len(fresh["window_doc_ids"])):
            raise ValueError("fresh evaluation repeated a document or token window")
        cal = original["splits"] == "cal"
        docs, domains = fresh["doc_ids"], fresh["domains"]
        cal_docs, cal_domains = original["doc_ids"][cal], original["domains"][cal]
        report["checkpoint_revision"] = metadata["revision"]
        report["dataset"] = {}
        for partition, ids, labels in (("cal", cal_docs, cal_domains), ("fresh", docs, domains)):
            report["dataset"][partition] = {
                domain: {"tokens": int((labels == domain).sum()), "documents": len(set(ids[labels == domain]))}
                for domain in DOMAINS
            }
        for i, projection in enumerate(names):
            calibration = original[f"p{i}_x"][cal]
            rows = fresh[f"p{i}_x"]
            weight = np.asarray(original[f"p{i}_w"], dtype=np.float64, order="C")
            bias_key = f"p{i}_b"
            bias = original[bias_key] if bias_key in original else 0
            width = weight.shape[-1]
            if width not in QUAROT_PALEY_PRIMES or any(
                x.dtype != np.float32 or x.shape[-1] != width or not np.isfinite(x).all()
                for x in (calibration, rows)
            ) or not np.isfinite(weight).all():
                raise ValueError(f"invalid activation or weight capture for {projection}")
            report["projections"][projection] = evaluate_projection(
                calibration, rows, weight, bias, docs, domains, matched["projections"][projection], args.setup_repeats
            )
            print(f"Completed {projection}", flush=True)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
