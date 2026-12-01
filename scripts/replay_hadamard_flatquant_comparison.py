#!/usr/bin/env python3
"""Fit FlatQuant-style activation transformations for the frozen Qwen projections."""

import argparse
import hashlib
from itertools import product
import json
from math import isqrt
import os
from pathlib import Path
import platform
from time import perf_counter

import numpy as np
import torch
from torch import nn

from replay_hadamard_layers import squared_norm
from replay_hadamard_practical import DOMAINS, Q, WIDTH, quantized_groups, summarize


GROUPED = "common_g128"
NATIVE = "native_per_token"
TRACKS = (GROUPED, NATIVE)
TRAIN_SEED = 20261129
INITIALIZATIONS = ("random_one", "random_sq")
UPSTREAM = "https://github.com/ruikangliu/FlatQuant"
UPSTREAM_REVISION = "9d88ffcb7d2c6bda59fb5c44dad36adc101aadb1"
PAPER = "https://arxiv.org/html/2410.09426v4#S3.SS1"


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            result.update(block)
    return result.hexdigest()


def factor_sizes(width):
    left = next(factor for factor in range(isqrt(width), 0, -1) if width % factor == 0)
    return left, width // left


def random_orthogonal(size, generator):
    matrix, triangular = np.linalg.qr(generator.standard_normal((size, size)))
    return torch.from_numpy((matrix * np.sign(np.diag(triangular))).astype(np.float32))


def kron_matmul(rows, left, right):
    """Apply a Kronecker product to row vectors without materializing it."""
    matrices = rows.reshape(-1, left.shape[0], right.shape[0])
    return ((left.T @ matrices) @ right).reshape(rows.shape)


def fake_quant(values, activ_clip, track):
    if track == GROUPED:
        groups = values.reshape(-1, WIDTH)
        scale = groups.abs().amax(dim=-1, keepdim=True) * (activ_clip[0] / Q)
        safe = torch.where(scale == 0, 1.0, scale)
        levels = groups * safe.reciprocal()
        minimum = -Q
    else:
        groups = values
        positive = groups.amax(dim=-1, keepdim=True).clamp(min=0) * activ_clip[0]
        negative = (-groups.amin(dim=-1, keepdim=True)).clamp(min=0) * activ_clip[1]
        scale = torch.maximum(positive, negative) / Q
        safe = torch.where(scale == 0, 1.0, scale)
        levels = groups / safe
        minimum = -Q - 1
    rounded = levels + (levels.round() - levels).detach()
    return (rounded.clamp(min=minimum, max=Q) * scale).reshape(values.shape)


class Transform(nn.Module):
    def __init__(self, x, weight, track, initialization, seed, sizes=None, learn_scale=True):
        super().__init__()
        generator = np.random.default_rng(seed)
        left, right = sizes or factor_sizes(x.shape[-1])
        self.left = nn.Parameter(random_orthogonal(left, generator))
        self.right = nn.Parameter(random_orthogonal(right, generator))
        scale = torch.ones(x.shape[-1])
        if learn_scale and initialization == "random_sq":
            weight_peak = weight.abs().amax(dim=0).clamp(min=1e-5)
            input_peak = x.abs().amax(dim=0).clamp(min=1e-5)
            scale = (weight_peak / input_peak).sqrt()
        self.log_scale = nn.Parameter(scale.log(), requires_grad=learn_scale)
        self.clip_logits = nn.Parameter(torch.full((1 if track == GROUPED else 2,), 4.0))
        self.track = track

    def error(self, x):
        scale = self.log_scale.exp()
        transformed = kron_matmul(x * scale, self.left, self.right)
        delta = fake_quant(transformed, self.clip_logits.sigmoid(), self.track) - transformed
        left_inverse = self.left.double().inverse().to(x)
        right_inverse = self.right.double().inverse().to(x)
        return kron_matmul(delta, left_inverse, right_inverse) / scale

    def numpy_parameters(self):
        return {"left": self.left.detach().numpy().copy(), "right": self.right.detach().numpy().copy(),
                "scale": self.log_scale.detach().exp().numpy(), "clip": self.clip_logits.detach().sigmoid().numpy()}


def optimize(n_cal, n_val, make_transforms, error, args, index):
    fit_start = perf_counter()
    candidates = []
    trials = []
    for epochs, (trial_index, initialization) in product(args.epochs, enumerate(INITIALIZATIONS)):
        start = perf_counter()
        checkpoints = set(range(0, epochs + 1, args.validate_every)) | {epochs}
        seed = TRAIN_SEED + index * 100 + trial_index
        generator = torch.Generator().manual_seed(seed)
        transforms = make_transforms(initialization, seed)
        matrices_and_scales = [p for t in transforms for p in (t.left, t.right, t.log_scale) if p.requires_grad]
        optimizer = torch.optim.AdamW([
            {"params": matrices_and_scales, "lr": 5e-3},
            {"params": [t.clip_logits for t in transforms], "lr": 5e-2},
        ])
        n_batches = (n_cal + args.batch_rows - 1) // args.batch_rows
        scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(optimizer, epochs * n_batches, eta_min=5e-6)
        trace = []
        best = None
        for epoch in range(epochs + 1):
            if epoch in checkpoints:
                with torch.no_grad():
                    cal_sse = sum(error(transforms, batch, False).square().sum().item()
                                  for batch in torch.arange(n_cal).split(256))
                    val_sse = sum(error(transforms, batch, True).square().sum().item()
                                  for batch in torch.arange(n_val).split(256))
                if not np.isfinite(cal_sse + val_sse):
                    raise ArithmeticError(f"nonfinite FlatQuant fitting loss at epoch {epoch}")
                trace.append({"epoch": epoch, "schedule_epochs": epochs, "calibration_sse": cal_sse,
                              "validation_sse": val_sse})
                if best is None or val_sse < best[0]["validation_sse"]:
                    best = trace[-1], tuple(t.numpy_parameters() for t in transforms)
            if epoch == epochs:
                break
            for indices in torch.randperm(n_cal, generator=generator).split(args.batch_rows):
                optimizer.zero_grad(set_to_none=True)
                loss = error(transforms, indices, False).square().mean()
                (loss / loss.detach().clamp(min=1e-20)).backward()
                optimizer.step()
                scheduler.step()
        trials.append({"initialization": initialization, "seed": seed, "schedule_epochs": epochs, "checkpoints": trace,
                       "seconds": perf_counter() - start})
        candidates.append((best, initialization))
    (checkpoint, parameters), initialization = min(candidates, key=lambda item: item[0][0]["validation_sse"])
    timing = {"seconds": perf_counter() - fit_start, "trials": trials}
    return parameters, {"checkpoint": {**checkpoint, "initialization": initialization}, "timing": timing}


def fit(x, weight, val, track, args, projection_index):
    x, weight, val = map(torch.from_numpy, (x, weight, val))

    def make_transforms(initialization, seed):
        return (Transform(x, weight, track, initialization, seed),)

    def error(transforms, indices, validating):
        rows = val if validating else x
        return transforms[0].error(rows[indices]) @ weight.T

    (parameters,), fit_result = optimize(len(x), len(val), make_transforms, error, args, projection_index)
    return parameters, fit_result


def numpy_kron_matmul(rows, left, right):
    matrices = rows.reshape(-1, len(left), len(right))
    return ((left.T @ matrices) @ right).reshape(rows.shape)


def score(rows, weight, parameters, track):
    left, right = (parameters[key].astype(np.float64) for key in ("left", "right"))
    scale = parameters["scale"].astype(np.float64)
    clip = parameters["clip"]
    full = numpy_kron_matmul(rows * scale, left, right)
    if track == GROUPED:
        groups = full.reshape(-1, WIDTH).astype(np.float32)
        peak = np.max(abs(groups), axis=-1, keepdims=True)
        quantized, _ = quantized_groups(groups, peak, float(clip[0]))
        quantized = quantized.reshape(full.shape)
    else:
        # Match the official per-token fake quantizer's [-8, 7] codes and two clips.
        transformed = full.astype(np.float32)
        xmax = np.maximum(transformed.max(axis=-1, keepdims=True), np.float32(0)) * clip[0]
        xmin = np.minimum(transformed.min(axis=-1, keepdims=True), np.float32(0)) * clip[1]
        step = np.maximum(xmax, abs(xmin)) / np.float32(Q)
        step[step == 0] = np.float32(1)
        codes = np.clip(np.rint(transformed / step), -Q - 1, Q)
        quantized = (codes * step).astype(np.float64)
    inverse = np.linalg.inv(left), np.linalg.inv(right)
    error = numpy_kron_matmul(quantized - full, *inverse) / scale
    np.testing.assert_allclose(numpy_kron_matmul(full[:4], *inverse) / scale, rows[:4], rtol=1e-10, atol=1e-9)
    return squared_norm(error @ weight.T), squared_norm(error)


def frozen_error(parameters, track):
    left, right, scale, clip = (torch.from_numpy(parameters[key]) for key in ("left", "right", "scale", "clip"))
    inverse = left.double().inverse().float(), right.double().inverse().float()

    def error(rows):
        transformed = kron_matmul(rows * scale, left, right)
        delta = fake_quant(transformed, clip, track) - transformed
        return kron_matmul(delta, *inverse) / scale

    return error


def capture_block_rows(model, names, bundle, window_select, metadata):
    prefix = metadata["prefix_tokens"]
    tokens = prefix + metadata["rows_per_document"]
    windows = torch.from_numpy(bundle["token_windows"][window_select, :tokens])
    batch_docs = metadata.get("batch_documents", 12)
    captures = {name: {key: [] for key in ("residual", "attention", "down", "output")} for name in names}

    class CaptureComplete(Exception):
        pass

    def collect(name, key, stop=False):
        def hook(_module, args, output=None):
            values = args[0] if output is None else output
            captures[name][key].append(values[:, prefix:].flatten(0, 1).contiguous())
            if stop:
                raise CaptureComplete

        return hook

    handles = []
    last_name = max(names, key=lambda name: int(name.rsplit(".", 1)[1]))
    for name in names:
        block = model.get_submodule(name)
        handles.extend((block.register_forward_pre_hook(collect(name, "residual")),
                        block.self_attn.o_proj.register_forward_pre_hook(collect(name, "attention")),
                        block.mlp.down_proj.register_forward_pre_hook(collect(name, "down")),
                        block.register_forward_hook(collect(name, "output", stop=name == last_name))))
    try:
        with torch.no_grad():
            for batch in windows.split(batch_docs):
                try:
                    model.base_model(input_ids=batch, use_cache=False)
                except CaptureComplete:
                    continue
                raise RuntimeError("did not complete the Qwen block capture")
    finally:
        for handle in handles:
            handle.remove()
    return {name: {key: torch.cat(chunks) for key, chunks in values.items()} for name, values in captures.items()}


def block_forward(block, residual, attention, attention_error, down_error):
    # Quantization starts at o_proj, so the clean attention result can be cached.
    hidden = residual + block.self_attn.o_proj(attention + attention_error(attention))
    normalized = block.post_attention_layernorm(hidden)
    feedforward = block.mlp.act_fn(block.mlp.gate_proj(normalized)) * block.mlp.up_proj(normalized)
    output = hidden + block.mlp.down_proj(feedforward + down_error(feedforward))
    return output


def fit_block(block, rows, cal, val, track, args, index, n_heads):
    head_shape = n_heads, block.self_attn.o_proj.in_features // n_heads

    def make_transforms(initialization, seed):
        return (Transform(rows["attention"][cal], block.self_attn.o_proj.weight, track, initialization, seed,
                          sizes=head_shape, learn_scale=False),
                Transform(rows["down"][cal], block.mlp.down_proj.weight, track, initialization, seed + 1000))

    def error(transforms, indices, validating):
        picked = (val if validating else cal)[indices]
        output = block_forward(block, rows["residual"][picked], rows["attention"][picked],
                               transforms[0].error, transforms[1].error)
        return output - rows["output"][picked]

    return optimize(len(cal), len(val), make_transforms, error, args, index)


def projection_metrics(rows, calibration, validation, weight, bias, docs, domains, parameters, track):
    weight = weight.astype(np.float64)
    reference = squared_norm(rows @ weight.T + bias)
    input_energy = squared_norm(rows.astype(np.float64))
    out, activation = score(rows, weight, parameters, track)
    return {
        "fresh": summarize(out, activation, reference, input_energy, docs, domains),
        "calibration_sse_float64": float(score(calibration, weight, parameters, track)[0].sum()),
        "validation_sse_float64": float(score(validation, weight, parameters, track)[0].sum()),
        "transform": {"factor_sizes": [len(parameters[key]) for key in ("left", "right")],
                      "factor_condition_numbers": [float(np.linalg.cond(parameters[key])) for key in ("left", "right")],
                      "scale_range": [float(parameters["scale"].min()), float(parameters["scale"].max())],
                      "clip": parameters["clip"].tolist()},
    }


def run_projections(args, report, original, fresh, all_parameters):
    cal, val = (original["splits"] == split for split in ("cal", "val"))
    docs, domains = fresh["doc_ids"], fresh["domains"]
    for i, projection in enumerate(all_parameters["projection_names"]):
        x = original[f"p{i}_x"]
        weight = original[f"p{i}_w"]
        rows = fresh[f"p{i}_x"]
        bias = original[f"p{i}_b"] if f"p{i}_b" in original else 0
        if any(values.dtype != np.float32 or not np.isfinite(values).all() for values in (x, rows, weight)):
            raise ValueError(f"expected finite float32 captures for {projection}")
        results = {}
        for track in TRACKS:
            parameters, result = fit(x[cal], weight, x[val], track, args, i)
            all_parameters.update({f"p{i}_{track}_{key}": value for key, value in parameters.items()})
            result.update(projection_metrics(rows, x[cal], x[val], weight, bias, docs, domains, parameters, track))
            results[track] = result
            print(f"{projection} {track}: {result['checkpoint']} in {result['timing']['seconds']:.2f}s", flush=True)
        report["projections"][str(projection)] = results


def run_blocks(args, report, original, fresh, all_parameters):
    import transformers

    report["method"] = "FlatQuant-style Qwen decoder-block reconstruction with frozen full-precision weights"
    report["optimizer"]["loss"] = "decoder-block output MSE"
    report["selection"] = ("Fit the o_proj and down_proj transformations jointly in each block on original cal rows; "
                           "select the initialization, schedule and checkpoint by pooled block output SSE on original "
                           "val rows. Fresh rows are evaluation only.")
    report["block_protocol"] = ("Clean block inputs and clean attention outputs from the pinned eager Qwen model. "
                                "The o projection uses head/head-dimension factors with no separate channel scale. "
                                "Recompute the residual, RMSNorm, gate/up and down projections after applying o_proj A4. "
                                "Down projection uses balanced factors and a learned diagonal. Only these two "
                                "activation sites in each fitted block are fake quantized.")
    report["blocks"] = {}
    report["runtime"]["transformers"] = transformers.__version__
    start = perf_counter()
    metadata = json.loads(str(original["metadata_json"]))
    checkpoint_hashes = metadata["checkpoint_sha256"]
    report["checkpoint_files_sha256"] = {}
    for filename in ("config.json", "model.safetensors"):
        computed = digest(args.checkpoint / filename)
        if computed != checkpoint_hashes[filename]:
            raise ValueError(f"unexpected Qwen checkpoint hash for {filename}")
        report["checkpoint_files_sha256"][filename] = computed
    model = transformers.AutoModelForCausalLM.from_pretrained(
        args.checkpoint, attn_implementation="eager", dtype=torch.float32, local_files_only=True, use_safetensors=True,
    ).eval().requires_grad_(False)
    report["runtime"]["checkpoint_verify_and_load_seconds"] = perf_counter() - start

    projections = all_parameters["projection_names"].tolist()
    block_names = tuple(dict.fromkeys(projection.rsplit(".", 2)[0] for projection in projections))
    window_select = np.isin(original["window_splits"], ["cal", "val"])
    row_select = np.isin(original["splits"], ["cal", "val"])
    cal, val = (np.flatnonzero(original["splits"][row_select] == split) for split in ("cal", "val"))
    start = perf_counter()
    captured = capture_block_rows(model, block_names, original, window_select, metadata)
    report["runtime"]["calibration_and_validation_block_capture_seconds"] = perf_counter() - start
    fitted = {}
    for block_name in sorted(block_names, key=lambda name: int(name.rsplit(".", 1)[1])):
        idx = tuple(projections.index(f"{block_name}.{suffix}") for suffix in ("self_attn.o_proj", "mlp.down_proj"))
        block = model.get_submodule(block_name)
        rows = captured[block_name]
        with torch.no_grad():
            reconstructed = block_forward(block, rows["residual"], rows["attention"], torch.zeros_like, torch.zeros_like)
            torch.testing.assert_close(reconstructed, rows["output"], rtol=1e-4, atol=1e-4)
            for projection, key in zip(idx, ("attention", "down")):
                np.testing.assert_allclose(rows[key].numpy(), original[f"p{projection}_x"][row_select], rtol=1e-4, atol=1e-4)
        report["blocks"][block_name] = {
            "clean_block_reconstruction_max_abs_error": (reconstructed - rows["output"]).abs().max().item(),
        }
        for track in TRACKS:
            params, result = fit_block(block, rows, cal, val, track, args, idx[0], model.config.num_attention_heads)
            fitted[block_name, track] = idx, params
            report["blocks"][block_name][track] = result
            print(f"{block_name} {track}: {result['checkpoint']} in {result['timing']['seconds']:.2f}s", flush=True)

    start = perf_counter()
    holdout = capture_block_rows(model, block_names, fresh, slice(None), metadata)
    report["runtime"]["fresh_block_capture_seconds"] = perf_counter() - start
    docs, domains = fresh["doc_ids"], fresh["domains"]
    for (block_name, track), (indices, params) in fitted.items():
        block, rows = model.get_submodule(block_name), holdout[block_name]
        with torch.no_grad():
            out = block_forward(block, rows["residual"], rows["attention"], *(frozen_error(p, track) for p in params))
        reference_energy = squared_norm(rows["output"].numpy().astype(np.float64))
        out_energy = squared_norm(out.numpy().astype(np.float64) - rows["output"].numpy())
        block_fresh = summarize(out_energy, out_energy, reference_energy, reference_energy, docs, domains)
        for metrics in block_fresh.values():
            del metrics["activation_nmse"]
        report["blocks"][block_name][track]["fresh"] = block_fresh
        for i, parameters in zip(indices, params):
            all_parameters.update({f"p{i}_{track}_{key}": value for key, value in parameters.items()})
            weight = original[f"p{i}_w"]
            x = original[f"p{i}_x"][row_select]
            bias = original[f"p{i}_b"] if f"p{i}_b" in original else 0
            result = projection_metrics(fresh[f"p{i}_x"], x[cal], x[val], weight, bias, docs, domains, parameters, track)
            report["projections"].setdefault(projections[i], {})[track] = {**result, "fitted_with_block": block_name}


def provenance(args, originals, fresh, original_sha):
    metadata, fresh_metadata = (json.loads(str(fixture["metadata_json"])) for fixture in (originals, fresh))
    if fresh_metadata["original_sha256"] != original_sha or metadata["revision"] != fresh_metadata["revision"]:
        raise ValueError("fresh fixture does not match the original")
    if not np.array_equal(originals["projection_names"], fresh["projection_names"]):
        raise ValueError("fixtures have different projections")
    old_windows, new_windows = (set(map(tuple, fixture["token_windows"])) for fixture in (originals, fresh))
    if old_windows & new_windows or len(new_windows) != len(fresh["window_doc_ids"]):
        raise ValueError("fresh fixture has repeated token windows")
    if set(originals["window_doc_ids"]) & set(fresh["window_doc_ids"]):
        raise ValueError("fresh fixture reused parent documents")
    return {"original_sha256": original_sha, "fresh_sha256": digest(args.fresh),
            "checkpoint_revision": metadata["revision"], "model_id": metadata["model_id"],
            "fresh_documents_per_domain": fresh_metadata["documents_per_domain"],
            "calibration_rows": int(np.count_nonzero(originals["splits"] == "cal")),
            "validation_rows": int(np.count_nonzero(originals["splits"] == "val"))}


def run(args):
    torch.set_num_threads(args.threads)
    torch.set_num_interop_threads(1)
    report = {
        "method": "FlatQuant-style projection reconstruction with frozen full-precision weights",
        "sources": {"paper": PAPER, "implementation": f"{UPSTREAM}/tree/{UPSTREAM_REVISION}"},
        "tracks": {GROUPED: {"group_width": WIDTH, "code_range": [-Q, Q], "activation_clips": 1},
                   NATIVE: {"group_width": None, "code_range": [-Q - 1, Q], "activation_clips": 2}},
        "selection": "Fit on original cal rows; select the initialization, schedule and checkpoint by pooled output SSE "
                     "on original val rows. Fresh rows are evaluation only.",
        "optimizer": {"name": "AdamW", "transform_lr": 5e-3, "clip_lr": 5e-2, "cosine_min_lr": 5e-6,
                      "batch_rows": args.batch_rows, "epochs": args.epochs, "validate_every": args.validate_every,
                      "initial_clip_logit": 4.0, "schedule": "cosine", "loss": "projection output MSE",
                      "loss_gradient": "straight-through rounding; divide loss by its detached value"},
        "runtime": {"device": "cpu", "torch_training_dtype": "float32",
                    "small_matrix_inverse_dtype": "float64", "fresh_matrix_scoring_dtype": "float64",
                    "torch_threads": torch.get_num_threads(), "torch_interop_threads": torch.get_num_interop_threads(),
                    "numpy": np.__version__, "torch": torch.__version__, "platform": platform.platform(),
                    "python": platform.python_version(), "blas": np.__config__.CONFIG["Build Dependencies"]["blas"],
                    "thread_env": {name: os.environ.get(name) for name in
                                   ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")}},
        "projections": {},
    }
    with np.load(args.original, allow_pickle=False) as original, np.load(args.fresh, allow_pickle=False) as fresh:
        report.update(provenance(args, original, fresh, digest(args.original)))
        all_parameters = {"projection_names": original["projection_names"]}
        replay = run_blocks if args.checkpoint is not None else run_projections
        replay(args, report, original, fresh, all_parameters)
        np.savez_compressed(args.parameters, **all_parameters)
    report["parameters_sha256"] = digest(args.parameters)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "fresh", "output", "parameters"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--checkpoint", type=Path, help="Fit complete Qwen block outputs using this pinned checkpoint")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--epochs", type=int, nargs="+", default=[30])
    parser.add_argument("--validate-every", type=int, default=5)
    parser.add_argument("--batch-rows", type=int, default=48)
    args = parser.parse_args()
    if min(args.threads, *args.epochs, args.validate_every, args.batch_rows) < 1:
        parser.error("threads, epochs, validation interval and batch rows must each be positive")
    run(args)


if __name__ == "__main__":
    main()
