#!/usr/bin/env python3
"""Replay a fixed signed low-bit scale bank with Torch on CPU or CUDA.

Trace NPZ fields: float32 activations[n, d], float32 weight[out, d], and
optionally a scalar UTF-8 JSON manifest. Inputs are resident before timing.
The full objective retains cross-group covariance and picks one multiplier
per output row. The group objective picks a multiplier per output/group
and scores group contributions independently. Both use the same weight
grouping and predeclared scale factors.
"""

import argparse
import hashlib
import json
import math
import platform
import statistics
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
import torch


REGIMES = ("rank-four", "thin-tail", "decaying", "isotropic", "flat-cutoff")
PILOT_SCALES = tuple(0.45 + (1.20 - 0.45) * index / 10 for index in range(11))


def tensor_bytes(tensor):
    return tensor.numel() * tensor.element_size()


def sync(device):
    if device.type == "cuda":
        torch.cuda.synchronize(device)


class Timing:
    def __init__(self, device, enabled):
        self.device = device
        self.enabled = enabled
        self.cuda = device.type == "cuda"
        self.marks = {}
        if enabled:
            sync(device)
            if self.cuda:
                self.base = torch.cuda.memory_allocated(device)
                torch.cuda.reset_peak_memory_stats(device)
            self.begin = perf_counter()
            self.mark("start")

    def mark(self, name):
        if not self.enabled:
            return
        if self.cuda:
            event = torch.cuda.Event(enable_timing=True)
            event.record(torch.cuda.current_stream(self.device))
            self.marks[name] = event
        else:
            self.marks[name] = perf_counter()

    def finish(self):
        if not self.enabled:
            return None
        sync(self.device)
        elapsed = 1000 * (perf_counter() - self.begin)
        pairs = list(self.marks.items())
        phases = {}
        for (_, start), (name, end) in zip(pairs, pairs[1:]):
            phases[name] = start.elapsed_time(end) if self.cuda else 1000 * (end - start)
        peak = torch.cuda.max_memory_allocated(self.device) - self.base if self.cuda else None
        return {"wall_total_ms": elapsed, **phases, "cuda_peak_extra_allocated_bytes": peak}


def dct_rotate(coefficients, rng):
    """Apply a signed, permuted orthonormal inverse DCT without a dense basis."""
    width = coefficients.shape[1]
    theta = torch.arange(width) * (math.pi / (2 * width))
    phase = torch.polar(torch.full((width,), math.sqrt(2 * width)), theta)
    phase[0] = 2 * math.sqrt(width)
    spectrum = torch.nn.functional.pad(coefficients * phase, (0, 1))
    inputs = torch.fft.irfft(spectrum, n=2 * width)[..., :width]
    permutation = torch.randperm(width, generator=rng)
    signs = 2 * torch.randint(0, 2, (width,), generator=rng) - 1
    return (inputs[:, permutation] * signs).contiguous()


def synthetic(args, regime, seed):
    rng = torch.Generator().manual_seed(seed)
    weights = torch.randn((args.outputs, args.width), generator=rng)
    coefficients = torch.randn((args.rows, args.width), generator=rng)
    if regime == "rank-four":
        coefficients[:, 4:] = 0
    elif regime == "thin-tail":
        coefficients[:, 4:] *= 0.03
    elif regime == "decaying":
        coefficients *= torch.arange(1, args.width + 1).rsqrt()
    elif regime == "flat-cutoff":
        rows = torch.arange(args.rows)
        direction = rows % args.rank
        signs = coefficients[rows, direction].sign()
        coefficients.zero_()
        coefficients[rows, direction] = signs * math.sqrt(args.rank)
    activations = dct_rotate(coefficients, rng).div_(math.sqrt(args.rows))
    return activations, weights, {"regime": regime, "seed": seed}


def load_trace(path, max_rows, max_outputs):
    with np.load(path, allow_pickle=False) as data:
        activations = data["activations"]
        weight = data["weight"]
        if activations.dtype != np.float32 or weight.dtype != np.float32:
            raise ValueError("trace activations and weight must be float32")
        if activations.ndim != 2 or weight.ndim != 2 or activations.shape[1] != weight.shape[1]:
            raise ValueError("trace activations and weight must be matrices with a common width")
        provenance = {"trace": str(path), "source_rows": len(activations), "source_outputs": len(weight)}
        if "manifest" in data:
            provenance["manifest"] = json.loads(data["manifest"].item())
        activations = np.ascontiguousarray(activations[:max_rows])
        weight = np.ascontiguousarray(weight[:max_outputs])
    if min(activations.shape + weight.shape) == 0 or not (
        np.isfinite(activations).all() and np.isfinite(weight).all()
    ):
        raise ValueError("trace arrays must be nonempty and finite")
    return torch.from_numpy(activations), torch.from_numpy(weight), provenance


def objective_activations(activations, group_size, objective):
    rows, width = activations.shape
    if objective == "full":
        return activations.unsqueeze(0)
    return activations.view(rows, width // group_size, group_size).transpose(0, 1)


def candidate_bank(weights, group_size, objective, bits, scale_factors):
    outputs, width = weights.shape
    levels = (1 << (bits - 1)) - 1
    groups = width // group_size
    grouped = weights.view(outputs, groups, group_size).transpose(0, 1).unsqueeze(2)
    scales = weights.new_tensor(scale_factors)[None, None, :, None]
    step = (grouped.abs().amax(dim=-1, keepdim=True) / levels) * scales
    safe_step = torch.where(step > 0, step, 1)
    quantized = (grouped / safe_step).round_().clamp_(-levels, levels).mul_(step)
    residual = grouped - quantized
    if objective == "full":
        return residual.permute(1, 2, 0, 3).reshape(1, outputs, len(scale_factors), width)
    return residual


def gram_build(inputs, chunk_rows):
    if chunk_rows >= inputs.shape[1]:
        return torch.bmm(inputs.transpose(-2, -1), inputs)
    groups, _, width = inputs.shape
    gram = inputs.new_zeros((groups, width, width))
    for chunk in inputs.split(chunk_rows, dim=1):
        gram.baddbmm_(chunk.transpose(-2, -1), chunk)
    return gram


def gram_scores(gram, residuals):
    return torch.bmm(residuals, gram).mul_(residuals).sum(-1)


def direct_scores(inputs, residuals, chunk_rows, candidate_tile, group_index=None):
    scores = residuals.new_zeros(residuals.shape[:2])
    tiles = residuals.split(candidate_tile, dim=1)
    score_tiles = scores.split(candidate_tile, dim=1)
    for chunk in inputs.split(chunk_rows, dim=1):
        if group_index is not None:
            chunk = chunk.index_select(0, group_index)
        for candidates, out in zip(tiles, score_tiles):
            out.add_(torch.bmm(chunk, candidates.transpose(-2, -1)).square_().sum(1))
    return scores


def direct_tile(groups, chunk_rows, item_bytes, args):
    limit = args.direct_buffer_mib * 1024**2
    return min(args.candidate_tile, max(1, limit // (groups * chunk_rows * item_bytes)))


def projected_gram(inputs, basis, chunk_rows):
    groups, _, rank = basis.shape
    gram = inputs.new_zeros((groups, rank, rank))
    for chunk in inputs.split(chunk_rows, dim=1):
        projected = torch.bmm(chunk, basis)
        gram.baddbmm_(projected.transpose(-2, -1), projected)
    return gram


def shrink(block, rank, backend):
    if backend == "svd":
        _, singular, basis = torch.linalg.svd(block, full_matrices=False)
        energy = singular.square()
        shift = energy[:, rank - 1]
        core = (energy[:, :rank - 1] - shift[:, None]).clamp_min_(0).sqrt_()
        return core.unsqueeze(-1) * basis[:, :rank - 1], shift
    small_gram = torch.bmm(block, block.transpose(-2, -1))
    values, left = torch.linalg.eigh(small_gram)
    shift = values[:, -rank].clamp_min(0)
    if rank == 1:
        return block[:, :0], shift
    keep = values[:, -(rank - 1):]
    left = left[:, :, -(rank - 1):].transpose(-2, -1)
    scale = (1 - shift[:, None] / keep.clamp_min(torch.finfo(block.dtype).tiny)).clamp_min_(0).sqrt_()
    return torch.bmm(left, block).mul_(scale.unsqueeze(-1)), shift


def frequent_directions(inputs, rank, backend):
    groups, rows, width = inputs.shape
    sketch = inputs[:, :min(rows, 2 * rank)]
    delta = inputs.new_zeros(groups)
    start = sketch.shape[1]
    compressions = 0
    factor_rows = min(rows, 2 * rank)
    while sketch.shape[1] == 2 * rank:
        sketch, shift = shrink(sketch, rank, backend)
        delta.add_(shift)
        compressions += 1
        stop = min(start + rank + 1, rows)
        if stop == start:
            break
        sketch = torch.cat((sketch, inputs[:, start:stop]), dim=1)
        start = stop
    gemm_flops = 0
    if backend == "eigh":
        gemm_flops = 2 * groups * compressions * width * factor_rows * (factor_rows + rank - 1)
    return sketch, delta, {
        "factorizations": compressions * groups,
        "factorization_rows": factor_rows if compressions else 0,
        "explicit_build_gemm_flops": gemm_flops,
    }


def sketch_scores(sketch, residuals):
    groups, outputs, candidates, _ = residuals.shape
    if sketch.shape[1]:
        approximate = torch.bmm(
            residuals.flatten(1, 2), sketch.transpose(-2, -1)
        ).square_().sum(-1).view(groups, outputs, candidates)
    else:
        approximate = residuals.new_zeros((groups, outputs, candidates))
    chosen = approximate.argmin(dim=-1)
    return approximate, chosen


def bounds(approximate, chosen, delta, bank, guard_multiplier):
    width = bank.shape[-1]
    index = chosen[..., None, None].expand(-1, -1, 1, width)
    winner = bank.gather(2, index)
    difference = winner - bank
    summation = winner + bank
    trace = (difference * summation).sum(-1)
    diameter = torch.linalg.vector_norm(difference, dim=-1) * torch.linalg.vector_norm(summation, dim=-1)
    norm_squared = torch.linalg.vector_norm(bank, dim=-1).square()
    increment = delta[:, None, None] * norm_squared
    winner_score = approximate.gather(2, chosen.unsqueeze(-1))
    winner_inc = increment.gather(2, chosen.unsqueeze(-1))
    pair_upper = winner_score - approximate + delta[:, None, None] * ((trace + diameter) * 0.5).clamp_min_(0)
    # A scale-sensitive numerical buffer for the empirical test. This is not
    # an error enclosure for the factorization or GPU kernels.
    guard = guard_multiplier * torch.finfo(bank.dtype).eps * (
        winner_score.abs() + approximate.abs() + winner_inc + increment
    )
    keep = pair_upper >= -guard
    keep.scatter_(2, chosen.unsqueeze(-1), True)
    pair_upper.scatter_(2, chosen.unsqueeze(-1), 0)
    ambiguous = keep.sum(dim=-1) > 1
    return {
        "keep": keep,
        "ambiguous": ambiguous,
        "pair_upper": pair_upper.amax(dim=-1),
        "pairwise_upper_gaps": pair_upper,
        "lower": approximate,
        "upper": approximate + increment,
        "winner_interval_regret": winner_inc.squeeze(-1),
    }


def fallback_plan(bank, result, inputs, args):
    groups, outputs, candidates, width = bank.shape
    eligible = (result["keep"] & result["ambiguous"].unsqueeze(-1)).flatten(1)
    counts = eligible.sum(dim=1).tolist()
    active = [index for index, count in enumerate(counts) if count]
    if not active:
        return None, {"path": "none", "survivors": 0, "scored_slots": 0, "active_groups": 0,
                      "build_gemm_flops": 0, "score_gemm_flops": 0, "logical_activation_values": 0}
    padded = max(counts)
    survivors = sum(counts)
    flat = bank.flatten(1, 2)
    active_groups = len(active)
    group_index = None
    if active_groups != groups:
        group_index = torch.tensor(active, device=bank.device, dtype=torch.long)
        flat = flat.index_select(0, group_index)
        eligible = eligible.index_select(0, group_index)
    if survivors == active_groups * outputs * candidates:
        selected = flat
        selected_index = None
        valid = None
    else:
        picked = torch.topk(eligible.to(torch.int32), padded, dim=1, sorted=False)
        selected_index = picked.indices
        valid = picked.values.bool()
        selected = flat.gather(1, selected_index.unsqueeze(-1).expand(-1, -1, width))
    rows = inputs.shape[1]
    direct_flops = 2 * active_groups * rows * padded * width
    gram_build_flops = 2 * active_groups * rows * width * width
    gram_score_flops = 2 * active_groups * padded * width * width
    path = args.fallback
    if path == "auto":
        path = "direct" if direct_flops <= gram_build_flops + gram_score_flops else "gram"
    info = {
        "path": path,
        "survivors": survivors,
        "scored_slots": active_groups * padded,
        "active_groups": active_groups,
        "candidates_per_active_group": padded,
        "build_gemm_flops": gram_build_flops if path == "gram" else 0,
        "score_gemm_flops": gram_score_flops if path == "gram" else direct_flops,
        "logical_activation_values": active_groups * rows * width,
    }
    return (selected, group_index, selected_index, valid), info


def fallback_choose(inputs, bank, chosen, result, args, timing):
    plan, info = fallback_plan(bank, result, inputs, args)
    timing.mark("fallback_plan_ms")
    if plan is None:
        timing.mark("fallback_build_ms")
        timing.mark("fallback_score_and_select_ms")
        return chosen, info
    residuals, group_index, selected_index, valid = plan
    if info["path"] == "gram":
        active_inputs = inputs if group_index is None else inputs.index_select(0, group_index)
        chunk = args.fallback_chunk_rows or inputs.shape[1]
        gram = gram_build(active_inputs, chunk)
        info["gram_bytes"] = tensor_bytes(gram)
        timing.mark("fallback_build_ms")
        scores = gram_scores(gram, residuals)
    else:
        chunk = min(args.fallback_chunk_rows or inputs.shape[1], inputs.shape[1])
        tile = direct_tile(info["active_groups"], chunk, bank.element_size(), args)
        info["candidate_tiles"] = math.ceil(residuals.shape[1] / tile)
        timing.mark("fallback_build_ms")
        scores = direct_scores(inputs, residuals, chunk, tile, group_index)
    info["chunk_rows"] = chunk
    groups, outputs, candidates, _ = bank.shape
    if selected_index is not None:
        complete = scores.new_full((scores.shape[0], outputs * candidates), torch.inf)
        complete.scatter_(1, selected_index, scores.masked_fill(~valid, torch.inf))
        scores = complete
    fallback_winners = scores.view(-1, outputs, candidates).argmin(dim=-1)
    if group_index is not None:
        fallback_winners = chosen.index_copy(0, group_index, fallback_winners)
    final = torch.where(result["ambiguous"], fallback_winners, chosen)
    timing.mark("fallback_score_and_select_ms")
    return final, info


def run_path(name, inputs, weights, group_size, objective, args, timed):
    timing = Timing(inputs.device, timed)
    bank = candidate_bank(weights, group_size, objective, args.bits, args.scale_factors)
    timing.mark("candidate_build_ms")
    groups, outputs, candidates, width = bank.shape
    rows = inputs.shape[1]
    residuals = bank.flatten(1, 2)
    count = outputs * candidates
    info = {
        "candidate_bytes": tensor_bytes(bank),
        "candidate_residual_entries": bank.numel(),
        "candidate_score_entries": groups * count,
        "resident_activation_bytes": tensor_bytes(inputs),
        "summary_bytes": 0,
        "build_gemm_flops": 0,
        "score_gemm_flops": 0,
        "activation_passes": 1,
    }
    result = {}
    if name in ("batched_gram", "streaming_gram"):
        chunk = rows if name == "batched_gram" else args.chunk_rows
        gram = gram_build(inputs, chunk)
        timing.mark("summary_build_ms")
        scores = gram_scores(gram, residuals)
        info.update(summary_bytes=tensor_bytes(gram), build_gemm_flops=2 * groups * rows * width**2,
                    score_gemm_flops=2 * groups * count * width**2)
    elif name in ("batched_direct", "streaming_direct"):
        chunk = rows if name == "batched_direct" else min(rows, args.chunk_rows)
        tile = direct_tile(groups, chunk, bank.element_size(), args)
        timing.mark("summary_build_ms")
        scores = direct_scores(inputs, residuals, chunk, tile)
        info.update(score_gemm_flops=2 * groups * rows * count * width,
                    candidate_tiles=math.ceil(count / tile), chunk_rows=chunk,
                    running_score_bytes=tensor_bytes(scores))
    elif name == "projected_gram":
        basis, coordinates = torch.linalg.qr(residuals.transpose(-2, -1), mode="reduced")
        timing.mark("projection_basis_ms")
        gram = projected_gram(inputs, basis, args.chunk_rows)
        timing.mark("summary_build_ms")
        scores = gram_scores(gram, coordinates.transpose(-2, -1))
        info.update(summary_bytes=tensor_bytes(gram) + tensor_bytes(basis) + tensor_bytes(coordinates),
                    gram_bytes=tensor_bytes(gram), projection_rank=count,
                    basis_qr_factorizations=groups,
                    build_gemm_flops=2 * groups * rows * count * (width + count),
                    score_gemm_flops=2 * groups * count**3)
    else:
        sketch, delta, work = frequent_directions(inputs, args.rank, args.fd_backend)
        timing.mark("summary_build_ms")
        approximate, chosen = sketch_scores(sketch, bank)
        timing.mark("candidate_score_ms")
        result = bounds(approximate, chosen, delta, bank, args.guard_multiplier)
        timing.mark("interval_screen_ms")
        winner, fallback = fallback_choose(inputs, bank, chosen, result, args, timing)
        owns_sketch = sketch.untyped_storage().data_ptr() != inputs.untyped_storage().data_ptr()
        sketch_bytes = sketch.untyped_storage().nbytes() if owns_sketch else tensor_bytes(sketch)
        info.update(summary_bytes=sketch_bytes + tensor_bytes(delta),
                    sketch_rows=sketch.shape[1], delta_bytes=tensor_bytes(delta),
                    build_gemm_flops=work["explicit_build_gemm_flops"],
                    score_gemm_flops=2 * groups * count * width * sketch.shape[1],
                    total_gemm_flops=(work["explicit_build_gemm_flops"] + 2 * groups * count * width * sketch.shape[1]
                                      + fallback["build_gemm_flops"] + fallback["score_gemm_flops"]),
                    activation_passes=1 + (fallback["path"] != "none"),
                    fallback=fallback, **work)
        return winner, result, (chosen, sketch, delta), info, timing.finish()
    timing.mark("candidate_score_ms")
    scores = scores.view(groups, outputs, candidates)
    winner = scores.argmin(dim=-1)
    timing.mark("select_ms")
    info["total_gemm_flops"] = info["build_gemm_flops"] + info["score_gemm_flops"]
    return winner, {"scores": scores}, None, info, timing.finish()


def value_at(values, positions):
    return values.gather(-1, positions.unsqueeze(-1)).squeeze(-1)


def maximum(tensor):
    return tensor.max().item() if tensor.numel() else None


def path_audit(name, winner, metrics, fd, exact_scores, exact_winner, exact_best, reference_gram, args):
    info = {"winner_agreement": (winner == exact_winner).double().mean().item()}
    if name != "fd_hybrid":
        if not metrics["scores"].isfinite().all().item():
            raise FloatingPointError(f"{name} produced nonfinite scores")
        info["worst_abs_score_error"] = maximum((metrics["scores"] - exact_scores).abs())
        return info
    chosen, sketch, delta = fd
    strict_rule = ~metrics["ambiguous"]
    exact_chosen = value_at(exact_scores, chosen)
    raw_regret = (exact_chosen - exact_best).clamp_min_(0)
    positive = exact_best > 0
    approximate = metrics["lower"]
    delta_over_gate = {
        "min": delta.min().item(),
        "max": delta.max().item(),
    }
    bound_over_regret = metrics["pair_upper"].double() - raw_regret
    info.update({
        "sketch_winner_agreement": (chosen == exact_winner).double().mean().item(),
        "analytic_exact_winner_passes": strict_rule.count_nonzero().item(),
        "analytic_exact_winner_fraction": strict_rule.double().mean().item(),
        "analytic_rule_oracle_disagreements": ((chosen != exact_winner) & strict_rule).count_nonzero().item(),
        "fallback_decisions": metrics["ambiguous"].count_nonzero().item(),
        "total_decisions": chosen.numel(),
        "max_observed_absolute_regret": maximum(raw_regret),
        "max_observed_relative_regret_positive_optimum": maximum((raw_regret[positive] / exact_best[positive])),
        "zero_optimum_positive_regret": ((~positive) & (raw_regret > 0)).count_nonzero().item(),
        "max_analytic_interval_additive_regret": maximum(metrics["winner_interval_regret"]),
        "max_analytic_pairwise_additive_regret": maximum(metrics["pair_upper"]),
        "max_observed_pairwise_regret_bound_violation": maximum((-bound_over_regret).clamp_min_(0)),
        "max_observed_pairwise_loss_gap_bound_violation": maximum(
            (exact_chosen.unsqueeze(-1) - exact_scores - metrics["pairwise_upper_gaps"]).clamp_min_(0)
        ),
        "max_observed_interval_violation": maximum(
            torch.maximum(approximate - exact_scores, exact_scores - metrics["upper"]).clamp_min_(0)
        ),
        "shrink_budget": delta_over_gate,
    })
    if args.audit_spectrum:
        residual_gram = reference_gram - torch.bmm(sketch.double().transpose(-2, -1), sketch.double())
        eigen = torch.linalg.eigvalsh(residual_gram)
        info.update({
            "oracle_residual_gram_min_eigenvalue": eigen[:, 0].min().item(),
            "oracle_residual_gram_max_eigenvalue": eigen[:, -1].max().item(),
            "oracle_residual_gram_max_eigenvalue_minus_delta": maximum(eigen[:, -1] - delta),
        })
    return info


def run_objective(activations, weights, group_size, objective, args):
    inputs = objective_activations(activations, group_size, objective)
    groups, rows, width = inputs.shape
    outputs = weights.shape[0]
    candidates = len(args.scale_factors)
    if args.rank > width // 2:
        raise ValueError("rank must be at most half the width of each objective block")

    # Float64 oracle uses the exact same stored candidate residual entries.
    sync(inputs.device)
    oracle_begin = perf_counter()
    reference_bank = candidate_bank(weights, group_size, objective, args.bits, args.scale_factors).double()
    reference_inputs = inputs.double()
    reference_gram = gram_build(reference_inputs, rows)
    reference_scores = gram_scores(reference_gram, reference_bank.flatten(1, 2)).view(groups, outputs, candidates)
    if not reference_scores.isfinite().all().item():
        raise FloatingPointError("float64 reference scores are nonfinite")
    reference_winner = reference_scores.argmin(dim=-1)
    reference_best = value_at(reference_scores, reference_winner)
    reference_oracle = {}
    if args.audit_spectrum:
        gram_eigen = torch.linalg.eigvalsh(reference_gram).clamp_min_(0)
        total = gram_eigen.sum(dim=-1)
        retained = gram_eigen[:, -(args.rank - 1):].sum(dim=-1) if args.rank > 1 else torch.zeros_like(total)
        reference_oracle["gram_energy_min"] = total.min().item()
        reference_oracle["gram_energy_max"] = total.max().item()
        residual_share = torch.where(total > 0, (total - retained) / total, 0)
        reference_oracle["max_gram_energy_fraction_outside_fd_rank_minus_one"] = maximum(residual_share)
        chunk = min(rows, args.chunk_rows)
        tile = direct_tile(groups, chunk, reference_inputs.element_size(), args)
        direct_reference = direct_scores(reference_inputs, reference_bank.flatten(1, 2), chunk, tile)
        direct_reference = direct_reference.view_as(reference_scores)
        reference_oracle["worst_abs_direct_gram_difference"] = maximum((direct_reference - reference_scores).abs())
    del reference_bank, reference_inputs
    sync(inputs.device)
    reference_oracle["wall_ms"] = 1000 * (perf_counter() - oracle_begin)

    paths = ("batched_gram", "streaming_gram", "batched_direct", "streaming_direct")
    if outputs * candidates < width:
        paths += ("projected_gram",)
    paths += ("fd_hybrid",)
    methods = {}
    for name in paths:
        for _ in range(args.warmup):
            run_path(name, inputs, weights, group_size, objective, args, timed=False)
        samples = []
        for repeat in range(args.repeats):
            winner, details, fd, work, timing = run_path(name, inputs, weights, group_size, objective, args, timed=True)
            samples.append(timing)
            if repeat + 1 < args.repeats:
                del winner, details, fd
        methods[name] = {
            "time_samples_ms": samples,
            "median_ms": {
                field: statistics.median(sample[field] for sample in samples)
                for field, value in samples[0].items()
                if value is not None and field != "cuda_peak_extra_allocated_bytes"
            },
            "peak_extra_allocated_bytes": max(sample["cuda_peak_extra_allocated_bytes"] for sample in samples)
            if inputs.device.type == "cuda" else None,
            "work": work,
            "oracle_audit": path_audit(
                name, winner, details, fd, reference_scores, reference_winner, reference_best, reference_gram, args
            ),
        }
        del winner, details, fd
    fd_time = methods["fd_hybrid"]["median_ms"]["wall_total_ms"]
    exact = min(paths[:-1], key=lambda name: methods[name]["median_ms"]["wall_total_ms"])
    stream_paths = [name for name in paths[:-1] if not name.startswith("batched_")]
    stream = min(stream_paths, key=lambda name: methods[name]["median_ms"]["wall_total_ms"])
    return {
        "objective": objective,
        "objective_groups": groups,
        "objective_group_width": width,
        "oracle": reference_oracle,
        "methods": methods,
        "fastest_exact_baseline": exact,
        "fastest_exact_over_fd_hybrid_time": methods[exact]["median_ms"]["wall_total_ms"] / fd_time,
        "fastest_streaming_exact_baseline": stream,
        "fastest_streaming_exact_over_fd_hybrid_time": methods[stream]["median_ms"]["wall_total_ms"] / fd_time,
        "projected_gram_applicable": outputs * candidates < width,
    }


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--device", default="cpu", help="cpu, cuda, or cuda:<index>")
    parser.add_argument("--dtype", choices=("float32", "float64"), default="float32")
    parser.add_argument("--rows", default=256, type=int)
    parser.add_argument("--width", default=96, type=int)
    parser.add_argument("--outputs", default=24, type=int)
    parser.add_argument("--rank", default=8, type=int, help="FD shrink index and half the compression row count")
    parser.add_argument("--fd-backend", choices=("eigh", "svd"), default="eigh")
    parser.add_argument("--objective", choices=("full", "group", "both"), default="both")
    parser.add_argument("--group-size", default=32, type=int, help="weight group width, or 0 for all columns")
    parser.add_argument("--bits", default=3, type=int)
    parser.add_argument("--scale-factors", nargs="+", type=float, default=PILOT_SCALES)
    parser.add_argument("--chunk-rows", default=256, type=int)
    parser.add_argument("--candidate-tile", default=2048, type=int)
    parser.add_argument("--direct-buffer-mib", default=256, type=int,
                        help="target maximum for the dense per-token direct-score intermediate")
    parser.add_argument("--fallback", choices=("auto", "direct", "gram"), default="auto")
    parser.add_argument("--fallback-chunk-rows", default=0, type=int,
                        help="exact fallback row chunk size, or 0 to batch the resident rows")
    parser.add_argument("--guard-multiplier", default=64.0, type=float)
    parser.add_argument("--regimes", nargs="+", choices=REGIMES, default=REGIMES)
    parser.add_argument("--seeds", nargs="+", type=int, default=(0,))
    parser.add_argument("--trace", type=Path)
    parser.add_argument("--max-rows", type=int)
    parser.add_argument("--max-outputs", type=int)
    parser.add_argument("--audit-spectrum", action="store_true", help="extra float64 eigenspectra and direct cross-check")
    parser.add_argument("--repeats", default=3, type=int)
    parser.add_argument("--warmup", default=1, type=int)
    parser.add_argument("--threads", default=1, type=int)
    parser.add_argument("--output", type=Path, help="write JSON here instead of standard output")
    args = parser.parse_args()
    if min(args.rows, args.width, args.outputs, args.rank, args.chunk_rows, args.candidate_tile,
           args.repeats, args.threads, args.direct_buffer_mib) <= 0 or min(
               args.warmup, args.group_size, args.fallback_chunk_rows
           ) < 0:
        parser.error("dimensions, rank, tiles, repeats and thread count must be positive")
    if not 2 <= args.bits <= 8:
        parser.error("bits must be between 2 and 8")
    if len(set(args.scale_factors)) < 2 or not all(math.isfinite(f) and f > 0 for f in args.scale_factors):
        parser.error("provide at least two distinct, positive finite scale factors")
    if not math.isfinite(args.guard_multiplier) or args.guard_multiplier < 0:
        parser.error("guard multiplier must be nonnegative and finite")
    if any(value is not None and value <= 0 for value in (args.max_rows, args.max_outputs)):
        parser.error("trace limits must be positive")
    device = torch.device(args.device)
    if device.type not in ("cpu", "cuda") or (device.type == "cuda" and not torch.cuda.is_available()):
        parser.error("device must be an available Torch CPU or CUDA device")
    if args.trace is None and args.rank > args.width // 2:
        parser.error("rank must be at most half the synthetic width")
    return args, device


@torch.inference_mode()
def main():
    args, device = parse_args()
    torch.set_num_threads(args.threads)
    torch.set_float32_matmul_precision("highest")
    dtype = getattr(torch, args.dtype)
    config = dict(vars(args))
    config["trace"] = str(args.trace) if args.trace else None
    config["output"] = str(args.output) if args.output else None
    captures = [(None, None)] if args.trace else [(regime, seed) for regime in args.regimes for seed in args.seeds]
    report = {
        "schema": 1,
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "config": config,
        "environment": {
            "platform": platform.platform(),
            "python": platform.python_version(),
            "torch": torch.__version__,
            "numpy": np.__version__,
            "cuda": torch.version.cuda,
            "device": torch.cuda.get_device_name(device) if device.type == "cuda" else platform.machine(),
            "float32_matmul_precision": torch.get_float32_matmul_precision(),
        },
        "interpretation": {
            "reference": "Float64 full/group Gram evaluated on the same stored activation and residual entries.",
            "certificate": "Exact-arithmetic FD intervals and sharp pairwise bounds. The float guard is heuristic and oracle agreement is diagnostic.",
            "timing": "Synchronized end-to-end wall time, CPU phase wall time or CUDA event intervals, and CUDA allocated bytes above pre-existing buffers.",
            "scope": "Input load or synthesis and transfer are listed separately. Model activation capture is outside this replay.",
            "work": "GEMM leading FLOPs omit decompositions and elementwise kernels. Factorizations and candidate bytes are listed separately.",
        },
        "cases": [],
    }
    for regime, seed in captures:
        begin = perf_counter()
        if args.trace:
            host_activations, host_weights, provenance = load_trace(args.trace, args.max_rows, args.max_outputs)
        else:
            host_activations, host_weights, provenance = synthetic(args, regime, seed)
        preparation = 1000 * (perf_counter() - begin)
        sync(device)
        begin = perf_counter()
        activations = host_activations.to(device=device, dtype=dtype)
        weights = host_weights.to(device=device, dtype=dtype)
        sync(device)
        transfer = 1000 * (perf_counter() - begin)
        rows, width = activations.shape
        group_size = args.group_size or width
        if width % group_size:
            raise ValueError("weight group size must divide activation width exactly")
        objectives = ("full", "group") if args.objective == "both" else (args.objective,)
        report["cases"].append({
            "provenance": provenance,
            "rows": rows,
            "width": width,
            "outputs": weights.shape[0],
            "weight_group_size": group_size,
            "candidate_scales": len(args.scale_factors),
            "shared_input": {
                "load_or_synthesis_ms": preparation,
                "input_transfer_and_cast_ms": transfer,
                "resident_activations_bytes": tensor_bytes(activations),
                "resident_weight_bytes": tensor_bytes(weights),
            },
            "objectives": [run_objective(activations, weights, group_size, objective, args) for objective in objectives],
        })
    if args.output is None:
        json.dump(report, sys.stdout, indent=2, allow_nan=False)
        print()
    else:
        with args.output.open("w") as stream:
            json.dump(report, stream, indent=2, allow_nan=False)
            stream.write("\n")


if __name__ == "__main__":
    main()
