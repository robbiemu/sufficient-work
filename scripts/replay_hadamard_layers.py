#!/usr/bin/env python3
"""Compare shared Walsh signs and four-bit scale choices on frozen layers."""

import argparse
from dataclasses import dataclass
from decimal import Decimal, ROUND_CEILING, localcontext
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from replay_hadamard_signs import dyadic_signs, verify_squared_crest, walsh


LEVELS = 7
SEEDS = (601, 602, 603, 604, 605)
MINIMAX_CLIP_RATIOS = {16: (7 / 8,), 128: (3 / 4, 9 / 16)}


def squared_norm(values):
    return np.einsum("...j,...j->...", values, values)


def round_residual(groups, radius):
    step = radius / LEVELS
    safe_step = np.where(step > 0, step, 1)
    return np.clip(np.rint(groups / safe_step), -LEVELS, LEVELS) * step - groups


def clipped_residual(groups, absmax_residual, peak):
    width = groups.shape[-1]
    ratio = 2 / (1 + np.sqrt(1 + (width - 1) / LEVELS**2))
    trial = round_residual(groups, peak * ratio)
    use_trial = squared_norm(trial) < squared_norm(absmax_residual)
    return np.where(use_trial[..., None], trial, absmax_residual), use_trial


def minimax_residual(groups, absmax_residual, peak):
    """Choose a scale from the covering proof on 16- or 128-entry groups."""
    width = groups.shape[-1]
    if width not in MINIMAX_CLIP_RATIOS:
        return (*clipped_residual(groups, absmax_residual, peak), 0)
    best = absmax_residual
    for ratio in MINIMAX_CLIP_RATIOS[width]:
        trial = round_residual(groups, peak * ratio)
        best = np.where((squared_norm(trial) < squared_norm(best))[..., None], trial, best)
    near = np.count_nonzero(LEVELS * abs(groups) > peak, axis=-1) <= 1
    if np.any(near):
        near_groups = groups[near]
        magnitudes = np.sort(abs(near_groups), axis=-1)[:, ::-1]
        sums = np.cumsum(magnitudes[:, 1:], axis=-1)
        dot_products = LEVELS * magnitudes[:, :1] + sums
        code_energies = LEVELS**2 + np.arange(1, width)
        ray = np.argmax(dot_products**2 / code_energies, axis=-1)
        row = np.arange(len(ray))
        radius = (LEVELS * dot_products[row, ray] / code_energies[ray])[:, None]
        trial = round_residual(near_groups, radius)
        near_best = best[near]
        best[near] = np.where((squared_norm(trial) < squared_norm(near_best))[:, None], trial, near_best)
    changed = squared_norm(best) < squared_norm(absmax_residual)
    return best, changed, int(np.count_nonzero(near))


def quantization_residual(rows, signs):
    blocks = rows.reshape(len(rows), -1, len(signs))
    groups = walsh(blocks * signs) / np.sqrt(len(signs))
    peak = np.max(abs(groups), axis=-1, keepdims=True)
    return groups, peak, round_residual(groups, peak)


def output_residual(residual, signs, weight):
    unrotated = walsh(residual) * (signs / np.sqrt(len(signs)))
    return unrotated.reshape(len(residual), -1) @ weight.T


def integer_threshold(row_count, width):
    with localcontext() as context:
        context.prec = 40
        value = 2 * Decimal(2 * row_count * width).ln()
        threshold = int(value.to_integral_value(rounding=ROUND_CEILING))
        if min(threshold - value, value - threshold + 1) < Decimal("1e-35"):
            raise ArithmeticError("raise log precision for this threshold")
        return threshold


def audit_crest(groups32, signs, threshold):
    """Test the exact integer squared-crest threshold of binary32 input rows."""
    width = groups32.shape[1]
    if groups32.dtype != np.float32:
        raise TypeError("the binary64 error enclosure assumes binary32 inputs")
    if threshold >= width:
        return True

    rows = groups32.astype(np.float64)
    energy = np.sum(rows**2, axis=1)
    nonzero = energy > 0
    peak = np.max(abs(walsh(rows * signs)), axis=1)
    l1 = np.sum(abs(rows), axis=1)
    # Binary32 squares are exact in binary64. The positive sums have
    # relative error at most 2*d*u, and Walsh paths have depth log2(d).
    slack = width * 2.0**-52
    error = (2 * slack) * l1
    peak_low = np.maximum(0, np.nextafter(peak - error, -np.inf))
    peak_high = np.nextafter(peak + error, np.inf)
    energy_low = np.nextafter(energy * (1 - slack), -np.inf)
    energy_high = np.nextafter(energy * (1 + 2 * slack), np.inf)
    passed = np.nextafter(peak_high**2, np.inf) <= np.nextafter(threshold * energy_low, -np.inf)
    failed = np.nextafter(peak_low**2, -np.inf) > np.nextafter(threshold * energy_high, np.inf)
    if np.any(failed & nonzero):
        return False
    undecided = ~passed & nonzero
    if np.any(undecided):
        if not __debug__:
            raise RuntimeError("integer audit requires assertions enabled")
        try:
            verify_squared_crest(groups32[undecided], signs, threshold)
        except AssertionError:
            return False
    return True


@dataclass
class Selection:
    signs: np.ndarray
    seconds: float
    certified: bool
    choice: str


def score(rows, signs, weight):
    _, _, residual = quantization_residual(rows, signs)
    return float(squared_norm(output_residual(residual, signs, weight)).sum())


def draw_signs(rng, width):
    return 1 - 2 * rng.integers(0, 2, size=width)


def random_prefixes(assess, plain, width, seed, max_draws):
    start = perf_counter()
    rng = np.random.default_rng(seed)
    winner, choice = plain, "plain"
    best = assess(plain)
    times = [perf_counter() - start]
    winners = [(winner, choice)]
    for draw in range(1, max_draws + 1):
        trial = draw_signs(rng, width)
        value = assess(trial)
        if value < best:
            best = value
            winner, choice = trial, f"seed_{draw}"
        times.append(perf_counter() - start)
        winners.append((winner, choice))
    return winners, times


def audit_prefix(draws, prefixes, verify, audited):
    selections = []
    for (winners, elapsed), cached in zip(prefixes, audited):
        signs, choice = winners[draws]
        if choice not in cached:
            start = perf_counter()
            passed = verify(signs)
            cached[choice] = (passed, perf_counter() - start)
        passed, verification_seconds = cached[choice]
        selections.append(Selection(signs, elapsed[draws] + verification_seconds, passed, choice))
    return selections


def match_budget(target, prefixes, verify, audited):
    bare = np.median([times for _, times in prefixes], axis=0)
    at_most = np.flatnonzero(bare <= target)
    if len(at_most) and at_most[-1] == len(bare) - 1:
        raise RuntimeError("increase random budget pilot to bracket the target")
    last = int(at_most[-1]) if len(at_most) else 0
    for draws in range(last, -1, -1):
        selections = audit_prefix(draws, prefixes, verify, audited)
        if float(np.median([item.seconds for item in selections])) <= target or draws == 0:
            return draws, selections, audit_prefix(draws + 1, prefixes, verify, audited)


def select_masks(calibration, weight, width, seeds):
    groups32 = calibration.reshape(-1, width)
    threshold = integer_threshold(len(groups32), width)
    temperature = np.sqrt(2 * np.log(2 * len(groups32) * width))
    plain = np.ones(width, dtype=np.int64)
    dyadic, portfolios, seeded = [], [], []

    def assess(signs):
        return score(calibration, signs, weight)

    def verify(signs):
        return audit_crest(groups32, signs, threshold)

    assess(plain)
    verify(plain)
    dyadic_signs(groups32, temperature)
    for seed in seeds:
        start = perf_counter()
        signs = dyadic_signs(groups32, temperature)
        passed = verify(signs)
        elapsed = perf_counter() - start
        if not passed:
            raise ArithmeticError("dyadic selection did not pass the crest audit")
        dyadic.append(Selection(signs, elapsed, passed, "dyadic"))

        start = perf_counter()
        rng = np.random.default_rng(seed)
        first = draw_signs(rng, width)
        candidates = [("plain", plain), ("seed_1", first), ("dyadic", signs)]
        choice, winner = min(candidates, key=lambda entry: assess(entry[1]))
        passed_winner = passed if choice == "dyadic" else verify(winner)
        portfolios.append(Selection(winner, elapsed + perf_counter() - start, passed_winner, choice))

        start = perf_counter()
        passed_seed = verify(first)
        seeded.append(Selection(first, perf_counter() - start, passed_seed, "seed_1"))

    targets = [float(np.median([item.seconds for item in trial])) for trial in (dyadic, portfolios)]
    start = perf_counter()
    assess(plain)
    candidate_seconds = perf_counter() - start
    max_draws = max(3, int(np.ceil(1.6 * max(targets) / candidate_seconds)) + 2)
    prefixes = [random_prefixes(assess, plain, width, seed, max_draws) for seed in seeds]
    audited = [{} for _ in seeds]
    matched = [match_budget(target, prefixes, verify, audited) for target in targets]
    plain_selection = Selection(plain, 0, verify(plain), "plain")
    return {
        "plain": [plain_selection for _ in seeds],
        "seed_1": seeded,
        "dyadic": dyadic,
        "seed_search_dyadic_budget": matched[0][1],
        "seed_search_dyadic_budget_plus_one": matched[0][2],
        "portfolio": portfolios,
        "seed_search_portfolio_budget": matched[1][1],
        "seed_search_portfolio_budget_plus_one": matched[1][2],
    }, {
        "certified_squared_crest": threshold,
        "target_seconds": targets,
        "seed_draws_at_dyadic_budget": matched[0][0],
        "seed_draws_at_portfolio_budget": matched[1][0],
    }


def metric_set(out, reconstruction, reference, activation_energy, docs):
    ratios = out / reference
    return {
        "layer_nmse": float(out.sum() / reference.sum()),
        "activation_nmse": float(reconstruction.sum() / activation_energy),
        "layer_p95_relative_sse": float(np.quantile(ratios, 0.95)),
        "layer_p99_relative_sse": float(np.quantile(ratios, 0.99)),
        "layer_max_relative_sse": float(ratios.max()),
        "document_layer_nmse": {
            str(doc): float(out[docs == doc].sum() / reference[docs == doc].sum())
            for doc in np.unique(docs)
        },
    }


def layer_metrics(rows, signs, weight, reference_energy, docs):
    start = perf_counter()
    groups, peak, residual = quantization_residual(rows, signs)
    base_seconds = perf_counter() - start
    start = perf_counter()
    clipped, used_clipping = clipped_residual(groups, residual, peak)
    clip_seconds = perf_counter() - start
    start = perf_counter()
    minimax, used_minimax, near_count = minimax_residual(groups, residual, peak)
    minimax_seconds = perf_counter() - start
    group_energy = squared_norm(groups)
    rms = np.sqrt(group_energy / len(signs))
    crest = np.divide(peak[..., 0], rms, out=np.zeros_like(rms), where=rms > 0)
    reconstruction = squared_norm(residual).sum(axis=1)
    reconstruction_clip = squared_norm(clipped).sum(axis=1)
    reconstruction_minimax = squared_norm(minimax).sum(axis=1)
    if np.any(reconstruction_clip > reconstruction) or np.any(reconstruction_minimax > reconstruction):
        raise AssertionError("a scale rule increased reconstruction error")
    out = squared_norm(output_residual(residual, signs, weight))
    out_clip = squared_norm(output_residual(clipped, signs, weight))
    out_minimax = squared_norm(output_residual(minimax, signs, weight))
    choose_clipped = out_minimax <= out
    activation_energy = float(group_energy.sum())
    if activation_energy <= 0 or np.any(reference_energy <= 0):
        raise ValueError("relative metric requires nonzero reference energy")
    return {
        "absmax": metric_set(out, reconstruction, reference_energy, activation_energy, docs),
        "two_scale": metric_set(out_clip, reconstruction_clip, reference_energy, activation_energy, docs),
        "minimax": metric_set(out_minimax, reconstruction_minimax, reference_energy, activation_energy, docs),
        "output_gate_oracle": metric_set(
            np.minimum(out, out_minimax), np.where(choose_clipped, reconstruction_minimax, reconstruction),
            reference_energy, activation_energy, docs,
        ),
        "clip_usage": float(used_clipping.mean()),
        "clip_rows_output_worse": float(np.mean(out_clip > out)),
        "minimax_usage": float(used_minimax.mean()),
        "minimax_near_count": near_count,
        "minimax_rows_output_worse": float(np.mean(out_minimax > out)),
        "crest_p95": float(np.quantile(crest, 0.95)),
        "crest_max": float(crest.max()),
        "base_quant_seconds": base_seconds,
        "clip_extra_seconds": clip_seconds,
        "minimax_extra_seconds": minimax_seconds,
    }


def run_projection(bundle, index, width, seeds):
    name = str(bundle["projection_names"][index])
    x = bundle[f"p{index}_x"]
    w = np.asarray(bundle[f"p{index}_w"], dtype=np.float64, order="C")
    splits = bundle["splits"]
    docs = bundle["doc_ids"]
    if x.dtype != np.float32 or not np.isfinite(x).all() or not np.isfinite(w).all():
        raise ValueError(f"{name} needs finite binary32 activations and finite weights")
    if x.ndim != 2 or w.ndim != 2 or w.shape[1] != x.shape[1] or x.shape[1] % width:
        raise ValueError(f"invalid shapes or group width for {name}")
    if len(x) != len(splits) or len(x) != len(docs):
        raise ValueError(f"row alignment mismatch for {name}")
    split_set = ("cal", "in", "shift")
    if set(splits) != set(split_set) or any(
        len(set(splits[docs == doc])) != 1 for doc in np.unique(docs)
    ):
        raise ValueError("each document must belong to exactly one known split")
    selections, timing = select_masks(x[splits == "cal"], w, width, seeds)
    fold_times = []
    signs = selections["dyadic"][0].signs
    for _ in range(3):
        start = perf_counter()
        walsh(w.reshape(len(w), -1, width) * signs) / np.sqrt(width)
        fold_times.append(perf_counter() - start)
    timing["common_weight_fold_seconds"] = float(np.median(fold_times))
    bias = bundle[f"p{index}_b"] if f"p{index}_b" in bundle else 0
    evaluation = {}
    for split in split_set:
        subset = x[splits == split]
        evaluation[split] = (subset, squared_norm(subset @ w.T + bias), docs[splits == split])
    metrics = {}
    report = {}
    for method, trials in selections.items():
        summaries = []
        for seed, trial in zip(seeds, trials):
            key = trial.signs.tobytes()
            if key not in metrics:
                metrics[key] = {
                    split: layer_metrics(rows, trial.signs, w, ref, document_ids)
                    for split, (rows, ref, document_ids) in evaluation.items()
                }
            summaries.append({
                "seed": seed, "selection_seconds": trial.seconds, "crest_verified": trial.certified,
                "calibration_choice": trial.choice, "splits": metrics[key],
            })
        report[method] = summaries
    return {"projection": name, "input_width": x.shape[1], "output_width": len(w),
            "timing": timing, "methods": report}


def check_primitives():
    rng = np.random.default_rng(6147)
    groups = rng.normal(size=(24, 16)).astype(np.float32)
    groups[0, :] = 0
    groups[0, 0] = np.nextafter(np.float32(0), np.float32(1))
    signs = draw_signs(rng, 16)
    for threshold in (1, 4, 8, 15, 16):
        for row in groups:
            try:
                verify_squared_crest(row[None, :], signs, threshold)
            except AssertionError:
                expected = False
            else:
                expected = True
            assert audit_crest(row[None, :], signs, threshold) == expected
    x = groups[1:]
    w = rng.normal(size=(4, 16))
    z, peak, residual = quantization_residual(x, signs)
    w_rot = walsh(w * signs) / 4
    np.testing.assert_allclose(output_residual(residual, signs, w), residual[:, 0, :] @ w_rot.T)
    clipped, _ = clipped_residual(z, residual, peak)
    assert np.all(squared_norm(clipped) <= squared_norm(residual))
    stress = np.array([[[1.0, *([1 / 14] * 15)]]])
    err = round_residual(stress, np.ones((1, 1, 1)))
    np.testing.assert_allclose(squared_norm(err) / squared_norm(stress), 15 / 211)
    for width in MINIMAX_CLIP_RATIOS:
        b = np.r_[1, np.diff(np.sqrt(np.arange(LEVELS**2, LEVELS**2 + width)))]
        groups = b[None, None, :]
        peak = np.ones((1, 1, 1))
        base = round_residual(groups, peak)
        result, _, near = minimax_residual(groups, base, peak)
        expected = squared_norm(b[1:]) / squared_norm(b)
        assert near == 1
        np.testing.assert_allclose(squared_norm(result) / squared_norm(groups), expected)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixture", type=Path, help="captured activation NPZ")
    parser.add_argument("--block", type=int, default=128, help="Walsh and quantization group width")
    parser.add_argument("--seeds", nargs="+", type=int, default=SEEDS)
    parser.add_argument("--output", type=Path, required=True, help="JSON report")
    args = parser.parse_args()
    if args.block < 2 or args.block & (args.block - 1):
        parser.error("block width must be a power of two greater than one")
    check_primitives()
    with np.load(args.fixture, allow_pickle=False) as fixture:
        results = []
        for index, name in enumerate(fixture["projection_names"]):
            print(f"Checking {name} at group width {args.block}", flush=True)
            results.append(run_projection(fixture, index, args.block, args.seeds))
    args.output.write_text(json.dumps({"block": args.block, "levels": LEVELS,
                                      "projections": results}, indent=2) + "\n")


if __name__ == "__main__":
    main()
