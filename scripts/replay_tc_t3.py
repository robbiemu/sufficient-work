#!/usr/bin/env python3
"""Replay staged gradient-norm cutoff decisions on one CPU or CUDA device.

The measured implementations use float32 and the same forward-pass state.
CPU float64 audits the decisions using the same frozen float32 inputs and
parameters. The real-arithmetic proof requires upper bounds on the operator
norms. The inflated numerical SVDs and early decision guard are empirical
floating-point safeguards.
"""

import argparse
from dataclasses import dataclass
from hashlib import sha256
import json
from math import floor, sqrt
from pathlib import Path
import platform
from statistics import median
from time import perf_counter

import numpy as np
import torch


DIGITS_SHA256 = "09f66e6debdee2cd2b5ae59e0d6abbb73fc2b0e0185d2e1957e9ebb51e23aa22"
DIGIT_SEEDS = (19, 37, 83)
QUANTILES = (0.1, 0.5, 0.9)
GUARD = 5e-5


@dataclass
class Fixture:
    name: str
    weights: tuple
    biases: tuple
    validation: tuple
    pool: tuple
    details: dict


@dataclass
class Forward:
    activation_factors: list
    masks: list
    residual: torch.Tensor


def forward(weights, biases, inputs, labels):
    activation_factors = []
    masks = []
    for layer, (weight, bias) in enumerate(zip(weights, biases)):
        activation_factors.append(inputs.square().sum(dim=1) + 1)
        inputs = torch.addmm(bias, inputs, weight.T)
        if layer < len(weights) - 1:
            inputs = inputs.relu()
            masks.append(inputs > 0)
    residual = inputs.softmax(dim=1)
    target = labels[:, None]
    residual.scatter_(1, target, residual.gather(1, target) - 1)
    return Forward(activation_factors, masks, residual)


def full_squared_norms(weights, state):
    """Full batched reverse with one rank-one norm calculation per layer."""
    residual = state.residual
    squared = torch.zeros_like(state.activation_factors[0])
    for layer in reversed(range(len(weights))):
        squared.addcmul_(state.activation_factors[layer], residual.square().sum(dim=1))
        if layer:
            residual = residual @ weights[layer]
            residual.mul_(state.masks[layer - 1])
    return squared


def spectral_bound_squares(weights):
    """Time CPU binary64 SVDs, including staging weights and returning scalars."""
    # A_0 vanishes in the first recurrence, so W_1 is unnecessary.
    inflation = 1 + 16 * torch.finfo(weights[0].dtype).eps
    bounds = [0.0]
    for weight in weights[1:]:
        singular = torch.linalg.svdvals(weight.to(device="cpu", dtype=torch.float64))[0]
        bounds.append(float(singular) ** 2 * inflation)
    return tuple(bounds)


class Trace:
    """Phase times from a separate diagnostic pass, plus visited rows."""

    def __init__(self, device):
        self.cuda = device.type == "cuda"
        self.phases = []
        self.previous = None
        self.layers = []

    def mark(self, phase):
        if self.cuda:
            tick = torch.cuda.Event(enable_timing=True)
            tick.record()
        else:
            tick = perf_counter()
        if self.previous is not None:
            name, start = self.previous
            self.phases.append((name, start, tick))
        self.previous = (phase, tick)

    def phase_times(self):
        result = {}
        for phase, start, end in self.phases:
            elapsed = start.elapsed_time(end) if self.cuda else 1000 * (end - start)
            result[phase] = result.get(phase, 0.0) + elapsed
        return result


def staged_decisions(weights, state, bound_squares, cutoff, trace=None):
    """Accept on the lower endpoint and reject on the upper endpoint."""
    mark = trace.mark if trace is not None else None
    if mark:
        mark("nested_factors")
    # The weighted prefix of squared cotangent norms is at most
    # factors[layer] times the current squared cotangent norm.
    factors = [state.activation_factors[0]]
    for layer in range(1, len(weights)):
        factors.append(torch.add(state.activation_factors[layer], factors[-1],
                                 alpha=bound_squares[layer]))

    guard = GUARD * max(1, abs(cutoff))
    residual = state.residual
    rows = len(residual)
    active = torch.arange(rows, device=residual.device)
    squared = torch.zeros_like(state.activation_factors[0])
    decisions = None
    for layer in reversed(range(len(weights))):
        if mark:
            mark("interval_and_decisions")
        compacted = len(active) != rows
        coefficient = state.activation_factors[layer]
        if compacted:
            coefficient = coefficient.index_select(0, active)
        residual_squared = residual.square().sum(dim=1)
        lower = torch.addcmul(squared, coefficient, residual_squared)
        if not layer:
            accepted = lower > cutoff
            if compacted:
                decisions.index_copy_(0, active, accepted)
            else:
                decisions = accepted
            if trace is not None:
                trace.layers.append((active, lower, lower, accepted, ~accepted))
            break
        factor = factors[layer]
        if compacted:
            factor = factor.index_select(0, active)
        upper = torch.addcmul(squared, factor, residual_squared)
        accepted = lower > cutoff + guard
        rejected = upper <= cutoff - guard
        if compacted:
            decisions.index_copy_(0, active, accepted)
        else:
            decisions = accepted
        if trace is not None:
            trace.layers.append((active, lower, upper, accepted.clone(), rejected))

        if mark:
            mark("compaction")
        keep = torch.nonzero(~(accepted | rejected), as_tuple=True)[0]
        if not len(keep):
            break
        squared = lower
        if len(keep) != len(active):
            active = active.index_select(0, keep)
            residual = residual.index_select(0, keep)
            squared = lower.index_select(0, keep)

        if mark:
            mark("reverse_matmul_and_mask")
        mask = state.masks[layer - 1]
        if len(active) != rows:
            mask = mask.index_select(0, active)
        residual = residual @ weights[layer]
        residual.mul_(mask)
    if mark:
        mark(None)
    return decisions


def measure(operation, device):
    if device.type == "cuda":
        torch.cuda.synchronize(device)
    start = perf_counter()
    result = operation()
    if device.type == "cuda":
        torch.cuda.synchronize(device)
    return result, 1000 * (perf_counter() - start)


def timing(samples):
    return {"median_ms": median(samples), "samples_ms": samples}


def audit_decisions(decisions, truth):
    for decision, expected in zip(decisions, truth, strict=True):
        if not torch.equal(decision.cpu(), expected):
            disagreements = int((decision.cpu() != expected).sum())
            raise AssertionError(f"{disagreements} decisions disagree with CPU float64")


def measure_pair(full, staged, truth, device, args):
    operations = (full, staged)
    samples = [[], []]
    for repeat in range(args.warmup + args.repeats):
        # Reverse the order on alternating pairs to reduce timing order effects.
        for method in ((0, 1) if repeat % 2 == 0 else (1, 0)):
            decisions, elapsed = measure(operations[method], device)
            audit_decisions(decisions, truth)
            if repeat >= args.warmup:
                samples[method].append(elapsed)
    return {"full": timing(samples[0]), "staged": timing(samples[1])}


def trace_batches(weights, states, bounds, cutoff, reference, same_forward_reference, device):
    traces = [Trace(device) for _ in states]
    traced = [
        staged_decisions(weights, state, bounds, cutoff, trace)
        for state, trace in zip(states, traces, strict=True)
    ]
    if device.type == "cuda":
        torch.cuda.synchronize(device)
    audit_decisions(traced, [score > cutoff for score in reference])
    reports = []
    for trace, score, same_forward_score in zip(traces, reference, same_forward_reference, strict=True):
        active_rows, accepted, rejected = [], [], []
        interval_excursion = 0.0
        recomputed_excursion = 0.0
        for active, lower, upper, yes, no in trace.layers:
            active_rows.append(len(active))
            accepted.append(int(yes.sum()))
            rejected.append(int(no.sum()))
            ids = active.cpu()
            lower64, upper64 = lower.cpu().double(), upper.cpu().double()
            same_forward = same_forward_score.index_select(0, ids)
            recomputed = score.index_select(0, ids)
            interval_excursion = max(interval_excursion, relative_excursion(lower64, upper64, same_forward))
            recomputed_excursion = max(recomputed_excursion, relative_excursion(lower64, upper64, recomputed))
        missing = len(weights) - len(active_rows)
        active_rows += [0] * missing
        accepted += [0] * missing
        rejected += [0] * missing
        products = sum(rows * weight.numel() for rows, weight in
                       zip(active_rows[1:], reversed(weights[1:]), strict=True))
        if sum(accepted) != int((score > cutoff).sum()) or sum(accepted + rejected) != len(score):
            raise AssertionError("stage trace does not account for every decision")
        if interval_excursion > GUARD:
            raise AssertionError("an interval exceeds the audit tolerance on the shared forward state")
        reports.append({
            "rows": len(score),
            "active_rows_output_to_input": active_rows,
            "accepts_output_to_input": accepted,
            "rejects_output_to_input": rejected,
            "reverse_multiply_adds": products,
            "max_relative_interval_excursion_same_forward": interval_excursion,
            "max_relative_interval_excursion_recomputed_forward": recomputed_excursion,
            "diagnostic_phase_ms": trace.phase_times(),
        })
    return reports


def relative_excursion(lower, upper, score):
    distance = torch.maximum(lower - score, score - upper)
    return float((distance / score.abs().clamp_min(1)).max())


def checked_reference(weights, biases, data):
    inputs, labels = data
    state = forward(weights, biases, inputs.double(), labels)
    result = full_squared_norms(weights, state)
    if not torch.isfinite(result).all():
        raise ArithmeticError("the float64 reference produced nonfinite norms")
    return state, result


def reference_checks(weights, audited, measured):
    shared_forward_scores = []
    mismatched_bits = 0
    mismatched_examples = 0
    for (reference_state, _), state in zip(audited, measured, strict=True):
        masks = [mask.cpu() for mask in state.masks]
        flips = [mask != higher for mask, higher in zip(masks, reference_state.masks, strict=True)]
        mismatched_bits += sum(int(flip.sum()) for flip in flips)
        mismatched_examples += int(torch.stack([flip.any(dim=1) for flip in flips]).any(dim=0).sum())
        promoted = Forward([a.cpu().double() for a in state.activation_factors],
                           masks, state.residual.cpu().double())
        shared_forward_scores.append(full_squared_norms(weights, promoted))
    return shared_forward_scores, mismatched_bits, mismatched_examples


def decisions_from_cutoff(weights, states, cutoff):
    return [full_squared_norms(weights, state) > cutoff for state in states]


def batch_data(dataset, batch_size):
    inputs, labels = dataset
    return list(zip(inputs.split(batch_size), labels.split(batch_size), strict=True))


def run_fixture(fixture, device, args, batch_sizes):
    weights = tuple(weight.to(device) for weight in fixture.weights)
    biases = tuple(bias.to(device) for bias in fixture.biases)
    weights64 = tuple(weight.double() for weight in fixture.weights)
    biases64 = tuple(bias.double() for bias in fixture.biases)
    _, validation = checked_reference(weights64, biases64, fixture.validation)
    # Round once to a shared representable threshold. The float64 audit uses it too.
    cutoffs = [float(np.float32(np.quantile(validation.numpy(), q))) for q in QUANTILES]
    bounds, first_build = measure(lambda: spectral_bound_squares(weights), device)

    # Model a fully refreshed checkpoint by changing every weight after conversion
    # to the measured dtype. Validation, fitting and this mock update are offline.
    refreshed_weights = tuple(weight + 1e-4 for weight in weights)
    refresh = [measure(lambda: spectral_bound_squares(refreshed_weights), device)[1]
               for _ in range(args.refresh_repeats)]
    pool = tuple(value.to(device) for value in fixture.pool)
    batches = []
    for batch_size in batch_sizes:
        host_batches = batch_data(fixture.pool, batch_size)
        device_batches = batch_data(pool, batch_size)
        audited = [checked_reference(weights64, biases64, part) for part in host_batches]
        reference = [squared for _, squared in audited]

        def forward_batches():
            return [forward(weights, biases, *part) for part in device_batches]

        states = forward_batches()
        same_forward_reference, mismatched_bits, mismatched_examples = reference_checks(weights64, audited, states)
        common = [measure(forward_batches, device)[1] for _ in range(args.repeats)]
        full_work = len(pool[0]) * sum(weight.numel() for weight in weights[1:])
        regimes = []
        for quantile, cutoff in zip(QUANTILES, cutoffs, strict=True):
            truth = [score > cutoff for score in reference]

            def run_staged(prepared):
                return [staged_decisions(weights, state, bounds, cutoff) for state in prepared]

            warm = measure_pair(lambda: decisions_from_cutoff(weights, states, cutoff),
                                lambda: run_staged(states), truth, device, args)
            cold = None
            if not args.quick:
                def cold_states():
                    return (forward(weights, biases, *part) for part in device_batches)

                cold = measure_pair(lambda: decisions_from_cutoff(weights, cold_states(), cutoff),
                                    lambda: run_staged(cold_states()), truth, device, args)
            detailed = trace_batches(weights, states, bounds, cutoff, reference, same_forward_reference, device)
            used_work = sum(batch["reverse_multiply_adds"] for batch in detailed)
            saved_ms = warm["full"]["median_ms"] - warm["staged"]["median_ms"]
            refresh_sweeps = floor(median(refresh) / saved_ms) + 1 if saved_ms > 0 else None
            regimes.append({
                "validation_quantile": quantile,
                "cutoff": cutoff,
                "guard": GUARD * max(1, abs(cutoff)),
                "accepted_rows": sum(int(expected.sum()) for expected in truth),
                "decision_sha256": sha256(torch.cat(truth).numpy().tobytes()).hexdigest(),
                "full_reverse_multiply_adds": full_work,
                "staged_reverse_multiply_adds": used_work,
                "staged_reverse_fraction": used_work / full_work,
                "after_forward_wall": warm,
                "forward_and_reverse_wall": cold,
                "whole_pool_sweeps_to_repay_refresh_at_median": refresh_sweeps,
                "per_batch": detailed,
            })
        squared = [full_squared_norms(weights, state).cpu().double() for state in states]
        relative_score_error = max(float(((value - score).abs() / score.abs().clamp_min(1)).max())
                                   for value, score in zip(squared, reference, strict=True))
        batches.append({
            "batch_size": batch_size,
            "batch_count": len(host_batches),
            "shared_forward_wall": timing(common),
            "max_relative_full_score_error": relative_score_error,
            "relu_mask_bit_disagreements_vs_float64": mismatched_bits,
            "examples_with_different_relu_masks_vs_float64": mismatched_examples,
            "cutoff_regimes": regimes,
        })
        print(f"{fixture.name} batch {batch_size}: " + ", ".join(
            f"q={r['validation_quantile']:g} reverse={r['staged_reverse_fraction']:.1%} "
            f"full/staged={r['after_forward_wall']['full']['median_ms']:.3f}/"
            f"{r['after_forward_wall']['staged']['median_ms']:.3f} ms"
            for r in regimes
        ), flush=True)

    checkpoint = sha256()
    for tensor in (*fixture.weights, *fixture.biases):
        checkpoint.update(tensor.numpy().tobytes())
    return {
        "fixture": fixture.name,
        "details": fixture.details,
        "checkpoint_sha256": checkpoint.hexdigest(),
        "layer_widths": [fixture.weights[0].shape[1], *(len(w) for w in fixture.weights)],
        "validation_rows": len(fixture.validation[0]),
        "pool_rows": len(fixture.pool[0]),
        "operator_bound_squares": bounds,
        "first_bound_build_ms": first_build,
        "full_checkpoint_refresh_wall": timing(refresh),
        "batches": batches,
    }


def model_tensors(weights, biases):
    return (tuple(torch.tensor(w, dtype=torch.float32) for w in weights),
            tuple(torch.tensor(b, dtype=torch.float32) for b in biases))


def data_tensors(features, labels):
    return torch.tensor(features, dtype=torch.float32), torch.tensor(labels, dtype=torch.int64)


def synthetic_fixtures(quick):
    specs = ((3, 64, sqrt(2)), (5, 128, 0.45)) if quick else (
        (3, 128, sqrt(2)), (7, 512, sqrt(2)), (7, 512, 0.45), (9, 768, sqrt(2)),
    )
    for hidden, width, gain in specs:
        rng = np.random.default_rng(619)
        layers = (width,) * (hidden + 1) + (10,)
        weights = [rng.normal(size=(outgoing, incoming)) * scale / sqrt(incoming)
                   for incoming, outgoing, scale in zip(
                       layers[:-1], layers[1:], (gain,) * hidden + (1,), strict=True)]
        biases = [rng.normal(scale=0.15, size=len(weight)) for weight in weights]

        def draw(rows):
            amplitude = np.exp(rng.normal(scale=0.45, size=(rows, 1)))
            return data_tensors(amplitude * rng.normal(size=(rows, width)),
                                rng.integers(10, size=rows))

        yield Fixture(
            f"synthetic_h{hidden}_w{width}_g{gain:.3g}",
            *model_tensors(weights, biases),
            draw(64 if quick else 384), draw(128 if quick else 1024),
            {"seed": 619, "hidden_gain": gain, "synthetic": True},
        )


def fit_digits(inputs, labels, seed):
    """Same initialization and 160 full-batch updates as the prior digits replay."""
    rng = np.random.default_rng(seed)
    widths = (64, 48, 48, 32, 10)
    weights = [rng.normal(size=(outgoing, incoming)) * np.sqrt(2 / incoming)
               for incoming, outgoing in zip(widths, widths[1:])]
    biases = [np.zeros(len(weight)) for weight in weights]
    for _ in range(160):
        history = [inputs]
        for weight, bias in zip(weights[:-1], biases[:-1], strict=True):
            history.append(np.maximum(history[-1] @ weight.T + bias, 0))
        logits = history[-1] @ weights[-1].T + biases[-1]
        peak = logits.max(axis=1, keepdims=True)
        residual = np.exp(logits - (peak + np.log(np.exp(logits - peak).sum(axis=1, keepdims=True))))
        residual[np.arange(len(labels)), labels] -= 1
        residual /= len(inputs)
        for layer in reversed(range(len(weights))):
            if layer:
                previous = (residual @ weights[layer]) * (history[layer] > 0)
            weights[layer] -= 0.2 * residual.T @ history[layer]
            biases[layer] -= 0.2 * residual.sum(axis=0)
            if layer:
                residual = previous
    return model_tensors(weights, biases)


def digit_fixtures(path, quick):
    if sha256(path.read_bytes()).hexdigest() != DIGITS_SHA256:
        raise ValueError(f"{path} does not match the pinned scikit-learn 1.7.2 digits archive")
    data = np.loadtxt(path, delimiter=",")
    for seed in DIGIT_SEEDS[:1] if quick else DIGIT_SEEDS:
        train, validation, pool = np.split(np.random.default_rng(seed).permutation(len(data)),
                                           (900, 1200))
        features = data[:, :-1] / 16
        features -= features[train].mean(axis=0)
        labels = data[:, -1].astype(np.int64)
        yield Fixture(
            f"digits_{seed}", *fit_digits(features[train], labels[train], seed),
            data_tensors(features[validation], labels[validation]),
            data_tensors(features[pool], labels[pool]),
            {"seed": seed, "train_rows": len(train), "digits_sha256": DIGITS_SHA256},
        )


def audit_ties(device):
    weights, biases = model_tensors(([[1]], [[1], [1]]), ([0], [0, 0]))
    inputs, labels = data_tensors([[1], [0]], [0, 0])
    weights = tuple(w.to(device) for w in weights)
    biases = tuple(b.to(device) for b in biases)
    prepared = forward(weights, biases, inputs.to(device), labels.to(device))
    bounds = spectral_bound_squares(weights)
    scores = full_squared_norms(weights, prepared)
    nominal = np.float32(1)
    for cutoff, truth in (
        (np.nextafter(nominal, np.float32(0)), [True, False]),
        (nominal, [False, False]),
        (np.nextafter(nominal, np.float32(2)), [False, False]),
        (np.float32(0.5), [True, False]),
    ):
        expected = torch.tensor(truth)
        audit_decisions([scores > float(cutoff)], [expected])
        audit_decisions([staged_decisions(weights, prepared, bounds, float(cutoff))], [expected])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--device", default="cpu", help="cpu, cuda, or a CUDA device such as cuda:0")
    parser.add_argument("--digits", type=Path, help="pinned scikit-learn 1.7.2 digits.csv.gz")
    parser.add_argument("--suite", choices=("all", "synthetic", "digits"), default="all")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=1, help="CPU torch intra-op threads")
    parser.add_argument("--repeats", type=int, help="timed samples, default 7 or 3 with --quick")
    parser.add_argument("--warmup", type=int, default=2)
    parser.add_argument("--refresh-repeats", type=int, default=3)
    parser.add_argument("--batch-sizes", type=int, nargs="+")
    parser.add_argument("--quick", action="store_true", help="smaller fixtures and after-forward timing")
    args = parser.parse_args()
    if args.suite == "digits" and not args.digits:
        parser.error("--suite digits requires --digits")
    if args.repeats is None:
        args.repeats = 3 if args.quick else 7
    batch_sizes = args.batch_sizes or ((16, 64) if args.quick else (64, 512))
    if min(args.threads, args.repeats, args.refresh_repeats, *batch_sizes) < 1 or args.warmup < 0:
        parser.error("thread, repeat and batch counts must be positive and warmup nonnegative")
    device = torch.device(args.device)
    if device.type not in ("cpu", "cuda"):
        parser.error("expected a CPU or CUDA device")
    if device.type == "cuda":
        torch.cuda.set_device(device if device.index is not None else 0)
    torch.set_num_threads(args.threads)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")

    with torch.inference_mode():
        audit_ties(device)
        fixtures = []
        if args.suite != "digits":
            fixtures.extend(synthetic_fixtures(args.quick))
        if args.digits and args.suite != "synthetic":
            fixtures.extend(digit_fixtures(args.digits, args.quick))
        results = [run_fixture(fixture, device, args, batch_sizes) for fixture in fixtures]
    output = {
        "schema": 1,
        "torch": torch.__version__,
        "numpy": np.__version__,
        "platform": platform.platform(),
        "cpu_machine": platform.machine(),
        "device": str(device),
        "cuda_device": torch.cuda.get_device_name(device) if device.type == "cuda" else None,
        "cuda_version": torch.version.cuda if device.type == "cuda" else None,
        "float32_matmul_precision": torch.get_float32_matmul_precision(),
        "args": {
            "threads": args.threads,
            "repeats": args.repeats,
            "warmup": args.warmup,
            "refresh_repeats": args.refresh_repeats,
            "batch_sizes": batch_sizes,
            "quick": args.quick,
        },
        "timing_unit": "milliseconds for one full candidate-pool sweep, except per-batch traces",
        "phase_timer": "CUDA events" if device.type == "cuda" else "host perf_counter",
        "phase_timing": "separate instrumented pass, excluded from wall timings",
        "reference": "strict CPU float64 full reverse on the same stored float32 data and weights",
        "interval_reference": "strict CPU float64 reverse with the measured forward state and masks",
        "bound_method": "CPU float64 SVD on all used matrices, squared and inflated",
        "refresh_measurement": "recompute bounds for a deterministically perturbed checkpoint",
        "absolute_guard": "5e-5 times max(1, abs(cutoff)) for nonterminal decisions",
        "analytic_tie_checks_passed": True,
        "fixtures": results,
    }
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
