"""Replay the four public Spark fixtures and audit the fixed graph return."""

import argparse
from copy import copy
from hashlib import sha256
import json
from pathlib import Path
import sys
from time import perf_counter_ns

import numpy as np
import torch
from torch.nn.attention import SDPBackend, sdpa_kernel
from torch.nn.functional import scaled_dot_product_attention
import triton

from conditional_graph import ConditionalGraph
from fixed_reader import FixedReader
from integer_oracle import Capture, PASS, common
import integer_oracle as oracle
from integer_timing_graph import integer_tape_audit, string_audit, summary
from packed_variants import PackedVariantReader, PackedVariantSequentialReader
from panel_oracle import audit
from parallel_reader import ParallelReader


def words(tensor):
    return tensor.reshape(6, 128).view(torch.int16).cpu().numpy().view(np.uint16).copy()


def read_state(reader):
    pressure, compact = [tensor.cpu().numpy().copy() for tensor in
                         (reader.pressure, reader.compact_pressure)]
    selected = [tile for tile in reader.selected.tolist() if tile >= 0]
    return dict(
        pressure=[float(x) if np.isfinite(x) else None for x in pressure],
        compact_pressure=[float(x) if np.isfinite(x) else None for x in compact],
        selected=selected,
        plan=reader.plan.tolist(),
        checks=reader.checks.item(),
        fallback_needed_heads=int((~((compact >= 0.) & (compact <= PASS))).sum()),
    )


def static_graph(call):
    call()
    torch.cuda.synchronize()
    graph = torch.cuda.CUDAGraph()
    with torch.cuda.graph(graph):
        out = call()
    return graph.replay, out


def observe(arms):
    observed = {}
    for name, (call, out) in arms.items():
        call()
        observed[name] = words(out)
    return observed


def time_arms(arms, warmup, repeats):
    starts = torch.cuda.Event(enable_timing=True)
    stops = torch.cuda.Event(enable_timing=True)
    names = list(arms)
    event = {name: [] for name in arms}
    wall = {name: [] for name in arms}
    for sample in range(-warmup, repeats):
        idx = sample % len(names)
        schedule = names[idx:] + names[:idx]
        if (sample // len(names)) % 2:
            schedule.reverse()
        for name in schedule:
            torch.cuda.synchronize()
            begin = perf_counter_ns()
            starts.record()
            arms[name][0]()
            stops.record()
            stops.synchronize()
            end = perf_counter_ns()
            if sample >= 0:
                event[name].append(1000 * starts.elapsed_time(stops))
                wall[name].append((end - begin) / 1000)
    return {
        "graph_event_us": {name: summary(values) for name, values in event.items()},
        "graph_synchronized_wall_us": {name: summary(values) for name, values in wall.items()},
        "graph_paired_event_ratio_to_flash": {
            name: summary([x / y for x, y in zip(values, event["flash"])])
            for name, values in event.items() if name != "flash"
        },
        "graph_paired_wall_ratio_to_flash": {
            name: summary([x / y for x, y in zip(values, wall["flash"])])
            for name, values in wall.items() if name != "flash"
        },
    }


def check_fallback(reader, capture, call, before):
    q0 = reader.q[0, 0].clone()
    try:
        reader.q[0, 0] = 2. ** -56
        call()
        finite = read_state(reader)
        if finite["compact_pressure"][0] is not None or not 0 <= finite["pressure"][0] <= PASS:
            raise ArithmeticError("finite off-grid query did not enter checked dense fallback")
        changed = copy(capture)
        changed.q64 = common.widen(words(reader.q))
        error = audit(changed)({"finite_off_grid": common.widen(words(reader.out))})["finite_off_grid"]
        if not np.all(error <= finite["pressure"]):
            raise ArithmeticError("the off-grid return exceeded its certified pressure")

        reader.q[0, 0] = float("nan")
        call()
        rejected = read_state(reader)
        if rejected["pressure"][0] is not None or not np.isnan(common.widen(words(reader.out))[0]).all():
            raise ArithmeticError("nonfinite query was not rejected")
    finally:
        reader.q[0, 0] = q0
        call()
    if not np.array_equal(before, words(reader.out)):
        raise ArithmeticError("restoring the supported query changed its original return")
    return {"finite_off_grid": finite, "finite_off_grid_directed_error": error.tolist(),
            "nonfinite_rejection": rejected}


def reciprocal_tape_audit(capture, tape):
    scores, weights, values = tape
    f32 = np.float32
    q = capture.q64.astype(f32)
    km, ks = [common.widen(w).astype(f32)[None, :, :] for w in (capture.km, capture.ks)]
    effective = q[:, None, :] * ks
    step = np.maximum(np.abs(effective).max(axis=2, keepdims=True) * f32(1. / 32512), f32(2. ** -80))
    quantized = np.clip(np.rint(effective * (f32(1.) / step)), -32512, 32512).astype(np.int32)
    code = 4 * capture.key_high.astype(np.int16) + (capture.shared & 3)
    expected_scores = oracle.intdot(quantized, code.transpose(0, 2, 1))
    expected_values = oracle.intdot(weights, capture.shared // 4)
    bias = oracle.tree(q[:, None, :] * km)
    score = oracle.fma(step, expected_scores.astype(f32), bias[:, :, None]) * oracle.S
    actual_exp = np.exp(score.astype(np.float64) - score.max(axis=2, keepdims=True)) * 32512.
    distance = np.abs(actual_exp - weights)
    radius = .5 + actual_exp * 2. ** -15 + 2. ** -90
    if (not np.array_equal(scores, expected_scores) or not np.array_equal(values, expected_values)
            or np.any((weights < 0) | (weights > 32512) | (distance > radius))):
        raise ArithmeticError("reciprocal integer tape did not match independent codes and dots")
    return dict(signed_score_integer_dots_checked=int(scores.size),
                integer_weight_codes_checked=int(weights.size), signed_value_integer_dots_checked=int(values.size),
                integer_weight_max_distance_from_scaled_real_exp=float(distance.max()),
                integer_weight_max_radius_utilization=float((distance / radius).max()))


def run(path, args):
    capture = Capture(path)
    if args.slope:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bounds"))
        from slope_scaled import scaled_metadata

        fields = scaled_metadata(capture)[0][:2].reshape(2, -1)
        suffix_pages = capture.total_pages - capture.pages
        capture.metadata = np.concatenate((capture.metadata, np.pad(fields, ((0, 0), (0, suffix_pages)))))
    layout = dict(budget=args.budget, warps=args.warps, raw_warps=args.raw_warps,
                  finish_width=args.finish_width, ordering=args.ordering)
    options = dict(reciprocal=args.reciprocal, slope=args.slope, wider=args.wider)
    if args.schedule == "serial" and not any(options.values()):
        reader = FixedReader(capture, **layout)
    elif not any(options.values()):
        reader = ParallelReader(capture, schedule=args.schedule, **layout)
    elif args.schedule == "serial":
        reader = PackedVariantSequentialReader(capture, **options, **layout)
    else:
        reader = PackedVariantReader(capture, schedule=args.schedule, **options, **layout)
    kernels = {name: string_audit(kernel) for name, kernel in reader.launch(inspect=True).items()}
    if not kernels["packed"]["integer_mma_instruction_lines"] or any(
        pt["floating_mma_instruction_lines"] or pt["ftz_modifier_lines"] for pt in kernels.values()
    ):
        raise ArithmeticError("compiled graph violated the checked arithmetic contract")

    int_audit = None
    if not args.no_tape:
        reader.record_integer_tape()
        tape = [t.cpu().numpy()[:, :capture.sealed_tiles] for t in reader.integer_tape]
        int_audit = reciprocal_tape_audit(capture, tape) if args.reciprocal else integer_tape_audit(capture, tape, oracle)

    def flash():
        return scaled_dot_product_attention(reader.q[None, :, None, :], reader.k[None, None, :, :],
                                            reader.v[None, None, :, :], enable_gqa=True)

    arms = {"flash": static_graph(flash), "fixed_static": static_graph(reader.launch)}
    if args.conditional:
        conditional = ConditionalGraph(reader, args.conditional)
        arms["fixed_conditional"] = conditional.replay, reader.out
    state = None
    for name, entries in arms.items():
        if name != "flash":
            entries[0]()
            observed = read_state(reader)
            if state is not None and state != observed:
                raise ArithmeticError("static and conditional checkpoints differed")
            state = observed
    before = observe(arms)
    for name, actual in before.items():
        if name.startswith("fixed") and not np.array_equal(actual, before["fixed_static"]):
            raise ArithmeticError("static and conditional words differed")
    errors = audit(capture)({name: common.widen(actual) for name, actual in before.items()})
    pressure = state["pressure"]
    if any(p is None or not 0 <= p <= PASS for p in pressure) or any(
        not np.all(errors[name] <= pressure) for name in arms if name.startswith("fixed")
    ):
        raise ArithmeticError("an independent directed check exceeded its certified pressure")

    references = None
    if args.referencedir:
        with np.load(args.referencedir / (path.stem + ".raw.npz"), allow_pickle=False) as reference:
            expected = reference["graph_fixed_certificate_output_bf16"]
        references = int(np.count_nonzero(expected != before["fixed_static"]))

    latency = time_arms(arms, args.warmup, args.repeats)
    after = observe(arms)
    if any(not np.array_equal(before[name], after[name]) for name in arms) or state != read_state(reader):
        raise ArithmeticError("the timed paths changed their outputs or decisions")
    mutation = None
    if args.mutate_q:
        selected = "fixed_conditional" if args.conditional else "fixed_static"
        mutation = check_fallback(reader, capture, arms[selected][0], before[selected])
    return {
        **capture.ledger(), "telemetry": state, "compiled": kernels, "integer_audit": int_audit,
        "normalized_error_upper": {key: value.tolist() for key, value in errors.items()},
        "bf16_word_differences_from_original_fixed_cap1": references,
        "out_sha256_le_u16": {name: sha256(w.astype("<u2").tobytes()).hexdigest()
                              for name, w in before.items()},
        "query_mutation_test": mutation,
        **latency,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--referencedir", type=Path)
    parser.add_argument("--conditional", type=Path)
    parser.add_argument("--mutate-q", action="store_true")
    parser.add_argument("--no-tape", action="store_true")
    parser.add_argument("--budget", type=int, default=4)
    parser.add_argument("--warps", type=int, choices=(4, 8), default=4)
    parser.add_argument("--raw-warps", type=int, choices=(4, 8), default=8)
    parser.add_argument("--finish-width", type=int, choices=(4, 8, 16, 32), default=8)
    parser.add_argument("--ordering", choices=("initial", "refresh"), default="initial")
    parser.add_argument("--schedule", choices=("serial", "parallel", "one_then_parallel"), default="serial")
    parser.add_argument("--reciprocal", action="store_true")
    parser.add_argument("--slope", action="store_true")
    parser.add_argument("--wider", action="store_true")
    parser.add_argument("--warmup", type=int, default=12)
    parser.add_argument("--repeats", type=int, default=48)
    args = parser.parse_args()
    paths = sorted(args.input.glob("*.npz")) if args.input.is_dir() else [args.input]
    if not paths or min(args.repeats, args.warmup) < 1:
        parser.error("input captures and positive run counts are required")
    if args.schedule != "serial" and (args.conditional or args.ordering != "initial"):
        parser.error("parallel waves currently use static graph capture and frozen ordering")
    print(json.dumps({"run": {
        "torch": torch.__version__, "triton": triton.__version__, "cuda": torch.version.cuda,
        "device": torch.cuda.get_device_name(), "capability": torch.cuda.get_device_capability(),
        "budget": args.budget, "ordering": args.ordering, "packed_warps": args.warps,
        "schedule": args.schedule,
        "packed_options": {"reciprocal": args.reciprocal, "slope": args.slope, "wider": args.wider},
        "raw_warps": args.raw_warps, "finish_width": args.finish_width,
        "warmup": args.warmup, "repeats": args.repeats,
    }}), flush=True)
    with torch.inference_mode(), sdpa_kernel(SDPBackend.FLASH_ATTENTION):
        for path in paths:
            print(json.dumps(run(path, args), allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
