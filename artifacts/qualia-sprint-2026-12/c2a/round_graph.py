#!/usr/bin/env python3
"""Compare graph replay and eager launch of the same FP64 C2a recurrence."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import median
import sys
from time import perf_counter

import numpy as np
import torch

import exact_tc_c2_independent as rational
import replay_tc_c2 as rounding
import replay_tc_c2_sample_space as replay


SOURCE_HASHES = {
    rational: "6d0c1128f8d161b45b96d7fa5a7a048232630c712e6d9c37c4fe44f8e8186851",
    rounding: "9c9879b2115f47d2115d998234c4c6eac6fce45742f3e5ffb46eb90c26d315a1",
    replay: "786d748ff496da26fb8f66f83fb76f5359ef5a556bed618f884172404d4068cf",
}
PANELS = {"p0": (1152, 896), "p1": (248, 4864)}
ARMS = ("eager", "graph")
BLOCK = 128
DAMPING = 0.02
WARMUPS = 2
PAIRS = 20
CENTER_TOL = 1e-8


def file_hash(path):
    return sha256(path.read_bytes()).hexdigest()


def array_hash(array):
    return sha256(array.tobytes(order="C")).hexdigest()


def mark(event):
    print(event, file=sys.stderr, flush=True)


def codes_hash(codes):
    return array_hash(codes.cpu().numpy())


def expect_codes(codes, expected, label):
    observed = codes_hash(codes)
    if observed != expected:
        raise AssertionError(f"{label}: wrong code order ({observed}, expected {expected})")
    return observed


def public_inputs(trace, capture, panel):
    n, width = PANELS[panel]
    with np.load(trace, allow_pickle=False) as archive:
        if set(archive.files) != {f"{name}_{kind}" for name in PANELS for kind in ("x", "w")}:
            raise ValueError("unexpected public NPZ members")
        result = []
        for kind, shape in (("x", (n, width)), ("w", (32, width))):
            key = f"{panel}_{kind}"
            array = archive[key]
            pin = capture["panels"][panel]["operands"][key]
            if (array.shape != shape or array.dtype != np.dtype("<f4")
                    or list(shape) != pin["shape"] or array_hash(array) != pin["f32le_sha256"]
                    or not np.isfinite(array).all()):
                raise ValueError(f"public operand did not match the pin: {key}")
            result.append(array)
    return result


def setup(arrays, device):
    x, weights = (torch.tensor(array, device=device, dtype=torch.float64) for array in arrays)
    scale = weights.abs().amax(dim=1, keepdim=True) / rounding.LEVELS
    weights /= torch.where(scale == 0, 1, scale)
    ridge = DAMPING * float(x.square().sum()) / x.shape[1]
    if not (math.isfinite(ridge) and ridge > 0):
        raise ValueError("invalid ridge")
    return x, tuple(weights.split(16)), ridge


def tie_fixture(device):
    # The first residual is nonzero and the rank-one second-column correction
    # is exactly 3/4 or -3/4. Later columns exercise unshifted ties and clipping.
    values = [
        [1.5, 1.25, 3, 0.5, 1.5, -2.5, -3.75],
        [-1.5, -1.25, -3, -0.5, -1.5, 2.5, 3.75],
        [0.5, 0.75, 3, -2.5, 2.5, -3, 1],
        [-0.5, -0.75, -3, 2.5, -2.5, 3, -1],
        [1.5, math.nextafter(1.25, math.inf), 3, 0, -3.5, 3.5, 0.5],
        [1.5, math.nextafter(1.25, -math.inf), -3, 0, 3.5, -3.5, -0.5],
    ]
    # The reversed factor's second-column diagonal is sqrt(1 + 3) = 2.
    fixture = [(6, 0, 0), (1, 1, 1)] + [(0, 0, 0)] * 5
    columns = [[Fraction(value) for value in col] for col in fixture]
    exact = [rational.sample_path(columns, [Fraction(value) for value in row], Fraction(1))
             for row in values]
    exact_codes = np.array([q for q, _ in exact], dtype=np.int8)
    exact_centers = np.array([[float(center) for center in centers] for _, centers in exact])
    if exact_codes[:, 1].tolist() != [0, 0, 2, -2, 1, 0]:
        raise AssertionError("tie fixture lost its corrected-center cases")
    x = torch.tensor(np.array(columns, dtype=np.float64).T.copy(), device=device)
    weights = torch.tensor(values, dtype=torch.float64, device=device)
    other_weights = weights.roll(1, dims=0)
    factor = replay.sample_factor(x, 1.0, BLOCK)
    dense = replay.dense_factor(x, 1.0)
    expected = (array_hash(exact_codes), array_hash(np.roll(exact_codes, 1, axis=0)))
    for index, bank in enumerate((weights, other_weights)):
        centers_ref = np.roll(exact_centers, index, axis=0)
        for name, output in (
            ("sample", replay.sample_round(x, bank, factor, audit=True)),
            ("dense", replay.dense_round(bank, dense, BLOCK, audit=True)),
        ):
            result, centers = output
            expect_codes(result, expected[index], f"{name} exact tie bank {index}")
            if not np.array_equal(centers.cpu().numpy(), centers_ref):
                raise AssertionError(f"{name} conditional centers differ from exact dyadic fixture")
    count = sum(abs(center - round(center)) == Fraction(1, 2) for _, centers in exact for center in centers)
    evidence = {"code_hashes": list(expected), "exact_half_integers_per_bank": count,
                "second_column_codes": exact_codes[:, 1].tolist(), "code_count_per_bank": exact_codes.size}
    return x, (weights, other_weights), factor, expected, evidence


def independent_sites(x, w, ridge, truth, centers, margin, label):
    """Solve selected fresh suffix systems with NumPy using a frozen true prefix."""
    x, w, truth, centers = (value.numpy() for value in (x, w, truth, centers))
    width = x.shape[1]
    columns = sorted({0, 1, width // 2, width - 1, int(margin.argmin()) % width})
    maximum = 0.0
    for j in columns:
        reference = w[:, j].copy()
        if j:
            prefix_residual = (truth[:, :j] - w[:, :j]) @ x[:, :j].T
            suffix = x[:, j:]
            system = suffix @ suffix.T
            system.flat[::len(x) + 1] += ridge
            reference -= prefix_residual @ np.linalg.solve(system, suffix[:, 0])
        codes = np.rint(reference).clip(-3, 3).astype(np.int8)
        difference = float(np.abs(reference - centers[:, j]).max())
        if not np.array_equal(codes, truth[:, j]) or difference > CENTER_TOL:
            raise AssertionError(f"{label}: independent suffix solve disagreed at column {j}")
        maximum = max(difference, maximum)
    return {"columns": columns, "independent_codes": len(columns) * len(w), "max_abs_center_error": maximum}


def cpu_gate(args):
    capture = json.loads(args.capture.read_text())
    if capture != json.loads(args.repeat_capture.read_text()):
        raise ValueError("fresh public reconstruction differed")
    ties = tie_fixture(torch.device("cpu"))[-1]
    panels = {}
    for panel in PANELS:
        mark(f"cpu_start {panel}")
        arrays = public_inputs(args.trace, capture, panel)
        x, banks, ridge = setup(arrays, torch.device("cpu"))
        dense = replay.dense_factor(x, ridge)
        sample = replay.sample_factor(x, ridge, BLOCK)
        bank_results = []
        for bank, weights in enumerate(banks):
            label = f"{panel} bank {bank}"
            truth, centers = replay.dense_round(weights, dense, BLOCK, audit=True)
            result, sample_centers = replay.sample_round(x, weights, sample, audit=True)
            expected = codes_hash(truth)
            expect_codes(rounding.dense_suffix(x, weights, ridge, weights[:, :0]), expected, f"{label} unblocked")
            expect_codes(result, expected, f"{label} sample")
            margin = rounding.margin_to_cell(centers, truth)
            minimum_margin = float(margin.min())
            center_gap = float((sample_centers - centers).abs().max())
            if (not math.isfinite(center_gap) or minimum_margin <= CENTER_TOL or center_gap > CENTER_TOL):
                raise AssertionError(f"{label}: public FP64 center gate failed")
            bank_results.append({
                "code_count": truth.numel(), "codes_sha256": expected, "min_cell_margin": minimum_margin,
                "sample_max_abs_center_error": center_gap,
                **independent_sites(x, weights, ridge, truth, centers, margin, label),
            })
        if bank_results[0]["codes_sha256"] == bank_results[1]["codes_sha256"]:
            raise AssertionError(f"public banks must have distinct codes: {panel}")
        panels[panel] = {"ridge": ridge, "banks": bank_results}
        mark(f"cpu_checked {panel}")
    return {"kind": "cpu_gate", "capture_sha256": file_hash(args.capture), "trace_sha256": file_hash(args.trace),
            "operator_sha256": {module.__name__: expected for module, expected in SOURCE_HASHES.items()},
            "block": BLOCK, "damping_fraction": DAMPING, "threads": torch.get_num_threads(),
            "torch": torch.__version__, "ties": ties, "panels": panels}


def cuda_setup(arrays, device):
    result, normalize_ms = rounding.timed(lambda: setup(arrays, device), device)
    x, banks, ridge = result
    mark("cuda_factor_begin")
    factor, factor_ms = rounding.timed(lambda: replay.sample_factor(x, ridge, BLOCK), device)
    mark("cuda_factor_ready")
    return x, banks, ridge, factor, normalize_ms, factor_ms


def graph_rounds(x, banks, factor, expected, pair_count, first_arm):
    device = x.device
    workspace_start = perf_counter()
    side = torch.cuda.Stream(device=device)
    active = torch.empty_like(banks[0])
    begin_event, end_event = (torch.cuda.Event(enable_timing=True) for _ in range(2))
    torch.cuda.synchronize(device)
    with torch.cuda.stream(side):
        begin_event.record()
        end_event.record()
    end_event.synchronize()
    workspace_ms = 1000 * (perf_counter() - workspace_start)

    def eager():
        return replay.sample_round(x, active, factor)

    def graph_replay():
        graph.replay()
        return graph_output

    def trial(operation, bank, label):
        with torch.cuda.stream(side):
            start = perf_counter()
            begin_event.record()
            active.copy_(banks[bank])
            codes = operation()
            end_event.record()
            submitted = perf_counter()
        end_event.synchronize()
        ended = perf_counter()
        return {
            "wall_ms": 1000 * (ended - start), "enqueue_ms": 1000 * (submitted - start),
            "stream_ms": begin_event.elapsed_time(end_event),
            "codes_sha256": expect_codes(codes, expected[bank], label),
        }

    ops = {"eager": eager, "graph": graph_replay}
    order = ARMS if first_arm == "eager" else ARMS[::-1]
    warmups, first, capture_ms = {}, {}, None
    for arm in order:
        mark(f"warmup_begin {arm}")
        warmups[arm] = [trial(eager, 0, f"{arm} warmup {i}") for i in range(WARMUPS)]
        if arm == "graph":
            mark("direct_capture_begin")
            reserved_before = torch.cuda.memory_reserved(device)
            start = perf_counter()
            graph = torch.cuda.CUDAGraph()
            with torch.cuda.stream(side):
                graph.capture_begin(capture_error_mode="global")
                mark("direct_capture_entered")
                graph_output = eager()
                mark("direct_capture_recorded")
                graph.capture_end()
            torch.cuda.synchronize(device)
            capture_ms = 1000 * (perf_counter() - start)
            capture_reserved_delta = torch.cuda.memory_reserved(device) - reserved_before
            mark("direct_capture_ready")
        first[arm] = trial(ops[arm], 0, f"{arm} first return")
        mark(f"first_return_checked {arm}")

    pairs = []
    for index in range(pair_count):
        bank = index // 2 % len(banks)
        pair_order = order if index % 2 == 0 else order[::-1]
        observations = {arm: trial(ops[arm], bank, f"{arm} pair {index}, bank {bank}") for arm in pair_order}
        pairs.append({"pair": index, "bank": bank, "order": list(pair_order), **observations})
    return {"warmups": warmups, "first": first, "capture_ms": capture_ms, "pairs": pairs,
            "common_workspace_ms": workspace_ms, "capture_reserved_delta_bytes": capture_reserved_delta,
            "common_active_weight_bytes": active.numel() * active.element_size()}


def summary(rounds, setup_ms):
    pairs = rounds["pairs"]
    stats = {}
    for arm in ARMS:
        warmups = sum(w["wall_ms"] for w in rounds["warmups"][arm])
        arm_setup = setup_ms + rounds["common_workspace_ms"] + warmups
        if arm == "graph":
            arm_setup += rounds["capture_ms"]
        distances = sorted(row[arm]["wall_ms"] for row in pairs)
        stats[arm] = {
            "resident_wall_p50_ms": median(distances),
            "resident_wall_p95_nearest_rank_ms": distances[math.ceil(0.95 * len(distances)) - 1],
            "enqueue_p50_ms": median(row[arm]["enqueue_ms"] for row in pairs),
            "stream_p50_ms": median(row[arm]["stream_ms"] for row in pairs),
            "first_result_charged_ms": arm_setup + rounds["first"][arm]["wall_ms"],
            "all_returns_charged_ms": arm_setup + rounds["first"][arm]["wall_ms"] + sum(distances),
        }
    stats["paired_wall_fraction_removed_p50"] = median(
        (row["eager"]["wall_ms"] - row["graph"]["wall_ms"]) / row["eager"]["wall_ms"] for row in pairs
    )
    gap = stats["eager"]["first_result_charged_ms"] - stats["graph"]["first_result_charged_ms"]
    cumulative_gaps = [gap]
    for row in pairs:
        gap += row["eager"]["wall_ms"] - row["graph"]["wall_ms"]
        cumulative_gaps.append(gap)
    stats["first_charged_graph_win_at_returns"] = next(
        (returns for returns, delta in enumerate(cumulative_gaps, start=1) if delta > 0), None
    )
    return stats


def cuda_run(args):
    device = torch.device("cuda:0")
    torch.cuda.set_device(device)
    if args.mode == "probe":
        x, banks, factor, expected, ties = tie_fixture(device)
        rounds = graph_rounds(x, banks, factor, expected, 4, "eager")
        mark("cuda_tie_probe_pass")
        return {"kind": "cuda_probe", "ties": ties, "rounds": rounds}
    probe = json.loads(args.probe.read_text())
    cpu = json.loads(args.cpu_gate.read_text())
    if (probe.get("kind") != "cuda_probe" or probe["ties"] != cpu["ties"]
            or len(probe["rounds"]["pairs"]) != 4 or cpu.get("kind") != "cpu_gate"
            or file_hash(args.capture) != cpu["capture_sha256"] or file_hash(args.trace) != cpu["trace_sha256"]):
        raise ValueError("pinned CPU gate and device probe are required")
    arrays = public_inputs(args.trace, json.loads(args.capture.read_text()), args.panel)
    x, banks, ridge, factor, placement_ms, setup_ms = cuda_setup(arrays, device)
    panel_pin = cpu["panels"][args.panel]
    if not math.isclose(ridge, panel_pin["ridge"], rel_tol=1e-13, abs_tol=0):
        raise AssertionError("public CUDA ridge differs from CPU")
    expected = tuple(bank["codes_sha256"] for bank in panel_pin["banks"])
    rounds = graph_rounds(x, banks, factor, expected, PAIRS, "graph" if args.panel == "p1" else "eager")
    mark(f"cuda_panel_pass {args.panel}")
    return {
        "kind": "cuda_comparison", "panel": args.panel, "device": torch.cuda.get_device_name(device),
        "torch": torch.__version__, "cuda": torch.version.cuda,
        "cpu_gate_sha256": file_hash(args.cpu_gate), "probe_sha256": file_hash(args.probe),
        "ridge": ridge, "common_placement_normalization_ms": placement_ms, "common_factor_ms": setup_ms,
        "factor_bytes": factor.numel() * factor.element_size(), "rounds": rounds,
        "summary": summary(rounds, placement_ms + setup_ms),
    }


@torch.inference_mode()
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    cpu = modes.add_parser("cpu")
    cuda = modes.add_parser("cuda")
    modes.add_parser("probe")
    for subparser in (cpu, cuda):
        subparser.add_argument("--trace", type=Path, required=True)
        subparser.add_argument("--capture", type=Path, required=True)
    cpu.add_argument("--repeat-capture", type=Path, required=True)
    cuda.add_argument("--cpu-gate", type=Path, required=True)
    cuda.add_argument("--probe", type=Path, required=True)
    cuda.add_argument("--panel", choices=tuple(PANELS), required=True)
    args = parser.parse_args()
    for module, expected in SOURCE_HASHES.items():
        if file_hash(Path(module.__file__)) != expected:
            raise ValueError(f"public source digest changed: {module.__name__}")
    torch.set_num_threads(1)
    report = cpu_gate(args) if args.mode == "cpu" else cuda_run(args)
    print(json.dumps(report, indent=2, sort_keys=True, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
