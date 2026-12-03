#!/usr/bin/env python3
"""Replay the original sample and blocked feature recurrences in CUDA graphs."""

import argparse
import json
import math
from pathlib import Path
from time import perf_counter

import torch

import round_graph as pinned
from receipts import ARMS, PAIRS, PROBE_PAIRS, WARMUPS, carry_fixture, read, schedule, verify_probe


def elapsed(start):
    return 1000 * (perf_counter() - start)


def bytes_of(tensor):
    return tensor.numel() * tensor.element_size()


def factor_for(arm, x, ridge):
    if arm == "sample":
        return pinned.replay.sample_factor(x, ridge, pinned.BLOCK)
    return pinned.replay.dense_factor(x, ridge)


def round_for(arm, x, weights, factor, audit=False):
    if arm == "sample":
        return pinned.replay.sample_round(x, weights, factor, audit=audit)
    return pinned.replay.dense_round(weights, factor, pinned.BLOCK, audit=audit)


def fixture():
    cpu = torch.device("cpu")
    x, banks, factor, base_codes, ties = pinned.tie_fixture(cpu)
    # Leading zero columns cannot contribute any prefix residual or suffix energy.
    # Put the nonzero residual at column 127 and its corrected tie at column 128.
    leading = pinned.BLOCK - 1
    padded_x = torch.nn.functional.pad(x, (leading, 0))
    padded_banks = tuple(torch.nn.functional.pad(bank, (leading, 0)) for bank in banks)
    exact_codes, exact_centers = [], []
    for index, bank in enumerate(banks):
        codes, centers = round_for("sample", x, bank, factor, audit=True)
        pinned.expect_codes(codes, base_codes[index], f"rational tie bank {index}")
        exact_codes.append(pinned.codes_hash(torch.nn.functional.pad(codes, (leading, 0))))
        exact_centers.append(torch.nn.functional.pad(centers, (leading, 0)))
    evidence = carry_fixture(ties)
    if exact_codes != evidence["codes_sha256"]:
        raise AssertionError("padded rational code pin changed")
    for arm in ARMS:
        padded_factor = factor_for(arm, padded_x, 1.0)
        for index, bank in enumerate(padded_banks):
            codes, centers = round_for(arm, padded_x, bank, padded_factor, audit=True)
            pinned.expect_codes(codes, exact_codes[index], f"CPU {arm} carry bank {index}")
            if not torch.equal(centers, exact_centers[index]):
                raise AssertionError(f"CPU {arm} did not preserve exact dyadic carry centers")
    return padded_x, padded_banks, evidence


def source_pins():
    for module, expected in pinned.SOURCE_HASHES.items():
        if pinned.file_hash(Path(module.__file__)) != expected:
            raise ValueError(f"public operator source changed: {module.__name__}")
    return {module.__name__: expected for module, expected in pinned.SOURCE_HASHES.items()}


def cpu_check(args):
    cpu = read(args.cpu_gate)
    capture = read(args.capture)
    if (cpu["kind"] != "cpu_gate" or cpu["operator_sha256"] != source_pins()
            or cpu["block"] != pinned.BLOCK or cpu["damping_fraction"] != pinned.DAMPING
            or cpu["capture_sha256"] != pinned.file_hash(args.capture)
            or cpu["trace_sha256"] != pinned.file_hash(args.trace)):
        raise ValueError("public CPU gate, source or operand pin changed")
    for panel in pinned.PANELS:
        pinned.public_inputs(args.trace, capture, panel)
    x, banks, evidence = fixture()
    if evidence["base_ties"] != cpu["ties"]:
        raise ValueError("CPU gate and shipped rational tie fixture differ")
    return {"kind": "feature_comparison_cpu", "cpu_gate_sha256": pinned.file_hash(args.cpu_gate),
            "trace_sha256": cpu["trace_sha256"], "capture_sha256": cpu["capture_sha256"],
            "operators": cpu["operator_sha256"], "carry_probe": evidence,
            "probe_shape": [*x.shape, len(banks[0])], "torch": torch.__version__}


def initialize(device):
    start = perf_counter()
    torch.cuda.set_device(device)
    torch.cuda.synchronize(device)
    return elapsed(start)


def run_rounds(x, banks, ridge, expected, first_arm, pair_count):
    device = x.device
    start = perf_counter()
    side = torch.cuda.Stream(device=device)
    active = torch.empty_like(banks[0])
    host = torch.empty(active.shape, dtype=torch.int8, device="cpu", pin_memory=True)
    begin, code_ready, returned = (torch.cuda.Event(enable_timing=True) for _ in range(3))
    with torch.cuda.stream(side):
        begin.record()
        code_ready.record()
        returned.record()
    torch.cuda.synchronize(device)
    workspace_ms = elapsed(start)

    def trial(operation, bank, label):
        with torch.cuda.stream(side):
            start = perf_counter()
            begin.record()
            active.copy_(banks[bank])
            codes = operation()
            code_ready.record()
            host.copy_(codes, non_blocking=True)
            returned.record()
            enqueue_ms = elapsed(start)
        returned.synchronize()
        wall_ms = elapsed(start)
        return {"wall_ms": wall_ms, "enqueue_ms": enqueue_ms,
                "code_stream_ms": begin.elapsed_time(code_ready),
                "return_stream_ms": begin.elapsed_time(returned),
                "codes_sha256": pinned.expect_codes(host, expected[bank], label)}

    first, setups, factors, graphs, graph_outputs = {}, {}, {}, {}, {}
    order = schedule(first_arm, 0)[1]

    def graph_return(arm):
        graphs[arm].replay()
        return graph_outputs[arm]

    for arm in order:
        pinned.mark(f"factor_begin {arm}")
        live_before = torch.cuda.memory_allocated(device)
        torch.cuda.reset_peak_memory_stats(device)
        factors[arm], factor_ms = pinned.rounding.timed(lambda: factor_for(arm, x, ridge), device)
        factor_peak = torch.cuda.max_memory_allocated(device) - live_before
        pinned.mark(f"factor_ready {arm}")

        def eager():
            return round_for(arm, x, active, factors[arm])

        pinned.mark(f"warmup_begin {arm}")
        warmups = [trial(eager, 0, f"{arm} warmup {i}") for i in range(WARMUPS)]
        pinned.mark(f"capture_begin {arm}")
        reserved_before = torch.cuda.memory_reserved(device)
        live_before = torch.cuda.memory_allocated(device)
        start = perf_counter()
        graph = torch.cuda.CUDAGraph()
        with torch.cuda.stream(side):
            graph.capture_begin(capture_error_mode="global")
            pinned.mark(f"capture_entered {arm}")
            graph_outputs[arm] = eager()
            pinned.mark(f"capture_recorded {arm}")
            graph.capture_end()
        torch.cuda.synchronize(device)
        capture_ms = elapsed(start)
        graphs[arm] = graph
        setups[arm] = {
            "factor_ms": factor_ms, "factor_bytes": bytes_of(factors[arm]),
            "factor_peak_allocated_above_live_bytes": factor_peak,
            "recurrence_calibration_bytes": bytes_of(x) if arm == "sample" else 0,
            "warmups": warmups, "capture_ms": capture_ms,
            "capture_reserved_delta_bytes": torch.cuda.memory_reserved(device) - reserved_before,
            "capture_allocated_delta_bytes": torch.cuda.memory_allocated(device) - live_before,
            "graph_output_bytes": bytes_of(graph_outputs[arm]),
        }
        pinned.mark(f"capture_ready {arm}")
        first[arm] = trial(lambda: graph_return(arm), 0, f"{arm} first return")
        pinned.mark(f"first_return_checked {arm}")

    pairs = []
    for index in range(pair_count):
        bank, pair_order = schedule(first_arm, index)
        pair = {"pair": index, "bank": bank, "order": pair_order}
        for arm in pair_order:
            pair[arm] = trial(lambda: graph_return(arm), bank, f"{arm} pair {index} bank {bank}")
        pairs.append(pair)
    return {"workspace_ms": workspace_ms, "setups": setups, "first": first, "pairs": pairs,
            "state_bytes": {"resident_calibration": bytes_of(x), "resident_banks": sum(map(bytes_of, banks)),
                            "active_bank": bytes_of(active), "pinned_host_return": bytes_of(host)}}


def cuda_run(args):
    device = torch.device("cuda:0")
    if args.mode == "probe":
        x, banks, evidence = fixture()
        expected = evidence["codes_sha256"]
        initialize(device)
        x, banks = x.to(device), tuple(bank.to(device) for bank in banks)
        rounds = run_rounds(x, banks, 1.0, expected, "feature", PROBE_PAIRS)
        pinned.mark("cross_block_tie_probe_pass")
        return {"kind": "feature_comparison_probe", "carry_probe": evidence, "rounds": rounds,
                "device": torch.cuda.get_device_name(device), "torch": torch.__version__, "cuda": torch.version.cuda}

    cpu = read(args.cpu_gate)
    preflight = read(args.preflight)
    probe = read(args.probe)
    verify_probe(probe, preflight, cpu)
    if (preflight["kind"] != "feature_comparison_cpu"
            or preflight["cpu_gate_sha256"] != pinned.file_hash(args.cpu_gate)
            or preflight["capture_sha256"] != pinned.file_hash(args.capture)
            or preflight["trace_sha256"] != pinned.file_hash(args.trace)):
        raise ValueError("device run requires the pinned public CPU preflight")
    arrays = pinned.public_inputs(args.trace, read(args.capture), args.panel)
    pinned.mark(f"worker_begin {args.panel} {args.first}")
    init_ms = initialize(device)
    (x, banks, ridge), placement_ms = pinned.rounding.timed(lambda: pinned.setup(arrays, device), device)
    panel_pin = cpu["panels"][args.panel]
    if not math.isclose(ridge, panel_pin["ridge"], rel_tol=1e-13, abs_tol=0):
        raise AssertionError("public CUDA ridge differs from CPU")
    expected = tuple(bank["codes_sha256"] for bank in panel_pin["banks"])
    rounds = run_rounds(x, banks, ridge, expected, args.first, PAIRS)
    pinned.mark(f"worker_pass {args.panel} {args.first}")
    return {"kind": "feature_comparison_panel", "panel": args.panel, "first_arm": args.first,
            "device": torch.cuda.get_device_name(device), "torch": torch.__version__, "cuda": torch.version.cuda,
            "preflight_sha256": pinned.file_hash(args.preflight), "probe_sha256": pinned.file_hash(args.probe),
            "ridge": ridge, "cuda_init_ms": init_ms, "placement_normalization_ms": placement_ms,
            "rounds": rounds}


@torch.inference_mode()
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    cpu = modes.add_parser("cpu")
    modes.add_parser("probe")
    cuda = modes.add_parser("cuda")
    for mode in (cpu, cuda):
        for name in ("trace", "capture", "cpu-gate"):
            mode.add_argument(f"--{name}", type=Path, required=True)
    cuda.add_argument("--panel", choices=tuple(pinned.PANELS), required=True)
    cuda.add_argument("--first", choices=ARMS, required=True)
    for name in ("preflight", "probe"):
        cuda.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    torch.set_num_threads(1)
    source_pins()
    report = cpu_check(args) if args.mode == "cpu" else cuda_run(args)
    print(json.dumps(report, sort_keys=True, indent=2, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
