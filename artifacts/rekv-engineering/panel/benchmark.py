"""Time complete resident decoder attention on a pinned natural panel."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys
from time import perf_counter_ns

import numpy as np
import torch
from torch.nn.attention import SDPBackend, sdpa_kernel
import triton

from cases import cases

HERE = Path(__file__).resolve().parent
ARTIFACTS = HERE.parents[1]
for path in (
    HERE.parent / "controls", HERE.parent / "device", HERE.parent / "arithmetic",
    HERE.parent / "cache", HERE.parent / "bounds",
    ARTIFACTS / "rekv-solve/spark/integer", ARTIFACTS / "rekv-solve/spark",
    ARTIFACTS.parent / "scripts",
):
    sys.path.insert(0, str(path))

from append_row import make_append
from conditional_graph import ConditionalGraph
from dense_triton import make_dense
from fixed_reader import FixedReader
import integer_oracle as oracle
from packed_exact import bf16_words, make_controls
from panel_oracle import audit
from parallel_reader import ParallelReader
from slope_scaled import add_slope_fields


def graphs(calls, conditional):
    stream = torch.cuda.Stream()
    captured = {}
    for name, call in calls.items():
        if name in conditional:
            graph = conditional[name]
            captured[name] = graph, graph.reader.out
            continue
        call()
        torch.cuda.synchronize()
        graph = torch.cuda.CUDAGraph()
        with torch.cuda.graph(graph, stream=stream):
            output = call()
        captured[name] = graph, output
    return captured


def collect(captured, repeats, warmup, scrub=None):
    start = torch.cuda.Event(enable_timing=True)
    stop = torch.cuda.Event(enable_timing=True)
    names = list(captured)
    elapsed = {name: {"event_us": [], "wall_us": []} for name in names}
    schedule = []
    for repeat in range(-warmup, repeats):
        first = repeat % len(names)
        order = names[first:] + names[:first]
        if (repeat // len(names)) % 2:
            order.reverse()
        if repeat >= 0:
            schedule.append(order)
        for name in order:
            if scrub is not None:
                scrub.add_(1)
            else:
                captured[name][0].replay()
            torch.cuda.current_stream().synchronize()
            begin = perf_counter_ns()
            start.record()
            captured[name][0].replay()
            stop.record()
            stop.synchronize()
            end = perf_counter_ns()
            if repeat >= 0:
                elapsed[name]["event_us"].append(1000 * start.elapsed_time(stop))
                elapsed[name]["wall_us"].append((end - begin) / 1000)
    return elapsed, schedule


def observe(captured):
    result = {}
    for name, (graph, output) in captured.items():
        graph.replay()
        result[name] = bf16_words(output)
    return result


def telemetry(reader):
    pressure = reader.pressure.cpu().numpy()
    compact = reader.compact_pressure.cpu().numpy()
    initial = reader.initial_pressure.cpu().numpy()
    return {
        "pressure": [float(x) if np.isfinite(x) else None for x in pressure],
        "compact_pressure": [float(x) if np.isfinite(x) else None for x in compact],
        "initial_pressure": [float(x) if np.isfinite(x) else None for x in initial],
        "fallback_heads": int(np.count_nonzero(~((0 <= compact) & (compact <= oracle.PASS)))),
        "selected_tiles": [int(p) for p in reader.selected.tolist() if p >= 0],
        "checks": int(reader.checks.item()),
    }


def metadata_before_append(capture):
    k, v = capture.k.copy(), capture.v.copy()
    k[-1] = v[-1] = 0
    return oracle.Capture(capture.path, bits=10,
                          panel=(capture.q, k, v, capture.sealed, capture.digest))


def prepare_append(before, reader, current):
    reader.k[-1].zero_()
    reader.v[-1].zero_()
    reader.geometry[:before.metadata.shape[0]].copy_(torch.from_numpy(before.metadata))
    reader.scales.copy_(torch.tensor((before.uscale, before.vscale, before.tol), dtype=torch.float32))
    return make_append(reader, current)


def ordered(read, before):
    if before is None:
        return read
    def step():
        before()
        return read()
    return step


def prepare_capture(case, args):
    capture = oracle.Capture(case.source, bits=10, panel=case.operands())
    return add_slope_fields(capture) if args.tight else capture


def dense_completion(capture, reader, out, pressure, args, *, force=False):
    if args.natural_lib:
        from natural import make_natural

        return make_natural(reader.q, reader.k, reader.v, out, pressure, library=args.natural_lib,
                            key_bound=float(capture.metadata[1].max()), force=force)
    return make_dense(reader.q, reader.k, reader.v, out, pressure, force=force)


def make_reader(capture, args, *, schedule=None, ordering="initial"):
    schedule = args.schedule if schedule is None else schedule
    kwargs = dict(budget=args.budget, fallback=args.natural_lib is None, ordering=ordering)
    if args.tight or args.reciprocal:
        from packed_variants import PackedVariantReader, PackedVariantSequentialReader

        kwargs.update(reciprocal=args.reciprocal, slope=args.tight, wider=args.tight)
        if schedule == "sequential":
            reader = PackedVariantSequentialReader(capture, **kwargs)
        else:
            reader = PackedVariantReader(capture, schedule=schedule, **kwargs)
    elif schedule == "sequential":
        reader = FixedReader(capture, **kwargs)
    else:
        reader = ParallelReader(capture, schedule=schedule, **kwargs)
    if args.natural_lib:
        reader.fallback = dense_completion(capture, reader, reader.out, reader.pressure, args)
    return reader


def run(case, args):
    capture = prepare_capture(case, args)
    reader = make_reader(capture, args)
    readers = {"fixed": reader}
    if args.live:
        if args.schedule != "sequential":
            readers["sequential"] = make_reader(capture, args, schedule="sequential")
        readers["refresh"] = make_reader(capture, args, schedule="sequential", ordering="refresh")
    controls = make_controls(case.q, case.k, case.v, capture.end,
                             dense_tensors=(reader.q, reader.k, reader.v),
                             packed_bits=args.packed_bits, tile_rows=args.control_tile,
                             raw_tile_rows=args.raw_tile)
    verified = controls.verify_words()
    before_append = metadata_before_append(capture) if args.append else None
    calls, conditional = {}, {}
    for name, arm in readers.items():
        append = prepare_append(before_append, arm, controls.current) if args.append else None
        calls[name] = ordered(arm.launch, append)
        if args.conditional_lib and not isinstance(arm, ParallelReader):
            conditional[name] = ConditionalGraph(arm, args.conditional_lib, before=append)
    calls.update(controls.calls(include_append=args.append))

    dense_out = torch.empty_like(reader.q)
    dense_pressure = torch.empty_like(reader.pressure)
    dense_kernel = dense_completion(capture, reader, dense_out, dense_pressure, args, force=True)

    def checked_dense():
        dense_kernel()
        return dense_out

    calls["checked_dense"] = ordered(checked_dense, controls.append if args.append else None)
    captured = graphs(calls, conditional)
    before = observe(captured)
    for name, words in verified.items():
        if not np.array_equal(words, before[name]):
            raise ArithmeticError(f"{name} output changed under graph capture")
    traces = {name: telemetry(arm) for name, arm in readers.items()}
    if not np.any(case.v & 0x7fff) and any(np.any(x & 0x7fff) for x in before.values()):
        raise ArithmeticError(f"{case.provenance()}: nonzero output on an all-zero cache")
    check = audit(capture)
    errors = check({name: oracle.common.widen(words) for name, words in before.items()})
    for name, pressure in [(name, trace["pressure"]) for name, trace in traces.items()] + [
        ("checked_dense", dense_pressure.tolist()),
    ]:
        if (any(p is None or not 0 <= p <= oracle.PASS for p in pressure)
                or not np.all(errors[name] <= pressure)):
            raise ArithmeticError(f"{case.provenance()}: {name} failed independent directed audit")
    if any(not np.all(np.isfinite(value)) or not np.all(value <= .05) for value in errors.values()):
        raise ArithmeticError(f"{case.provenance()}: a control failed independent directed audit")

    warm, schedule = collect(captured, args.repeats, args.warmup)
    latency = {"warm": warm}
    if args.scrub_mib:
        elements = (args.scrub_mib * 2**20) // 4
        scrub = torch.zeros(elements, dtype=torch.int32, device=reader.q.device)
        latency["after_scrub"], _ = collect(captured, args.repeats, args.warmup, scrub)
    after = observe(captured)
    if any(not np.array_equal(words, after[name]) for name, words in before.items()):
        raise ArithmeticError(f"{case.provenance()}: output varied across timing")
    if traces != {name: telemetry(arm) for name, arm in readers.items()}:
        raise ArithmeticError(f"{case.provenance()}: path varied across timing")
    for graph in conditional.values():
        graph.close()
    return {
        **case.provenance(),
        "directory_kv_bytes": capture.ledger(),
        "controls_ledger": controls.ledger(),
        **traces,
        "directed_normalized_error": {key: value.tolist() for key, value in errors.items()},
        "output_sha256_le_u16": {key: sha256(value.astype("<u2").tobytes()).hexdigest()
                                 for key, value in before.items()},
        "latency": latency,
        "arm_order": schedule,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--budget", type=int, default=4)
    parser.add_argument("--schedule", choices=("sequential", "parallel", "one_then_parallel"),
                        default="sequential")
    parser.add_argument("--tight", action="store_true", help="use slope scaling and the wider logit envelope")
    parser.add_argument("--reciprocal", action="store_true", help="use one projected reciprocal per head")
    parser.add_argument("--packed-bits", type=int, choices=(3, 4), default=3)
    parser.add_argument("--control-tile", type=int, choices=(64, 128, 256), default=64)
    parser.add_argument("--raw-tile", type=int, choices=(64, 128, 256), default=128)
    parser.add_argument("--conditional-lib", type=Path)
    parser.add_argument("--natural-lib", type=Path, help="checked scalar CUDA dense completion and broad fallback")
    parser.add_argument("--live", action="store_true", help="time matched per-repair score refresh")
    parser.add_argument("--repeats", type=int, default=48)
    parser.add_argument("--warmup", type=int, default=12)
    parser.add_argument("--scrub-mib", type=int, default=64)
    parser.add_argument("--append", action="store_true", help="charge the staged row write and guard metadata")
    parser.add_argument("--offsets", type=int, nargs="+")
    parser.add_argument("--start", type=int, default=0, help="skip earlier cases for development")
    parser.add_argument("--limit", type=int, help="stop after this many cases for development")
    args = parser.parse_args()
    if min(args.repeats, args.warmup) < 1 or min(args.budget, args.scrub_mib, args.start) < 0:
        parser.error("invalid repetition, restore budget or scrub")
    device = torch.cuda.get_device_properties(torch.cuda.current_device())
    print(json.dumps({
        "run": {
            "manifest_sha256": args.manifest, "restoration_budget": args.budget,
            "fixed_schedule": args.schedule,
            "slope_and_wider_guard": args.tight, "projected_reciprocal": args.reciprocal,
            "packed_exact_exponent_bits": args.packed_bits, "control_tile_rows": args.control_tile,
            "raw_tile_rows": args.raw_tile, "conditional_graph": bool(args.conditional_lib),
            "checked_scalar_cuda_fallback": bool(args.natural_lib),
            "live_score_refresh": args.live,
            "repeats": args.repeats, "warmup": args.warmup,
            "cache_scrub_mib": args.scrub_mib, "append_last_bf16_pair": args.append,
            "offsets": args.offsets, "case_start": args.start, "case_limit": args.limit,
            "torch": torch.__version__,
            "cuda": torch.version.cuda,
            "triton": triton.__version__, "device": device.name, "sm_count": device.multi_processor_count,
            "compute_capability": [device.major, device.minor],
        }
    }), flush=True)
    with torch.inference_mode(), sdpa_kernel(SDPBackend.FLASH_ATTENTION):
        for index, case in enumerate(cases(args.capture, args.manifest, args.offsets)):
            if index < args.start:
                continue
            if args.limit is not None and index >= args.start + args.limit:
                break
            print(json.dumps(run(case, args), allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
