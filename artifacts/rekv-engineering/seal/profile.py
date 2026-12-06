"""Time CPU construction of a single 128-row seal, before any device upload."""

import argparse
import json
import platform
from pathlib import Path
import sys
from time import perf_counter_ns

import numpy as np

from native import NativeSealer
from replay import HERE, MANIFEST, cases, oracle
from seal import MODES, merge_scales, seal_tiles


def timings(calls, count):
    names = list(calls)
    samples = {name: [] for name in names}
    for call in calls.values():
        call()
    for iteration in range(count):
        shift = iteration % len(names)
        order = names[shift:] + names[:shift]
        if (iteration // len(names)) % 2:
            order.reverse()
        for name in order:
            start = perf_counter_ns()
            calls[name]()
            samples[name].append((perf_counter_ns() - start) / 1_000.)
    return samples


def run(case, repeats, native, native_slope=None, add_slope_fields=None):
    end = case.sealed // 128 * 128
    result = []
    for start in (0, (end // 256) * 128, end - 128):
        stop = start + 128
        k, v = case.k[start:stop], case.v[start:stop]
        pair = k[None, ...], v[None, ...]
        original_input = case.q, k, v, 128, case.digest
        def reference():
            return oracle.Capture(case.source, 10, original_input)

        arms = {"gram_four": reference}
        if native_slope is None:
            arms.update({mode: lambda mode=mode: merge_scales(seal_tiles(*pair, mode)) for mode in MODES})
        else:
            arms["gram_four_slope"] = lambda: add_slope_fields(reference())
        if native is not None:
            arms["native_four"] = lambda: merge_scales(native(*pair))
        if native_slope is not None:
            arms["native_four_slope"] = lambda: merge_scales(native_slope(*pair))
        result.append({"tile": start // 128, "cpu_us": timings(arms, repeats)})
    return {**case.provenance(), "samples": result}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path)
    parser.add_argument("--repeats", type=int, default=30)
    parser.add_argument("--native", type=Path, help="also time the native seal from this library")
    parser.add_argument("--slope", action="store_true", help="time the two complete geometry layouts")
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("positive repetitions required")
    if args.slope and not args.native:
        parser.error("--slope requires --native")
    config = {"manifest": MANIFEST, "repeats": args.repeats,
              "platform": platform.platform(), "python": platform.python_version(),
              "numpy": np.__version__, "native": args.native is not None}
    if args.slope:
        config["slope"] = True
    print(json.dumps({"run": config}), flush=True)
    native = NativeSealer(args.native) if args.native else None
    slope_args = ()
    if args.slope:
        sys.path.insert(0, str(HERE.parent / "bounds"))
        from slope_scaled import add_slope_fields

        slope_args = NativeSealer(args.native, slope=True), add_slope_fields
    seen = set()
    for case in cases(args.capture, MANIFEST, offsets=(0,)):
        key = case.workload, case.layer
        if key not in seen:
            row = run(case, args.repeats, native, *slope_args)
            print(json.dumps(row, allow_nan=False), flush=True)
            seen.add(key)


if __name__ == "__main__":
    main()
