#!/usr/bin/env python3
"""Time successively longer prefixes of the eager score and weight-tape path."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import time

import torch
from torch.nn.attention import SDPBackend, sdpa_kernel

from benchmark_centered_tape import Cache, floor_bf16, flash, lower_weights, stats


def score_only(cache):
    return cache.q.double() @ cache.k.double().T


def weights_only(cache):
    return lower_weights(cache.q, cache.k)


def weights_and_tape(cache):
    weights = lower_weights(cache.q, cache.k)
    return floor_bf16(weights[:, :cache.sealed].contiguous())


@torch.inference_mode()
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    device = torch.device("cuda:0")
    rows = []
    arms = (flash, score_only, weights_only, weights_and_tape)
    with sdpa_kernel(SDPBackend.FLASH_ATTENTION):
        for path in sorted(args.inputs.glob("*.npz")):
            cache = Cache(path, device)
            times = {arm.__name__: [] for arm in arms}
            for step in range(-6, 32):
                start = step % len(arms)
                for arm in arms[start:] + arms[:start]:
                    cache.reset()
                    torch.cuda.synchronize()
                    t0 = time.perf_counter_ns()
                    result = cache.step(arm)
                    torch.cuda.synchronize()
                    elapsed = (time.perf_counter_ns() - t0) * 1e-6
                    cache.verify_append()
                    del result
                    if step >= 0:
                        times[arm.__name__].append(elapsed)
            row = {key: stats(value) for key, value in times.items()}
            print(path.name, {key: value["p95"] for key, value in row.items()}, flush=True)
            rows.append({"file": path.name, "sha256": sha256(path.read_bytes()).hexdigest(),
                         "rows": cache.n, "timings_ms": row})
    args.output.write_text(json.dumps({
        "schema": 1, "device": torch.cuda.get_device_name(device), "repeats": 32, "warmup": 6,
        "timing": "Synchronized as for the paired benchmark, with sections cut after each named stage.",
        "groups": rows,
    }, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
