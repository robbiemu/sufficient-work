#!/usr/bin/env python3
"""Exercise the shipped coded-value CLI on public, seeded BF16 shapes."""

import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

for variable in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np


PIN = "a11ed6000781f682c49ba25e4d9e5c063c42db6f"
TARGET = 0.05


def fixture(root, history):
    seed = 20261201 + history
    rng = np.random.Generator(np.random.PCG64(seed))
    length = history + 4
    positions = np.arange(history, length, dtype="<i8")
    # Every integer in this range times 2^-6 is represented exactly in BF16.
    arrays = {}
    for name, shape in (("q", (4, 12, 128)), ("k", (length, 2, 128)), ("v", (length, 2, 128))):
        samples = rng.integers(-127, 128, size=shape, dtype=np.int16).astype(np.float32)
        words = (samples * np.float32(2 ** -6)).view(np.uint32) >> 16
        arrays[name] = words.astype("<u2")
    arrays["query_positions"] = positions
    folder = root / f"seed-{seed}-history-{history}"
    folder.mkdir()
    metadata = {
        "id": folder.name, "workload": "synthetic", "split": "smoke",
        "nominal_history_length": history, "length": length,
        "query_positions": positions.tolist(),
    }
    (folder / "prompt.json").write_text(json.dumps(metadata))
    np.savez(folder / "layer_00.npz", **arrays)
    return {
        "seed": seed,
        "positions": positions.tolist(),
        "sha256_of_little_endian_arrays": {
            name: hashlib.sha256(array.tobytes()).hexdigest() for name, array in arrays.items()
        },
    }


def replay(root, output, history, directed_groups):
    rows = output / f"groups-{history}.jsonl"
    summary = output / f"summary-{history}.json"
    command = [
        sys.executable, "scripts/replay_kv_coded_value_scan.py", str(root), str(rows),
        "--summary", str(summary), "--split", "smoke", "--nominal-history", str(history),
        "--audit-per-prompt", str(directed_groups),
    ]
    start = perf_counter()
    subprocess.run(command, check=True)
    wall_seconds = perf_counter() - start
    groups = [json.loads(line) for line in rows.read_text().splitlines()]
    if len(groups) != 8:
        raise RuntimeError(f"expected eight six-head groups, got {len(groups)}")
    methods = {}
    for name in groups[0]["methods"]:
        entries = [group["methods"][name] for group in groups]
        if any(not row["verified"] or row["certified_upper"] > TARGET for row in entries):
            raise RuntimeError(f"{name} did not certify all six heads in every group")
        observed_directed = [row["directed_error_upper"] for row in entries
                             if row["directed_error_upper"] is not None]
        if len(observed_directed) < directed_groups:
            raise RuntimeError(f"{name} is missing prespecified directed checks")
        methods[name] = {
            "certified_heads": 6 * len(entries),
            "max_certified_upper": max(row["certified_upper"] for row in entries),
            "max_binary64_dense_error": max(row["binary64_dense_error"] for row in entries),
            "directed_groups": len(observed_directed),
            "max_directed_error_upper": max(observed_directed, default=None),
            "exact_shift_rereads": sum(row["exact_shift_retry"] for row in entries),
            "dense_completions": sum(row["dense_completion"] for row in entries),
        }
    return {"command": command, "cpu_replay_wall_seconds": wall_seconds, "methods": methods}


def main():
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    if head != PIN:
        raise RuntimeError(f"run from the public checkout at {PIN}; got {head}")
    subprocess.run(["git", "diff", "--quiet", PIN, "--", "scripts"], check=True)
    destination = Path(sys.argv[1] if len(sys.argv) > 1 else "k4d-cpu-smoke")
    destination.mkdir(exist_ok=True, parents=True)
    report = {
        "scope": "CPU numeric smoke on synthetic inputs",
        "revision": head, "platform": platform.platform(),
        "python": platform.python_version(), "numpy": np.__version__, "tolerance": TARGET,
        "cases": {},
    }
    with TemporaryDirectory(prefix="k4d-seeded-bf16-") as tmp:
        root = Path(tmp)
        for history, directed_groups in ((128, 8), (16384, 1)):
            report["cases"][history] = {
                **fixture(root, history), **replay(root, destination, history, directed_groups),
            }
    rendered = json.dumps(report, indent=2, allow_nan=False) + "\n"
    (destination / "cpu-smoke-results.json").write_text(rendered)
    print(rendered, end="")


if __name__ == "__main__":
    main()
