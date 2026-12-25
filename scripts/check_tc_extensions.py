#!/usr/bin/env python3
"""Run the T/C sprint ledger checks and late follow-ups without model or trace access."""
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "artifacts/tc-decision-sprint"


def checked(path, *args, compare=False):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               VECLIB_MAXIMUM_THREADS="1", MKL_NUM_THREADS="1")
    env["PYTHONPATH"] = os.pathsep.join(filter(None, [str(ROOT / "scripts"), env.get("PYTHONPATH")]))
    out = subprocess.check_output([sys.executable, "-B", str(path), *args],
                                  cwd=ROOT, env=env, timeout=60)
    if compare and out != path.with_suffix(".txt").read_bytes():
        raise AssertionError(f"changed receipt replay for {path.name}")
    print(path.name, "passed", flush=True)


def main():
    if not __debug__ or sys.version_info < (3, 11):
        raise RuntimeError("use Python 3.11 or newer with assertions enabled")
    checked(ROOT / "scripts/check_tc_sprint.py")
    for name in ("c-tail", "contracted", "t-mean", "t-floor", "t-extrema", "t-bounded",
                 "t-adaptive", "t-distance"):
        checked(DATA / f"{name}-receipts.py", compare=True)
    for side in ("code", "prose"):
        checked(DATA / "t-span-receipts.py", DATA / f"t-span-{side}.json",
                DATA / f"t-extrema-{side}.json")
    checked(DATA / "t-distance-review.py")
    for side in ("code", "prose"):
        def read(label):
            return json.loads((DATA / f"t-{label}-{side}.json").read_text())
        adaptive = read("adaptive")
        records = read("distances")
        assert adaptive["input_sha256"] == records["input_sha256"]
        assert len(adaptive["by_cut"]) == len(records["by_cut"]) == 2
        print(side, "shift witnesses and minimum additional products (lower bounds)",
              [(a["pairs"], b["additional_lower"])
               for a, b in zip(adaptive["by_cut"], records["by_cut"], strict=True)])
    print("Offline consistency and small rank controls passed. Wide traces were not opened.")


if __name__ == "__main__":
    main()
