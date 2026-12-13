"""Replay a fixed SmolLM3 history from the repository root, with matched-grid audit."""
import argparse
import json
from pathlib import Path

import numpy as np

from audit_paid import audit_run
from calibrate import BANK, OFFSETS
from dyadic_index import Writer
from inputs import checksum, decode, frozen, history, save
from issue import Run


def seed_for(n):
    # One frozen finite replay per absolute position, reused between histories.
    return 2026121117 + n - 65216


def phase_for(position, targets):
    return min(targets, key=lambda p: abs(position - p))


def evaluate(writer, q, cold_visible, mpfr, case, offset, phase=None, *, state=None, quiet=False):
    position = writer.n - 1
    if phase is None:
        phase = phase_for(position, writer.targets)
    run = Run(writer, decode(q), phase, seed_for(writer.n))
    control, split = audit_run(run, writer, cold_visible, mpfr, state)
    log = run.log
    cost = log["traffic"]
    margin = split["joint_B"] - cost["joint_B"]
    record = dict(case=case, offset=offset, reader=log, population=control, split=split,
                  writer=writer.lifecycle(), margin_B=margin,
                  margin_with_source_B=split["joint_B"] - log["joint_plus_source_B"])
    if case == "pg19-65536" and offset in OFFSETS:
        ref = frozen(offset)
        bill = ref["baseline_split_K_B"] + ref["baseline_split_V_B"]
        record.update(historical_split_joint_B=bill, historical_margin_B=bill-cost["joint_B"])
    record["cleared"] = bool(log["issued"] and margin > 0 and record.get("historical_margin_B", 1) > 0
                             and max(log["rms_upper"]) <= .05)
    if not quiet:
        print(case, offset, "issued", log["issued"], "stops", log["stops"],
              "guard", max(log["rms_upper"]), "realized", max(control["realized_rms_upper"]),
              "joint", cost["joint_B"], "split", split["joint_B"], "margin", margin,
              "untouched", log["regions_without_prefix"], "of", log["regions"], flush=True)
    return record


def replay(raw, case, offsets, mpfr, out):
    q, k, v, pos = history(raw, case)
    assert offsets and offsets == sorted(set(offsets)) and 0 <= min(offsets) <= max(offsets) < 384
    info = json.loads(BANK.with_name("calibration.json").read_bytes())
    assert checksum(BANK) == info["bank_sha256"]
    targets = tuple(int(pos[t]) for t in OFFSETS)
    writer = Writer(len(k), BANK.read_bytes(), targets)
    start = int(pos[0]) + 1
    for t in range(max(offsets)+1):
        n = int(pos[t]) + 1
        writer.append(k[writer.n:n], v[writer.n:n])
        if t in offsets:
            result = evaluate(writer, q[t], start, mpfr, case, t)
            result["layer_sha256"] = checksum(raw / case / "layer_17.npz")
            result["bank_sha256"] = info["bank_sha256"]
            save(out / f"{case}-{t}.json", result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("raw", type=Path, help="verified/raw/smollm3")
    p.add_argument("out", type=Path, help="receipt directory")
    p.add_argument("--case", default="pg19-65536")
    p.add_argument("--offsets", type=int, nargs="+", default=[127])
    p.add_argument("--mpfr", type=Path, required=True, help="shared library built from review/grants/weights.c")
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    replay(args.raw, args.case, args.offsets, args.mpfr, args.out)
