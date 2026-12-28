#!/usr/bin/env python3
"""Interleave C2 reference paths and checked sample-space continuation on new layers."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
from statistics import median

import numpy as np
import torch

import audit_tc_c2_directional as integer
import replay_tc_c2_directional as baseline
import replay_tc_c2_fast as packet
import replay_tc_c2_moments as moments
from replay_tc_c2_packed import screen

# The direct two-form and integer-table caps differ at the same FD byte budget.
CASES = ("dense", "feature", "sample", "fd16", "adjacent", "direct", "control", "checked", "prefix")
LIMIT = 1_000_000


def moment_case(lib, x, raw, xx, ww, truth, k, checked, rec, warm):
    codes, state, info, times, initial = moments.run(lib, x, raw, xx, ww, k, checked, LIMIT)
    if not torch.equal(codes, truth):
        raise AssertionError("wrong final bank")
    # Outside the timed call. Include entries overwritten at the shared split.
    rows, read = screen(state, raw)
    if (read != info["distinct_bytes"] or [len(r) for r in rows] != info["first_prefix"]
            or any(row != initial[i, :len(row)].tolist() or row != truth[i, :len(row)].tolist()
                   for i, row in enumerate(rows))):
        raise AssertionError("wrong packet or initial prefix")
    info["packet_sha256"] = hashlib.sha256(state).hexdigest()
    if warm:
        rec.update(info)
    elif any(rec[key] != v for key, v in info.items()):
        raise AssertionError("different work across repetitions")
    else:
        rec["repeats_ms"].append(times)


@torch.inference_mode()
def compare(lib, x, raw, expected, first=115, second=230, repeats=len(CASES)):
    xx, ww = packet.resident(x), packet.resident(raw)
    n, d = xx.shape
    cap = 8*baseline.fd_slots(n, d)
    if max(8*first*(first+1), packet.size(second)) > cap or max(first, second) > d:
        raise ValueError("caps exceed available budget")
    normalized, lam, _ = baseline.prepare(xx, ww)
    truth = baseline.dense_suffix(xx, normalized, lam, normalized[:, :0].to(torch.int8))
    if tuple(truth.shape) != (len(raw), d) or baseline.digest(truth) != expected:
        raise AssertionError("dense reference differs from integer audit")
    records = {name: dict(repeats_ms=[]) for name in CASES}
    for rep in range(repeats+1):
        shift = rep % len(CASES)
        for name in CASES[shift:] + CASES[:shift]:
            rec = records[name]
            if "failure" in rec:
                continue
            try:
                if name in ("control", "checked", "prefix"):
                    moment_case(lib, x, raw, xx, ww, truth, second if name == "prefix" else 1,
                                name != "control", rec, rep == 0)
                else:
                    baseline.measure(name, first if name == "direct" else None, xx, ww, truth, rec, rep == 0)
            except (ArithmeticError, AssertionError, RuntimeError, ValueError) as exc:
                rec.update(failure=str(exc), failed_iteration=rep, exception=type(exc).__name__)
    for rec in records.values():
        if "failure" not in rec:
            samples = rec["repeats_ms"]
            if len(samples) != repeats:
                raise AssertionError("missing timing")
            rec["median_ms"] = {k: median(r[k] for r in samples) for k in samples[0]}
    return dict(n=n, d=d, outputs=len(raw), damping=lam, block=baseline.BLOCK, verification_block=32,
                max_exact_work=LIMIT, fd16_cap_bytes=cap, two_form_cap=first, packet_cap=second,
                codes_sha256=expected, warmups=1, repeats=repeats, methods=records,
                failures=[name for name in CASES if "failure" in records[name]])


def smoke(lib):
    rng = np.random.default_rng(9231)
    x = rng.standard_normal((24, 32)).astype(np.float32)
    raw = rng.standard_normal((16, 32)).astype(np.float32)
    expected = integer.audit(x, raw)
    assert expected["complete"]
    result = compare(lib, x, raw, expected["codes_sha256"], 8, 16)
    assert not result["failures"], result["failures"]
    assert result["methods"]["prefix"]["first_prefix"] == [16]*16
    assert result["methods"]["checked"]["sweep_stop"] == 32
    try:
        compare(lib, x, raw, "mismatched", 8, 16)
    except AssertionError as e:
        assert str(e) == "dense reference differs from integer audit"
    else:
        raise AssertionError("missing digest guard")
    return dict(seed=9231, cases=len(CASES), repeats=len(CASES), codes=16*32, mismatched_digest_rejected=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lib", type=Path, required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--trace", type=Path, nargs="+")
    mode.add_argument("--self-test", action="store_true")
    parser.add_argument("--audit", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("enable assertions")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    lib = moments.load(args.lib)
    if args.self_test:
        print(json.dumps(smoke(lib)))
        return
    if not args.audit:
        parser.error("provide the complete integer audit")
    pins = {r["source"]["sha256"]: r for r in map(json.loads, args.audit.read_text().splitlines())}
    deps = {name: integer.sha256(Path(__file__).with_name(name)) for name in (
        "audit_tc_c2_directional.py", "replay_tc_c2_directional.py", "replay_tc_c2.py",
        "replay_tc_c2_moments.py", "replay_tc_c2_fast.py", "replay_tc_c2_packed.py",
        "replay_tc_c2_schur.py", "replay_tc_c2_sample_space.py", "tc_moments.cpp", "tc_prefix.cpp",
        "check_tc_c2_boundaries.py", "exact_tc_c2_directional.py", "exact_tc_c2_schur.py",
        "exact_tc_c2_independent.py")}
    failed = False
    for path in args.trace:
        pin = pins[integer.sha256(path)]
        if not (pin["complete"] and not pin["unresolved"] and pin["source"]["pin_verified"]
                and pin["source"]["file"] == path.name and pin["certified_codes"] == 16*896
                and (pin["n"], pin["d"], pin["outputs"]) == (248, 896, 16)
                and pin["script_sha256"] == deps["audit_tc_c2_directional.py"]):
            raise ValueError("missing exact reference")
        with np.load(path, allow_pickle=False) as f:
            x, raw = f["activations"], f["weight"][:16]
        if x.shape != (248, 896) or raw.shape != (16, 896):
            raise ValueError("worker needs a pinned 248 by 896 panel")
        result = compare(lib, x, raw, pin["codes_sha256"])
        print(json.dumps(dict(source=pin["source"], script_sha256=integer.sha256(Path(__file__)),
                              audit_sha256=integer.sha256(args.audit), library_sha256=integer.sha256(args.lib),
                              dependencies_sha256=deps, threads=torch.get_num_threads(),
                              python=platform.python_version(), numpy=np.__version__, torch=torch.__version__,
                              **result), allow_nan=False), flush=True)
        failed |= bool(result["failures"])
    if failed:
        raise SystemExit("at least one incomplete or divergent method")


if __name__ == "__main__":
    main()
