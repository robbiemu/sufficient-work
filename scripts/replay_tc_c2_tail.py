#!/usr/bin/env python3
"""Charge a checked moment sweep and a short exact C2 continuation."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
from statistics import median
from time import perf_counter

import numpy as np
import torch

from audit_tc_c2_directional import sha256
from exact_tc_c2_tail import estimate, repair
import replay_tc_c2_moments as moments

CAP = 1_000_000
RAISED = 1_500_000


def digest(a):
    return hashlib.sha256(a.tobytes()).hexdigest()


def coupled(width, tiny):
    n, d, m = (6, 8, 4) if tiny else (248, 896, 16)
    x = np.zeros((n, d), np.float32)
    j = d-width
    x[0, j-1:j+1] = 3, 1
    for i, value in enumerate([5, 2, 1] if tiny else [66, 10, 3, 2, 1]):
        x[i+1, i] = value
    assert (x*x).sum() == 5*d
    raw = np.zeros((m, d), np.float32)
    truth = np.zeros((m, d), np.int8)
    for i in range(m):
        sign = 1 if i % 2 == 0 else -1
        raw[i, j-1:j+1] = 169*sign, 180*sign
        truth[i, j-1:j+1] = 3*sign, 2*sign
    return x, raw, truth


def direct_tie(d, m):
    raw = np.zeros((m, d), np.float32)
    truth = np.zeros((m, d), np.int8)
    raw[:, 0] = 6
    truth[:, 0] = 3
    for i in range(m):
        raw[i, -1] = (1, -1, 3, -3, 5, -5)[i % 6]
        truth[i, -1] = (0, 0, 2, -2, 2, -2)[i % 6]
    return raw, truth


@torch.inference_mode()
def timed(lib, x, raw, xx, ww, withhold, cap):
    n, d = x.shape
    m = len(raw)
    if not 0 <= withhold < d:
        raise ValueError("invalid suffix request")
    start = perf_counter()
    _, lam, _ = moments.prepare(xx, ww)
    packet = moments.HEADER.pack(d, 1, moments.BITS, moments.HEADER.size)
    partial, lengths, _, _, native = moments.fast.readout(lib, packet, raw, ww)
    if not bool(torch.all(lengths == 1)):
        raise AssertionError("need the direct first code")
    first = perf_counter()
    trial = moments.sample_factor(xx[:, 1:], lam, moments.BLOCK).contiguous()
    keys = perf_counter()
    stop, *_ = moments.sweep(lib, xx, ww, trial, partial, 1)
    cut = min(stop, d-withhold)
    checked = perf_counter()
    detail = None
    outcome = "complete"
    if cut < d:
        try:
            bank, detail = repair(x, raw, partial[:, :cut].numpy(), cap, timeout=5)
            result = np.array(bank, np.int8)
            outcome = "repaired"
        except RuntimeError as exc:
            if "exact repair exceeds budget" not in str(exc):
                raise
            detail = estimate(n, d, m, cut)
            assert detail["work"] > cap
            result = None
            outcome = "cap_stop"
    else:
        result = partial.numpy()
    end = perf_counter()
    ms = dict(first=first-start, proposal=keys-first, sweep=checked-keys,
              repair=end-checked, total=end-start)
    record = dict(status=outcome, n=n, d=d, m=m, native=native, sweep_stop=stop,
                  withheld=withhold, common_cut=cut, withheld_certified_codes=m*(stop-cut),
                  repeated_codes=m*(stop-cut) if outcome == "repaired" else 0,
                  repaired_codes=m*(d-cut) if outcome == "repaired" else 0,
                  unresolved_codes=m*(d-stop), cap=cap, solver=detail,
                  legacy_estimate=m*(d-cut)*n*n*(n+d-cut),
                  certified_prefix_sha256=digest(partial[:, :stop].numpy()),
                  returned_sha256=digest(result) if result is not None else None)
    return result, partial[:, :stop].numpy(), record, {k: 1000*v for k, v in ms.items()}


def measure(lib, x, raw, reference, stop, withhold, cap, repeats):
    start = perf_counter()
    xx, ww = moments.fast.resident(x), moments.fast.resident(raw)
    validation_ms = 1000*(perf_counter()-start)
    samples = []
    for j in range(repeats+1):
        bank, pre, ledger, ms = timed(lib, x, raw, xx, ww, withhold, cap)
        assert ledger["sweep_stop"] == stop and np.array_equal(pre, reference[:, :stop])
        if ledger["status"] == "cap_stop":
            assert bank is None and cap == CAP
        else:
            assert np.array_equal(bank, reference)
        if j:
            assert ledger == prev
            samples.append(ms)
        prev = ledger
    return dict(validation_ms=validation_ms, ledger=prev, samples_ms=samples,
                median_ms={key: median(r[key] for r in samples) for key in samples[0]})


def series(lib, x, raw, ref, stop, widths, repeats):
    n, d = x.shape
    m = len(raw)
    configs = []
    for width in widths:
        cut = min(stop, d-width)
        configs.append((width, CAP))
        if cut < d and estimate(n, d, m, cut)["work"] > CAP:
            configs.append((width, RAISED))
    return dict(activation_sha256=digest(x), weight_sha256=digest(raw),
                reference_sha256=digest(ref),
                cases=[measure(lib, x, raw, ref, stop, w, cap, repeats) for w, cap in configs])


def trace(lib, path, pin, repeats):
    source = pin["source"]
    if not (source["file"] == path.name and sha256(path) == source["sha256"]
            and source["pin_verified"] and pin["complete"] and not pin["unresolved"]
            and pin["outputs"] == 16 and pin["certified_codes"] == 16*896):
        raise ValueError("need complete prior reference on identical data")
    with np.load(path, allow_pickle=False) as f:
        x, raw = f["activations"], f["weight"][:16]
    if x.shape != (248, 896) or raw.shape != (16, 896):
        raise ValueError("unexpected panel")
    xx, ww = moments.fast.resident(x), moments.fast.resident(raw)
    start = perf_counter()
    ref, _, receipt, _, _ = moments.run(lib, x, raw, xx, ww, 1, True, CAP)
    seconds = perf_counter()-start
    assert receipt["sweep_stop"] == 896 and digest(ref.numpy()) == pin["codes_sha256"]
    return dict(source=source, reference_ms=seconds*1000,
                original=series(lib, x, raw, ref.numpy(), 896, [0, 1, 2, 3], repeats),
                injected=series(lib, x, *direct_tie(896, 16), 895, [0], repeats))


def forced(lib, tiny, repeats):
    cases = {}
    for w in range(1, 5):
        x, raw, ref = coupled(w, tiny)
        stop = x.shape[1]-w
        cases[str(w)] = series(lib, x, raw, ref, stop, [0], repeats)
        if tiny:
            from check_tc_c2_boundaries import exact_restart
            assert exact_restart(x, raw, [[] for _ in raw]) == ref.tolist()
    if tiny:
        b, truth = direct_tie(8, 6)
        assert exact_restart(x, b, [[] for _ in b]) == truth.tolist()
        cases["zero_error"] = series(lib, x, b, truth, 7, [0], repeats)
    return cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lib", type=Path, required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--self-test", action="store_true")
    source.add_argument("--forced", action="store_true")
    source.add_argument("--trace", type=Path)
    parser.add_argument("--audit", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("enable assertions")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    lib = moments.load(args.lib)
    files = ("exact_tc_c2_tail.py", "replay_tc_c2_tail.py", "replay_tc_c2_moments.py",
             "tc_moments.cpp", "tc_prefix.cpp", "replay_tc_c2_sample_space.py",
             "replay_tc_c2_directional.py", "replay_tc_c2_fast.py", "replay_tc_c2_packed.py",
             "check_tc_c2_boundaries.py")
    repeats = 1 if args.self_test else 3
    out = dict(sources={k: sha256(Path(__file__).with_name(k)) for k in files},
               library_sha256=sha256(args.lib), python=platform.python_version(), torch=torch.__version__,
               numpy=np.__version__, workers=1, warmup=1, repeats=repeats, budget=CAP,
               raised_budget=RAISED, timeout_seconds=5)
    if args.trace:
        if not args.audit:
            parser.error("need a pinned integer audit")
        pins = {p["source"]["file"]: p for p in map(json.loads, args.audit.read_text().splitlines())}
        out.update(audit_sha256=sha256(args.audit), **trace(lib, args.trace, pins[args.trace.name], repeats))
    else:
        out.update(tiny=args.self_test, forced=forced(lib, args.self_test, repeats))
    print(json.dumps(out, allow_nan=False, sort_keys=True))


if __name__ == "__main__":
    main()
