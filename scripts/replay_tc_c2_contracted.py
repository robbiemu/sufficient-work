#!/usr/bin/env python3
"""Compare two exact short continuations after identical checked moment sweeps."""
import argparse
import json
from pathlib import Path
import platform
from statistics import median
from time import perf_counter

import numpy as np
import torch

import exact_tc_c2_contracted as compact
import exact_tc_c2_tail as original
import replay_tc_c2_moments as moments
import replay_tc_c2_tail as prior
import tc_tail_native as native
from audit_tc_c2_directional import sha256

METHODS = ("direct", "contracted")


@torch.inference_mode()
def call(lib, tail, x, raw, xx, ww, withheld, method):
    d = x.shape[1]
    start = perf_counter()
    _, lam, _ = moments.prepare(xx, ww)
    packet = moments.HEADER.pack(d, 1, moments.BITS, moments.HEADER.size)
    partial, lengths, _, _, fast = moments.fast.readout(lib, packet, raw, ww)
    if not bool(torch.all(lengths == 1)):
        raise AssertionError("expected direct first code")
    first = perf_counter()
    trial = moments.sample_factor(xx[:, 1:], lam, moments.BLOCK).contiguous()
    proposed = perf_counter()
    stop, *_ = moments.sweep(lib, xx, ww, trial, partial, 1)
    cut = min(stop, d-withheld)
    checked = perf_counter()
    detail = None
    shape_cap = prior.CAP if d-cut <= 2 else prior.RAISED
    if cut == d:
        result = partial.numpy()
    else:
        prefix = partial[:, :cut].numpy()
        if method == "direct":
            full, detail = original.repair(x, raw, prefix, shape_cap)
            result = np.array(full, np.int8)
        else:
            # Keep the identical shape gate. Separately allow, and report,
            # up to 10,000 more counted operations under two-limb accounting.
            limit = shape_cap+10_000
            if original.estimate(len(x), d, len(raw), cut)["work"] > shape_cap:
                raise RuntimeError("direct shape test failed")
            result, detail = compact.repair(tail, x, raw, np.ascontiguousarray(prefix), limit)
    end = perf_counter()
    cost = dict(first=first-start, proposal=proposed-first, sweep=checked-proposed,
                repair=end-checked, total=end-start)
    pre = partial[:, :stop].numpy()
    ledger = dict(cut=cut, sweep_stop=stop, withheld=withheld, shape_cap=shape_cap,
                  certified_sha256=prior.digest(pre), returned_sha256=prior.digest(result),
                  native=fast, repair=detail)
    return result, pre, ledger, {k: 1000*v for k, v in cost.items()}


def paired(lib, tail, x, raw, truth, stop, widths, repeats):
    start = perf_counter()
    xx, ww = moments.fast.resident(x), moments.fast.resident(raw)
    broad = 1000*(perf_counter()-start)
    runs = []
    for withheld in widths:
        samples = {k: [] for k in METHODS}
        ledgers = {}
        for i in range(repeats+1):
            for name in (METHODS if i % 2 == 0 else METHODS[::-1]):
                result, pre, ledger, times = call(lib, tail, x, raw, xx, ww, withheld, name)
                assert ledger["sweep_stop"] == stop and ledger["cut"] == min(stop, x.shape[1]-withheld)
                assert np.array_equal(result, truth) and np.array_equal(pre, truth[:, :stop])
                if i:
                    assert ledgers[name] == ledger
                    samples[name].append(times)
                ledgers[name] = ledger
        for key in ("cut", "certified_sha256", "returned_sha256"):
            assert ledgers["direct"][key] == ledgers["contracted"][key]
        old, new = [ledgers[k]["repair"] for k in METHODS]
        if old is not None:
            assert new["direct_work"] == old["work"] <= old["cap"]
            for key in ("x_shift", "raw_shift", "width"):
                assert old[key] == new[key]
            assert new["pivot_bits"] == old["bit_lengths"]["pivot"]
            assert new["score_bits"] == max(old["bit_lengths"][k] for k in ("score_num", "score_den"))
        med = {key: {field: median(s[field] for s in group) for field in group[0]}
               for key, group in samples.items()}
        runs.append(dict(ledgers=ledgers, samples_ms=samples, median_ms=med))
    return dict(activation_sha256=prior.digest(x), weight_sha256=prior.digest(raw),
                reference_sha256=prior.digest(truth), validation_ms=broad, cases=runs)


def pinned(lib, tail, path, audit, repeats):
    pins = {r["source"]["file"]: r for r in map(json.loads, audit.read_text().splitlines())}
    pin = pins[path.name]
    if not (pin["source"]["sha256"] == sha256(path) and pin["source"]["pin_verified"] and
            pin["complete"] and not pin["unresolved"] and pin["outputs"] == 16 and
            pin["certified_codes"] == 16*896):
        raise ValueError("reference mismatch")
    with np.load(path, allow_pickle=False) as f:
        x, raw = f["activations"], f["weight"][:16]
    assert x.shape == (248, 896) and raw.shape == (16, 896)
    xx, ww = moments.fast.resident(x), moments.fast.resident(raw)
    reference, _, receipt, _, _ = moments.run(lib, x, raw, xx, ww, 1, True, prior.CAP)
    ref = reference.numpy()
    assert receipt["sweep_stop"] == 896 and prior.digest(ref) == pin["codes_sha256"]
    return dict(source=pin["source"], audit_sha256=sha256(audit),
                original=paired(lib, tail, x, raw, ref, 896, [0, 1, 2, 3], repeats),
                injected=paired(lib, tail, x, *prior.direct_tie(896, 16), 895, [0], repeats))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lib", type=Path, required=True)
    parser.add_argument("--tail", type=Path, required=True)
    scope = parser.add_mutually_exclusive_group(required=True)
    scope.add_argument("--self-test", action="store_true")
    scope.add_argument("--trace", type=Path)
    scope.add_argument("--forced", action="store_true")
    parser.add_argument("--audit", type=Path)
    opt = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    lib = moments.load(opt.lib)
    tail = native.load(opt.tail)
    repeats = 1 if opt.self_test else 4
    sources = ("replay_tc_c2_contracted.py", "exact_tc_c2_contracted.py", "tc_tail.cpp",
               "tc_tail_native.py", "exact_tc_c2_tail.py", "replay_tc_c2_tail.py",
               "replay_tc_c2_moments.py", "tc_moments.cpp", "tc_prefix.cpp",
               "replay_tc_c2_sample_space.py", "replay_tc_c2_directional.py",
               "replay_tc_c2_fast.py", "replay_tc_c2_packed.py")
    out = dict(sources={k: sha256(Path(__file__).with_name(k)) for k in sources},
               library_sha256=sha256(opt.lib), tail_sha256=sha256(opt.tail),
               python=platform.python_version(), torch=torch.__version__, numpy=np.__version__,
               workers=1, warmup=1, repeats=repeats)
    if opt.trace:
        if opt.audit is None:
            parser.error("missing audit")
        out.update(pinned(lib, tail, opt.trace, opt.audit, repeats))
    else:
        out["forced"] = {}
        for width in range(1, 5):
            x, raw, ref = prior.coupled(width, opt.self_test)
            if opt.self_test:
                from check_tc_c2_boundaries import exact_restart
                assert exact_restart(x, raw, [[] for _ in raw]) == ref.tolist()
            out["forced"][str(width)] = paired(lib, tail, x, raw, ref, x.shape[1]-width, [0], repeats)
    print(json.dumps(out, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
