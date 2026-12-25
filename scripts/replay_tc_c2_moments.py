#!/usr/bin/env python3
"""C2 checked sample-space continuation, with and without a retained prefix."""
import argparse
import ctypes as ct
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np
import torch

import replay_tc_c2_fast as fast
from audit_tc_c2_directional import sha256
from check_tc_c2_boundaries import exact_restart
from replay_tc_c2_directional import BLOCK, prepare
from replay_tc_c2_packed import BITS, HEADER, screen
from replay_tc_c2_sample_space import sample_factor


def load(path):
    lib = fast.load(path)
    lib.moments.argtypes = [ct.c_int]*5 + [ct.c_void_p]*8
    lib.moments.restype = ct.c_int
    return lib


def sweep(lib, x, raw, keys, codes, p, checked=True, diagnostic=False):
    """codes[:,:p] must be correct on these inputs. All shapes are row-major."""
    n, d = x.shape
    m = len(raw)
    if (not (1 <= p < d <= 1024 and 1 <= m <= 1024 and 1 <= n <= 1024)
            or keys.shape != (n, d-p) or raw.shape != (m, d) or codes.shape != (m, d)
            or codes.dtype != torch.int8 or any(z.dtype != torch.float64 for z in (x, keys, raw))
            or any(z.device.type != "cpu" or not z.is_contiguous() for z in (x, raw, keys, codes))):
        raise ValueError("invalid sweep operands")
    error, length = x.new_empty(d-p), x.new_empty(d-p)
    center, radius = (torch.empty_like(raw), torch.empty_like(raw)) if diagnostic else (None, None)
    cut = lib.moments(int(checked), n, d, m, p, x.data_ptr(), raw.data_ptr(), keys.data_ptr(),
                      codes.data_ptr(), error.data_ptr(), length.data_ptr(),
                      center.data_ptr() if diagnostic else None, radius.data_ptr() if diagnostic else None)
    if not p <= cut <= d:
        raise ValueError("unsupported sample sweep")
    return cut, error, center, radius


@torch.inference_mode()
def run(lib, x, raw, xx, ww, k, checked, max_exact_work):
    n, d = x.shape
    m = len(raw)
    if not 1 <= k <= d or (k != 1 and not checked):
        raise ValueError("need a valid prefix width or a direct unchecked control")
    start = perf_counter()
    _, lam, _ = prepare(xx, ww)
    common = perf_counter()
    packet = (fast.certify(lib, xx, fast.propose(xx, k, lam)) if k > 1
              else HEADER.pack(d, 1, BITS, HEADER.size))
    built = perf_counter()
    partial, lengths, read, traffic, native = fast.readout(lib, packet, raw, ww)
    p = int(lengths.min())
    initial = partial.clone()
    ready = perf_counter()
    proposed = swept = end = ready
    cut = p
    if p < d:
        keys = sample_factor(xx[:, p:], lam, BLOCK).contiguous()
        proposed = perf_counter()
        cut, *_ = sweep(lib, xx, ww, keys, partial, p, checked)
        swept = end = perf_counter()
        if cut < d:
            work = m*(d-cut)*n*n*(n+d-cut)
            if max_exact_work is not None and work > max_exact_work:
                raise RuntimeError(f"unresolved at column {cut}, exact repair exceeds budget")
            rows = exact_restart(x, raw, partial[:, :cut].tolist())
            partial = torch.tensor(rows, dtype=torch.int8)
            end = perf_counter()
    times = dict(common=common-start, prefix_build=built-common, screen=ready-built,
                 suffix_proposal=proposed-ready, sweep=swept-proposed, exact=end-swept,
                 fallback=end-ready, total=end-start)
    w = d-p
    widths = [min(32, j) for j in range(w, 0, -32)]
    terms = (n*n*(2*w-widths[-1])+2*n*sum(b*b for b in widths)) if checked and w else 0
    cols = dict(common=d, prefix=5*d+k-1 if k > 1 else 0, trial=w,
                verify=d+w if checked and w else 0, forward=min(cut, d-1) if w else 0)
    details = dict(k=k, checked=checked, retained_bytes=len(packet), native=native,
                   distinct_bytes=read, readout_operand_bytes=traffic, first_prefix=lengths.tolist(),
                   shortest=p, sweep_stop=cut, exact_solves=m*(d-cut),
                   verifier_matrix_terms=terms, prefix_verifier_terms=2*n*d*k if k > 1 else 0,
                   suffix_keys_bytes=8*n*w, activation_columns_fp64_upper=cols,
                   activation_operand_bytes_upper=8*n*sum(cols.values())+(4*n*d if cut < d else 0),
                   codes_sha256=hashlib.sha256(partial.numpy().tobytes()).hexdigest())
    return partial, packet, details, {key: value*1000 for key, value in times.items()}, initial


def measure(lib, x, raw, k, repeats, expected, max_exact_work):
    xx, ww = fast.resident(x), fast.resident(raw)
    cases = [("control", 1, False), ("direct", 1, True), ("prefix", k, True)]
    records = {}
    for rep in range(repeats+1):
        shift = rep % len(cases)
        for name, cap, checked in cases[shift:] + cases[:shift]:
            codes, packet, info, ms, initial = run(lib, x, raw, xx, ww, cap, checked, max_exact_work)
            info["matches_audit"] = info["codes_sha256"] == expected
            if checked and not info["matches_audit"]:
                raise AssertionError("checked bank differs from integer audit")
            if rep == 0:
                rows, read = screen(packet, raw)
                if ([len(r) for r in rows] != info["first_prefix"] or read != info["distinct_bytes"]
                        or any(r != initial[i, :len(r)].tolist() or r != codes[i, :len(r)].tolist()
                               for i, r in enumerate(rows))):
                    raise AssertionError("initial prefix mismatch")
                records[name] = dict(ledger=info, samples_ms=[])
            else:
                if info != records[name]["ledger"]:
                    raise AssertionError("different workload")
                records[name]["samples_ms"].append(ms)
    for item in records.values():
        samples = item["samples_ms"]
        item["median_ms"] = {key: median(t[key] for t in samples) for key in samples[0]}
    return records


def self_test(lib):
    from exact_tc_c2_independent import dot, outer_sum, solve
    from exact_tc_c2_schur import code
    rng = np.random.default_rng(938)
    checks = visits = stops = 0
    for d in (3, 9, 31, 32, 33, 34, 47, 65, 66):
        n = 1+d % 4
        x = rng.integers(-7, 8, (n, d)).astype(np.float32)
        b = rng.integers(-13, 14, (5, d)).astype(np.float32)
        b[2] = 0
        xx, ww = fast.resident(x), fast.resident(b)
        cols = [list(map(F, a)) for a in x.T.tolist()]
        lam = sum(dot(a, a) for a in cols)/(50*d)
        true = [solve(outer_sum(cols[j:], [F(1)]*(d-j), lam), a) for j, a in enumerate(cols)]
        refs, values = [], []
        for row in b.tolist():
            peak = F(max(map(abs, row))) or 1
            prefix, path, moment = [], [], [F(0)]*n
            for u, key, a in zip(row, true, cols, strict=True):
                weight = 3*F(u)/peak
                path.append(weight-dot(moment, key))
                prefix.append(code(path[-1]))
                moment = [z+(prefix[-1]-weight)*v for z, v in zip(moment, a, strict=True)]
            refs.append(prefix)
            values.append(path)
        for p in (1, d//2):
            y = sample_factor(xx[:, p:], float(lam), BLOCK).contiguous()
            for keys in (y, y*.9999, torch.zeros_like(y)):
                codes = torch.tensor(refs, dtype=torch.int8)
                codes[:, p:] = -100
                cut, error, center, radius = sweep(lib, xx, ww, keys, codes, p, diagnostic=True)
                assert codes[:, :cut].tolist() == [r[:cut] for r in refs]
                stops += cut < d
                for j in range(p, d):
                    diff = [F(u)-v for u, v in zip(keys[:, j-p].tolist(), true[j], strict=True)]
                    assert dot(diff, diff) <= F(float(error[j-p]))**2
                    checks += 1
                    if j <= cut:
                        for i, path in enumerate(values):
                            assert abs(path[j]-F(float(center[i, j]))) <= F(float(radius[i, j]))
                            visits += 1
    x = np.array([[3, 1, 0]], np.float32)
    raw = np.array([[1, 19/16, 24], [1, -13/16, 12]], np.float32)
    xx, ww = fast.resident(x), fast.resident(raw)
    for cap in (1, 2):
        full, _, item, _, _ = run(lib, x, raw, xx, ww, cap, True, None)
        assert full.tolist() == [[0, 0, 3]]*2 and item["exact_solves"] == 4
        try:
            run(lib, x, raw, xx, ww, cap, True, 0)
        except RuntimeError as e:
            assert "exceeds budget" in str(e)
        else:
            raise AssertionError("unchecked answer")
    return dict(seed=938, key_checks=checks, interval_checks=visits, early_stops=stops, tie_repairs=8)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lib", type=Path, required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--self-test", action="store_true")
    source.add_argument("--trace", type=Path, nargs="+")
    parser.add_argument("--audit", type=Path)
    parser.add_argument("--k", type=int, default=230)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--max-exact-work", type=int)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("enable assertions")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    lib = load(args.lib)
    if args.self_test:
        print(json.dumps(self_test(lib)))
        return
    if not args.audit or args.repeats < 3 or args.k <= 1:
        parser.error("need complete reference, 3+ timing samples and a prefix width >1")
    pins = {r["source"]["sha256"]: r for r in map(json.loads, args.audit.read_text().splitlines())}
    deps = {n: sha256(Path(__file__).with_name(n)) for n in
            ("tc_moments.cpp", "tc_prefix.cpp", "replay_tc_c2_fast.py", "replay_tc_c2_packed.py",
             "replay_tc_c2_sample_space.py", "replay_tc_c2_directional.py", "replay_tc_c2.py",
             "audit_tc_c2_directional.py", "check_tc_c2_boundaries.py", "exact_tc_c2_directional.py",
             "exact_tc_c2_schur.py", "exact_tc_c2_independent.py")}
    for path in args.trace:
        pin = pins[sha256(path)]
        if not (pin["complete"] and pin["source"]["pin_verified"] and pin["outputs"] == 16
                and pin["certified_codes"] == 16*pin["d"] and not pin["unresolved"]):
            raise ValueError("incomplete reference")
        with np.load(path, allow_pickle=False) as f:
            x, raw = f["activations"], f["weight"][:16]
        if x.shape != (pin["n"], pin["d"]) or raw.shape != (16, pin["d"]):
            raise ValueError("input shape mismatch")
        records = measure(lib, x, raw, args.k, args.repeats, pin["codes_sha256"], args.max_exact_work)
        print(json.dumps(dict(source=pin["source"], script_sha256=sha256(Path(__file__)),
                              audit_sha256=sha256(args.audit), library_sha256=sha256(args.lib),
                              dependencies_sha256=deps, torch=torch.__version__, numpy=np.__version__,
                              threads=1, block=BLOCK, verification_block=32, warmups=1, repeats=args.repeats,
                              max_exact_work=args.max_exact_work, methods=records), allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
