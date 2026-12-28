#!/usr/bin/env python3
"""Weight-independent C2 prefix factors with an integer residual certificate."""
import argparse
from fractions import Fraction as F
import hashlib
import json
from math import isqrt
from pathlib import Path
from statistics import median
from struct import Struct
from time import perf_counter

import numpy as np

from audit_tc_c2_directional import decide, dot, lattice, propose, sha256

HEADER = Struct("<4I")
BITS = 27


def upper_root(a, b):
    """Ceiling of sqrt(a/b), including exact squares."""
    return 1 + isqrt((a-1)//b) if a else 0


def make_summary(x, k, bits=BITS, trial=None):
    """Compute integer verifier residuals using A_T (A_T' h), no FP acceptance."""
    cols, scale = lattice(x.T)
    d = len(cols)
    energy = sum(dot(a, a) for a in cols)
    if not 1 <= k <= d or not energy or not 1 <= bits <= 30:
        raise ValueError("invalid cap, scale or energy")
    if trial is None:
        trial = propose(x, F(energy, 50*d*scale**2))
    if trial.shape != x.shape or not np.isfinite(trial).all():
        raise ValueError("invalid proposal")
    unit = 1 << bits
    packed = bytearray(HEADER.size)
    rows = list(zip(*cols, strict=True))
    for j in range(1, k):
        ratios = [float(u).as_integer_ratio() for u in trial[:, j]]
        common = max(b for _, b in ratios)
        h = [a * (common//b) for a, b in ratios]
        denom = common * scale
        z = [dot(a, h) for a in cols]
        tail = z[j:]
        residual = [energy*v + 50*d*(dot(row[j:], tail)-denom*u)
                    for row, v, u in zip(rows, h, cols[j], strict=True)]
        # Round coefficients to nearest. Only the computed remainder matters.
        t = [(-unit*u + denom//2)//denom for u in z[:j]]
        lost = sum((denom*v + unit*u)**2 for v, u in zip(t, z[:j], strict=True))
        radius = (upper_root(lost, denom**2)
                  + upper_root(unit**2 * dot(residual, residual), energy*denom**2))
        if radius >= 1 << 64 or min(t) < -(1 << 31) or max(t) >= 1 << 31:
            k = j  # unrepresentable records shorten the prefix
            break
        packed.extend(Struct(f"<{j}iQ").pack(*t, radius))
    HEADER.pack_into(packed, 0, d, k, bits, len(packed))
    return bytes(packed)


def screen(packed, raw, visits=None):
    """Use only the byte string and new weights, stopping at the first failed cell."""
    d, k, bits, size = HEADER.unpack_from(packed)
    if raw.shape[1] != d or not 1 <= k <= d or not 1 <= bits <= 30 or not (
            size == len(packed) == HEADER.size+2*k*(k-1)+8*(k-1)):
        raise ValueError("incompatible prefix summary")
    rows, _ = lattice(raw)
    scales = [max(map(abs, b)) or 1 for b in rows]
    out, residuals = [], []
    for b, width in zip(rows, scales, strict=True):
        q = max(-3, min(3, round(F(3*b[0], width))))
        out.append([q])
        residuals.append([q*width-3*b[0]])
    offset = HEADER.size
    for j in range(1, k):
        record = Struct(f"<{j}iQ")
        *t, e = record.unpack_from(packed, offset)
        offset += record.size
        any_live = False
        for i, (b, width, f) in enumerate(zip(rows, scales, residuals, strict=True)):
            if len(f) != j:
                continue
            center, base = (3*b[j] << bits) + dot(f, t), width << bits
            square = e**2 * dot(f, f)
            q, gap, safe = decide(center, base, square, 1)
            if visits is not None:
                visits.append((i, j, F(center, base), F(square, base**2)))
            if safe and gap > 0:
                any_live = True
                out[i].append(q)
                f.append(width*q-3*b[j])
        if not any_live:
            break
    return out, offset


def measure(x, raw, k, repeats, expected):
    import torch
    from replay_tc_c2_directional import prepare, restart
    xx = torch.tensor(x, dtype=torch.float64)
    ww = torch.tensor(raw, dtype=torch.float64)
    samples = []
    first = None
    for rep in range(repeats+1):
        start = perf_counter()
        state = make_summary(x, k)
        ready = perf_counter()
        codes, read = screen(state, raw)
        cut = min(map(len, codes))
        screened = perf_counter()
        # Charge conversion of the prefix, recomputed damping and row scale.
        w, lam, _ = prepare(xx, ww)
        partial = torch.zeros_like(w, dtype=torch.int8)
        lengths = torch.tensor(list(map(len, codes)))
        for i, row in enumerate(codes):
            partial[i, :len(row)] = torch.tensor(row, dtype=torch.int8)
        full = restart(xx, w, lam, partial, lengths)
        end = perf_counter()
        if hashlib.sha256(full.numpy().tobytes()).hexdigest() != expected:
            raise AssertionError("final code digest differs from integer reference")
        if any(full[i, :len(row)].tolist() != row for i, row in enumerate(codes)):
            raise AssertionError("prefix mismatch")
        receipt = dict(packed_sha256=hashlib.sha256(state).hexdigest(), retained_bytes=len(state),
                       distinct_read_bytes=read, k=k, stored=HEADER.unpack_from(state)[1], bits=BITS,
                       prefix=lengths.tolist(), shortest=cut, fallback_width=x.shape[1]-cut,
                       fallback_rows=int((lengths < x.shape[1]).sum()), codes_sha256=expected)
        if rep:
            assert receipt == first
            samples.append(dict(build=1000*(ready-start), screen=1000*(screened-ready),
                                fallback=1000*(end-screened), total=1000*(end-start)))
        else:
            first = receipt
    return dict(**first, samples_ms=samples, median_ms={k: median(s[k] for s in samples) for k in samples[0]})


def self_test():
    from exact_tc_c2_schur import ref_keys, ref_path
    rng = np.random.default_rng(191)
    checks = successful = 0
    for run in range(40):
        n, d = 1+run%4, 3+run%5
        x = rng.normal(size=(n, d)).astype(np.float32)
        w = rng.normal(size=(4, d)).astype(np.float32)
        cols = [list(map(F, a)) for a in x.T.tolist()]
        keys = ref_keys(cols, sum(dot(a, a) for a in cols)/(50*d))
        for bits in (3, 12, BITS):
            trial = np.zeros_like(x) if run % 5 == 0 else None
            b = make_summary(x, d, bits, trial)
            visits = []
            codes, read = screen(b, w, visits)
            assert read <= len(b)
            values = []
            for row, prefix in zip(w.tolist(), codes, strict=True):
                step = F(max(map(abs, row)))/3
                ref, val = ref_path(keys, [F(a)/step for a in row])
                values.append(val)
                assert prefix == ref[:len(prefix)]
                successful += len(prefix)
            for i, j, center, square in visits:
                assert (values[i][j]-center)**2 <= square
                checks += 1
    x = np.eye(3, dtype=np.float32)
    raw = np.array([[.5, 1.5, 3], [0, 0, 0]], dtype=np.float32)
    assert screen(make_summary(x, 3), raw)[0] == [[0], [0, 0, 0]]
    assert screen(make_summary(x, 1), raw)[0] == [[0], [0]]
    assert len(make_summary(x, 3, 30, np.full_like(x, 4.))) == HEADER.size
    assert upper_root(4, 1) == 2 and upper_root(17, 4) == 3 and not upper_root(0, 4)
    return dict(checks=checks, prefix_codes=successful)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--self-test", action="store_true")
    inputs.add_argument("--trace", nargs="+", type=Path)
    parser.add_argument("--audit", type=Path)
    parser.add_argument("--k", type=int, default=230)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("enable assertions")
    if args.self_test:
        print(json.dumps(self_test()))
        return
    if not args.audit or args.repeats < 3:
        parser.error("need integer audit and at least three repeats")
    import torch
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    pins = {r["source"]["sha256"]: r for r in map(json.loads, args.audit.read_text().splitlines())}
    for path in args.trace:
        pin = pins[sha256(path)]
        if not pin["complete"] or not pin["source"]["pin_verified"] or pin["outputs"] != 16:
            raise ValueError("need complete pinned reference")
        with np.load(path, allow_pickle=False) as f:
            x, raw = f["activations"], f["weight"][:16]
        result = measure(x, raw, args.k, args.repeats, pin["codes_sha256"])
        print(json.dumps(dict(source=pin["source"], script_sha256=sha256(Path(__file__)),
                              audit_sha256=sha256(args.audit), torch=torch.__version__, numpy=np.__version__,
                              threads=torch.get_num_threads(), warmups=1, **result)), flush=True)


if __name__ == "__main__":
    main()
