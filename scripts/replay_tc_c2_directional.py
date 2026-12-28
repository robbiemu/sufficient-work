#!/usr/bin/env python3
"""Matched single-thread FP64 replay of fixed-order seven-level rounding.

Inputs are resident CPU tensors. Each measured call starts before row scaling
and the activation-energy pass and ends with the full int8 bank. Guards are
empirical. All prefix and final codes must agree with the full dense reference.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import platform
from statistics import median
from time import perf_counter

import numpy as np
import torch

from replay_tc_c2 import EPS, LEVELS, code, dense_suffix, fd, margin_to_cell, screen
from replay_tc_c2_sample_space import dense_factor, dense_round, sample_factor, sample_round
from replay_tc_c2_schur import adjacent_plan, adjacent_screen

BLOCK, RANK = 128, 16
EXACT = ("dense", "feature", "sample")
STEPS = {"cg16": 16, "cg64": 64, "direct": None}
MODES = (*EXACT, "fd16", "adjacent", *STEPS)


def digest(t):
    return hashlib.sha256(t.contiguous().numpy().tobytes()).hexdigest()


def file_digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def prepare(x, raw_w, energy=None):
    scale = raw_w.abs().amax(1, keepdim=True) / LEVELS
    w = raw_w / torch.where(scale == 0, 1, scale)
    if energy is None:
        energy = float(x.square().sum())
    lam = energy / (50 * x.shape[1])
    if not math.isfinite(lam) or lam <= 0:
        raise ValueError("positive finite damping required")
    return w, lam, energy


def apply(b, lam, y):
    return lam * y + b @ (b.T @ y)


def trial(x, lam, k, steps):
    """Return the proposed Y and number of batched CG steps actually taken."""
    a, b = x[:, :k], x[:, k:]
    if steps is None:
        m = b @ b.T
        m.diagonal().add_(lam)
        chol, info = torch.linalg.cholesky_ex(m)
        return (None if info else torch.cholesky_solve(a, chol)), 0

    r = a.clone()
    p, y = r.clone(), torch.zeros_like(r)
    rr = r.square().sum(0)
    threshold = EPS**2 * rr
    active = rr > threshold
    done = 0
    while done < steps and active.any():
        mp = apply(b, lam, p)
        done += 1
        den = (p * mp).sum(0)
        if (active & ((den <= 0) | ~torch.isfinite(den))).any():
            return None, done
        alpha = torch.where(active, rr / den, 0.)
        y += p * alpha
        r -= mp * alpha
        new = r.square().sum(0)
        if not torch.isfinite(new).all():
            return None, done
        active &= new > threshold
        p = torch.where(active, r + p * (new / rr), 0.)
        rr = new
    return y, done


def bounds(x, lam, y):
    """With M = lam I + BB', recompute R = A - MY independently of CG.

    In real arithmetic the exact Schur complement minus lo is lam R'M^-1 R,
    between zero and R'R in Loewner order. This does not bound FP64 error.
    """
    k = y.shape[1]
    a, b = x[:, :k], x[:, k:]
    r = a - apply(b, lam, y)
    h = a.T @ y + y.T @ r
    lo = (.5 * lam) * (h + h.T)
    lo.diagonal().add_(lam)
    return lo, lo + r.T @ r, r


def pack(lo, hi):
    """Each packed row i consists of i keys followed by the reverse LDL pivot."""
    h = torch.stack((lo, hi))
    k = len(lo)
    if not torch.isfinite(h).all():
        return None
    if k > 1:
        # Require positivity only on the suffix after the direct first code.
        chol, info = torch.linalg.cholesky_ex(h[:, 1:, 1:].flip((1, 2)))
        if info.any():
            return None
        u = chol.flip((1, 2))
        cross = torch.linalg.solve_triangular(u, h[:, 1:, :1], upper=True).squeeze(-1)
        root = u.diagonal(dim1=1, dim2=2)
        h[:, 0, 0] -= cross.square().sum(1)
        h[:, 1:, 0] = -cross / root
        h[:, 1:, 1:] = -u.transpose(1, 2) / root[:, :, None]
        h[:, 1:, 1:].diagonal(dim1=1, dim2=2).copy_(root.square())
    i, j = torch.tril_indices(k, k)
    result = h[:, i, j].contiguous()
    return result if torch.isfinite(result).all() else None


def directional_screen(packed, w, k, n, audit=None):
    m, d = w.shape
    out = torch.zeros_like(w, dtype=torch.int8)
    out[:, 0] = code(w[:, 0])
    prefix = torch.ones(m, dtype=torch.int64)
    if audit is not None:
        audit["summary_scalars_touched"] = 0 if packed is None else 2
        audit["stop"] = "invalid factors" if packed is None else "negative initial gap"
    if packed is None or packed[1, 0] < packed[0, 0]:
        return out, prefix
    f = w.new_empty(m, k)
    f[:, 0] = out[:, 0].double() - w[:, 0]
    gap = (packed[1, 0] - packed[0, 0]) * f[:, 0].square()
    guard_factor = 1e-10 + 256 * EPS * (n + d) * (1 + 50*d)
    if audit is not None:
        audit["stop"] = "K reached"
    for i in range(1, k):
        start = i * (i + 1) // 2
        pl, pu = packed[:, start+i]
        if not pu >= pl > 0:
            if audit is not None:
                audit.update(stop="invalid pivots", summary_scalars_touched=2*(start+1))
            break
        zl, zu = packed[:, start:start+i] @ f[:, :i].T
        if audit is not None:
            audit["summary_scalars_touched"] = 2*(start+i+1)
        center = w[:, i] + .5 * (zl + zu)
        radius = (.25 * gap * ((pu - pl) / pu / pl)).sqrt()
        guard = guard_factor * (1 + w[:, i].abs() + zl.abs() + zu.abs() + radius)
        q = code(center)
        safe = ((prefix == i) & (gap >= 0) & torch.isfinite(gap)
                & torch.isfinite(center + radius + guard)
                & (margin_to_cell(center, q) > radius + guard))
        if not safe.any():
            if audit is not None:
                audit["stop"] = "no surviving rows"
            break
        prefix += safe.long()
        out[:, i] = q
        v = f[:, i] = q.double() - w[:, i]
        gap += pu * (v - zu).square() - pl * (v - zl).square()
    return out, prefix


def restart(x, w, lam, partial, prefix, audit=None):
    """Complete the square in the free suffix, then reuse the blocked solver."""
    start = int(prefix.min())
    if start == w.shape[1]:
        return partial
    missing = prefix < w.shape[1]
    rows = w[missing]
    f = partial[missing, :start].double() - rows[:, :start]
    tail = x[:, start:]
    u = dense_factor(tail, lam)
    cross = tail.T @ (x[:, :start] @ f.T)
    z = torch.linalg.solve_triangular(u, cross, upper=True)
    shifted = rows[:, start:] - torch.linalg.solve_triangular(u.T, z, upper=False).T
    if audit is not None:  # Independent translation check during warm-up only.
        gram = tail.T @ tail
        gram.diagonal().add_(lam)
        expected = rows[:, start:] - torch.linalg.solve(gram, cross).T
        torch.testing.assert_close(shifted, expected, rtol=1e-9, atol=1e-9)
        audit["max_abs_translation_error"] = float((shifted - expected).abs().max())
    out = partial.clone()
    out[missing, start:] = dense_round(shifted, u, BLOCK)
    return out


def fd_slots(n, d):
    # Follow the existing chunk/shrink schedule, including short final chunks.
    height = 0
    for j in range(0, n, RANK):
        height += min(RANK, n-j)
        if height > RANK:
            height = RANK - 1
    return height * d + 2  # sketch + delta + FP pad


def account(mode, k, n, d, state, steps, prefix, audit):
    arrays = state if isinstance(state, tuple) else (() if state is None else (state,))
    retained = sum(t.untyped_storage().nbytes() if torch.is_tensor(t) else 8 for t in arrays)
    if mode not in EXACT and retained > 8 * fd_slots(n, d):
        raise AssertionError("summary exceeds FD16 budget")
    if mode == "fd16" and retained != 8 * fd_slots(n, d):
        raise AssertionError("FD16 storage differs from budget")

    # Operand counts in n-element columns. The self-product X.T @ X reads
    # two operands, regardless of cache reuse. This is not a DRAM counter.
    reads = dict(common=d)
    if mode == "sample":
        reads.update(build=d, round=d)
        work = dict(inverse=n*n)
        touched = n*d
    elif mode in EXACT:
        reads.update(build=2*d)
        work = dict(gram=d*d)
        touched = d*(d+1)//2
    elif mode == "fd16":
        reads.update(build=d)  # fd() also supplies the common energy pass
        work = dict(stack=min(n, 2*RANK)*d)
        touched = retained//8 if state[2] < audit["damping"] else 1
    elif mode == "adjacent":
        reads.update(build=d + 4*(d-1))  # squares, cross, perpendicular
        work = dict(product=n*(d-1))
        # Two carry updates per completed column, three bounds per test.
        longest = int(prefix.max())
        touched = 2*longest + 3*min(longest, d-1)
    else:
        touched = audit.pop("summary_scalars_touched")
        direct = mode == "direct"
        trial_ok = audit["trial_ok"]
        reads.update(trial=(k if trial_ok or not direct else 0) + 2*(d-k)*(1 if direct else steps),
                     residual=2*d-k if trial_ok else 0, build=k if trial_ok else 0)
        work = dict(trial_y=n*k, residual=n*k, tail_product=(d-k)*k, endpoint=k*k)
        if direct:
            work["sample_gram"] = n*n
        audit.update(iterations=steps, planned_bytes=8*k*(k+1))
    if prefix is not None:
        p = int(prefix.min())
        missing = int((prefix < d).sum())
        reads["fallback"] = 3*(d-p) + p if missing else 0
        work["suffix_gram"] = (d-p)**2
        covered, total = int(prefix.sum()), len(prefix)*d
        fallback = missing*(d-p)
        audit.update(prefix=prefix.tolist(), shortest=p, prefix_codes=covered, prefix_fraction=covered/total,
                     fallback_rows=missing, fallback_width=d-p, fallback_codes=fallback,
                     recomputed_prefix_codes=covered+fallback-total, suffix_factor_bytes=8*(d-p)**2)
    audit.update(retained_bytes=retained, distinct_summary_bytes_touched=8*touched,
                 workspace_examples_bytes={k: 8*v for k, v in work.items()},
                 activation_columns=reads, activation_read_equivalents=sum(reads.values()) / d,
                 activation_operand_bytes=8*n*sum(reads.values()))


def measure(mode, k, x, raw_w, truth, receipt, warm):
    n, d = x.shape
    steps = 0
    start = perf_counter()
    # Reuse fd()'s energy reduction instead of billing FD a second pass.
    if mode == "fd16":
        b, delta, pad, energy = fd(x, RANK)
        ready = perf_counter()
    else:
        energy, ready = None, start
    w, lam, energy = prepare(x, raw_w, energy)
    common = proposed = perf_counter()
    if mode == "sample":
        state = sample_factor(x, lam, BLOCK)
    elif mode in EXACT:
        state = dense_factor(x, lam)
    elif mode == "fd16":
        state = b, delta, pad
        if warm:
            receipt.update(delta=delta, fp_gram_pad=pad, damping=lam)
    elif mode == "adjacent":
        state = adjacent_plan(x, lam)
    else:
        y, steps = trial(x, lam, k, STEPS[mode])
        proposed = perf_counter()
        state = None
        trial_ok = y is not None
        if y is not None:
            lo, hi, r = bounds(x, lam, y)
            state = pack(lo, hi)
            if warm:
                receipt.update(trial_sha256=digest(y), residual_sha256=digest(r),
                               lo_sha256=digest(lo), hi_sha256=digest(hi))
                if torch.isfinite(r).all():
                    receipt["max_abs_residual"] = float(r.abs().max())
            del y, lo, hi, r
    built = perf_counter()
    prefix = None
    if mode == "sample":
        out = sample_round(x, w, state)
    elif mode in EXACT:
        out = dense_round(w, state, d if mode == "dense" else BLOCK)
    elif mode == "fd16":
        if state[2] >= lam:
            partial, prefix = directional_screen(None, w, 1, n)
        else:
            partial, prefix, _ = screen(w, *state, lam, energy)
    elif mode == "adjacent":
        partial, prefix = adjacent_screen(state, w, n)
    else:
        partial, prefix = directional_screen(state, w, k, n, receipt if warm else None)
    screened = end = perf_counter()
    if prefix is not None:
        out = restart(x, w, lam, partial, prefix, receipt if warm else None)
        end = perf_counter()

    if out.dtype != torch.int8 or not torch.equal(out, truth):
        raise AssertionError((mode, k, "final mismatch", torch.nonzero(out != truth)[:1]))
    if prefix is not None:
        mask = torch.arange(d) < prefix[:, None]
        if ((partial != truth) & mask).any():
            raise AssertionError((mode, k, "prefix mismatch"))
        if not warm and prefix.tolist() != receipt["prefix"]:
            raise AssertionError((mode, k, "changed prefix"))
    if mode in STEPS:
        checks = dict(trial_ok=trial_ok, factor_ok=state is not None,
                      packed_sha256=None if state is None else digest(state))
        if warm:
            receipt.update(checks)
        elif any(receipt[key] != value for key, value in checks.items()):
            raise AssertionError((mode, k, "changed directional summary"))
    if warm:
        account(mode, k, n, d, state, steps, prefix, receipt)
    else:
        if mode in STEPS and steps != receipt["iterations"]:
            raise AssertionError((mode, k, "changed CG work"))
        receipt["repeats_ms"].append(dict(
            common=1000*(common-ready), trial=1000*(proposed-common), build=1000*((built-proposed)+(ready-start)),
            screen_or_round=1000*(screened-built), fallback=1000*(end-screened), total=1000*(end-start)))


@torch.inference_mode()
def run(x, raw_w, source, args):
    n, d = x.shape
    if not n or d < RANK or raw_w.shape != (16, d):
        raise ValueError("need nonempty activations, width >= 16 and 16 matching weight rows")
    if any(t.dtype != torch.float64 or t.device.type != "cpu" for t in (x, raw_w)):
        raise ValueError("CPU float64 required")
    if not torch.isfinite(x).all() or not torch.isfinite(raw_w).all():
        raise ValueError("nonfinite inputs")
    slots = fd_slots(n, d)
    cap = min(d, (math.isqrt(1 + 4*slots) - 1) // 2)
    widths = list(dict.fromkeys(cap if v == "cap" else int(v) for v in args.k))
    if any(not 1 <= k <= cap for k in widths):
        raise ValueError(f"expected 1 <= K <= {cap} under the FD16 cap")
    w, lam, _ = prepare(x, raw_w)
    truth = dense_suffix(x, w, lam, w[:, :0].to(torch.int8))
    cases = [(mode, k) for mode in dict.fromkeys(args.modes)
             for k in (widths if mode in STEPS else [None])]
    records = {case: dict(method=case[0], k=case[1], repeats_ms=[]) for case in cases}
    for i in range(args.repeats + 1):
        shift = i % len(cases)
        for case in cases[shift:] + cases[:shift]:
            measure(*case, x, raw_w, truth, records[case], i == 0)
    for record in records.values():
        samples = record["repeats_ms"]
        record["median_ms"] = {key: median(s[key] for s in samples) for key in samples[0]}
    dependencies = ("replay_tc_c2.py", "replay_tc_c2_sample_space.py", "replay_tc_c2_schur.py")
    return dict(source=source, script_sha256=file_digest(Path(__file__)),
                dependencies_sha256={name: file_digest(Path(__file__).with_name(name)) for name in dependencies},
                python=platform.python_version(), torch=torch.__version__, numpy=np.__version__,
                device="cpu", dtype="float64", threads=torch.get_num_threads(), n=n, d=d, outputs=len(w),
                grid="first 16 rows, max abs / 3 or 1, natural order, ties to even, clipped to [-3,3]",
                damping_rule="sum(X**2) / (50*d)", reference="unblocked dense_suffix",
                damping=lam, block=BLOCK, fd16_cap_bytes=8*slots, max_k=cap, warmups=1, repeats=args.repeats,
                codes_sha256=digest(truth), verified_codes_per_return=truth.numel(),
                prefix_errors=0, final_errors=0, guards="empirical",
                accounting="FP64 activation operands count both sides of self-products. Distinct factor or "
                           "summary bytes count logical readout entries once. Neither measures DRAM traffic. "
                           "Workspace examples are individual tensor sizes, not peak or allocator usage. "
                           "FD's one energy pass is timed in build, otherwise in common. Timings exclude "
                           "file I/O, input validation and audit checks. Each repeat rotates method order by one.",
                methods=list(records.values()))


def replay(path, pins, args):
    checksum = file_digest(path)
    if pins is not None and pins.get(path.name, {}).get("sha256") != checksum:
        raise ValueError(f"missing or mismatched pin for {path.name}")
    with np.load(path, allow_pickle=False) as data:
        meta = json.loads(str(data["manifest"].item())) if "manifest" in data else {}
        x, weights = data["activations"], data["weight"]
        if any(t.ndim != 2 or t.dtype.kind != "f" for t in (x, weights)):
            raise ValueError("floating-point matrices required")
        shapes = dict(activations=list(x.shape), weight=list(weights.shape))
        if pins is not None and shapes != pins[path.name]["shapes"]:
            raise ValueError(f"shape mismatch for {path.name}")
        source = {key: meta[key] for key in ("model", "revision", "projection", "split") if key in meta}
        source.update(file=path.name, sha256=checksum, pin_verified=pins is not None, shapes=shapes)
        bank = torch.as_tensor(weights[:16], dtype=torch.float64).contiguous()
        activations = torch.as_tensor(x, dtype=torch.float64).contiguous()
    return run(activations, bank, source, args)


@torch.inference_mode()
def self_test():
    # Both endpoints predict 1 in the exact witness. The true code is 0.
    x = torch.tensor([[1., 0., 1., 1.], [0., 1., 1., 0.]], dtype=torch.float64)
    w, lam, _ = prepare(x, x.new_tensor([[.25, 9/16, 3., 0.]]))
    lo, hi, _ = bounds(x, lam, x.new_zeros(2, 2))
    partial, prefix = directional_screen(pack(lo, hi), w, 2, len(x))
    truth = dense_suffix(x, w, lam, partial[:, :0])
    if prefix.tolist() != [1] or truth[0, 1] != 0 or not torch.equal(
            restart(x, w, lam, partial, prefix), truth):
        raise AssertionError("interior counterexample")
    eye = torch.eye(3, dtype=x.dtype)
    if pack(-eye, eye) is not None:
        raise AssertionError("invalid lower suffix")
    # First-coordinate ties are direct. Later ties must stop the screen.
    w = x.new_tensor([[.5, -1.5, 3.], [-.5, -1.5 + 1e-5, 3.], [0., 0., 0.]])
    partial, prefix = directional_screen(pack(eye, eye), w, 3, len(eye))
    if prefix.tolist() != [1, 3, 3] or not torch.equal(
            restart(eye, w, 1., partial, prefix), code(w)):
        raise AssertionError("ties or mixed fallback")

    generator = torch.Generator().manual_seed(102)
    x = torch.randn(24, 32, generator=generator, dtype=x.dtype)
    raw = torch.randn(16, 32, generator=generator, dtype=x.dtype)
    args = argparse.Namespace(modes=MODES, k=["16", "cap"], repeats=1)
    result = run(x, raw, dict(synthetic=True, seed=102), args)
    if result["max_k"] != 21 or len(result["methods"]) != 11:
        raise AssertionError("FD16 budget or comparison missing")
    for row in result["methods"]:
        if row["distinct_summary_bytes_touched"] > row["retained_bytes"]:
            raise AssertionError("summary reads exceed retained state")
        if row["method"] in EXACT and row["activation_read_equivalents"] != 3:
            raise AssertionError("exact activation accounting")
    return dict(self_test="passed", methods=len(result["methods"]), codes_sha256=result["codes_sha256"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--trace", type=Path, nargs="+", help="NPZ files with activations and weight matrices")
    inputs.add_argument("--self-test", action="store_true", help="run only tiny synthetic checks")
    parser.add_argument("--manifest", type=Path, help="verify files and shapes against capture_tc_traces JSON")
    parser.add_argument("--modes", nargs="+", choices=MODES, default=MODES)
    parser.add_argument("--k", nargs="+", default=["16", "cap"], help="prefix widths or cap for FD16 budget")
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if args.repeats < 3:
        parser.error("need at least three timed repeats per trace")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    if args.self_test:
        print(json.dumps(self_test(), allow_nan=False))
        return
    pins = json.loads(args.manifest.read_text())["files"] if args.manifest else None
    for path in args.trace:
        print(json.dumps(replay(path, pins, args), allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
