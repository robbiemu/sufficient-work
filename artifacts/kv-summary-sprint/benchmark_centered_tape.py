#!/usr/bin/env python3
"""Warm, paired, resident one-row attention steps with a Torch BF16 weight tape.

See benchmark_centered_tape.txt for domain, arithmetic assumptions and proof.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import platform
import statistics
import time

import numpy as np
import torch
from torch.nn.attention import SDPBackend, sdpa_kernel
from torch.nn.functional import scaled_dot_product_attention

H, D, B = 6, 128, 128
G = 2.0**-25
MISSING = 2.0**-16
TARGET = math.nextafter(0.05, 0.)
SCALE = float.fromhex("0x1.6a09e667f3bcdp-4")


def norm(x):
    return (x * x).sum(-1).sqrt()


def lower_weights(q, k):
    y = (q.double() @ k.double().T) * SCALE
    x = y - y.amax(1, keepdim=True)
    t = x.clamp_min(-64.) * (2.0**-12)
    f = t * (1./5040.) + (1./720.)
    for c in (1./120., 1./24., 1./6., .5, 1., 1.):
        f = t * f + c
    for _ in range(12):
        f = f * f
    return torch.where(x >= -64., f * (1. - 2.0**-19), 0.)


def floor_bf16(x):
    rounded = x.to(torch.bfloat16)
    code = rounded.view(torch.int16)
    below = code - (rounded.double() > x).to(torch.int16)
    return below.view(torch.bfloat16)


def emit(num, mass, risk, cap, scale, domain):
    out = (num / mass[:, None]).to(torch.bfloat16)
    y = out.double()
    residual = norm(num - mass[:, None] * y)
    error = ((residual + risk) * (1. + G)
             + (MISSING + 10.*G) * mass * (cap + norm(y)))
    bound = (error * (1. + G)) / (scale * mass * (1. - G))
    ok = domain & torch.all((bound >= 0.) & (bound <= TARGET))
    return out, bound, bool(ok.item())


def candidate(a):
    q, k, v = a.q, a.k, a.v
    p, s = a.pages, a.sealed
    tailv = v[s:].double()
    tail_max = norm(tailv).amax()
    scale = torch.maximum(a.cap_lo, tail_max * (1. - G))
    cap = torch.maximum(a.cap_hi, tail_max * (1. + G))
    domain = ((q.abs().amax() <= 512.) & (k[s:].abs().amax() <= 512.)
              & (a.key_peak <= 512.) & (scale >= 2.**-60)
              & (cap <= 2.**60) & (cap <= 2. * scale))
    w = lower_weights(q, k)
    mass = w.sum(1)
    num = w[:, s:] @ tailv
    wp = w[:, :s].reshape(H, p, B)
    tape = floor_bf16(wp)
    z = wp.sum(2)
    closed = norm(wp - z[:, :, None] / B) * a.operator + z * a.center_error
    raw = (wp - tape.double()).sum(2) * cap
    del w, wp

    # Selection never certifies. Estimate the joint cost at every prefix.
    delta = closed - raw
    priority = (delta / mass[:, None]).amax(0)
    order = torch.argsort(priority, descending=True, stable=True)
    gains = torch.cat((delta.new_zeros((H, 1)), delta[:, order].cumsum(1)), 1)
    left = closed.sum(1, keepdim=True) - gains
    possible = (left <= (0.045 * scale * mass[:, None])).all(0)
    counts = torch.arange(p + 1, device=q.device)
    opened = int(torch.where(possible, counts, p).amin().item())
    ids = order[:opened]
    mask = torch.zeros((p,), dtype=torch.bool, device=q.device)
    mask[ids] = True
    risk = torch.where(mask, raw, closed).sum(1)
    num = num + z.masked_fill(mask, 0.) @ a.center.double()
    if opened:
        weights = tape.index_select(1, ids).reshape(H, opened * B).double()
        selected = v[:s].reshape(p, B, D).index_select(0, ids).reshape(opened * B, D)
        num = num + weights @ selected.double()
    out, bound, ok = emit(num, mass, risk, cap, scale, domain)
    fallback = not ok
    if fallback:
        w = lower_weights(q, k)
        out, bound, ok = emit(w @ v.double(), w.sum(1), 0., cap, scale, domain)
        if not ok:
            raise ArithmeticError("dense retry refused or operand outside guarded domain")
    return out, bound, ids, fallback


def flash(a):
    y = scaled_dot_product_attention(
        a.q[None, :, None, :], a.k[None, None, :, :], a.v[None, None, :, :],
        dropout_p=0., is_causal=False, enable_gqa=True)
    return (y.reshape(H, D),)


def require(test, message):
    if not test:
        raise ValueError(message)


class Cache:
    def __init__(self, path, device):
        with np.load(path, allow_pickle=False) as f:
            self.pages = p = len(f["center"])
            self.sealed = p * B
            self.n = n = len(f["k"])
            require(0 < p and self.sealed < n <= 2**20, "invalid page or suffix length")
            if "sealed" in f:
                require(int(f["sealed"].item()) == self.sealed, "sealed length mismatch")
            for name, rows in (("q", H), ("k", n), ("v", n), ("center", p)):
                x = np.ascontiguousarray(f[name])
                require(x.dtype == np.uint16 and x.shape == (rows, D), "invalid " + name)
                require(not np.any((x & 0x7f80) == 0x7f80), "nonfinite " + name)
                value = torch.from_numpy(x.view(np.int16)).view(torch.bfloat16).to(device)
                setattr(self, name, value)
            for name in ("operator", "center_error", "cap_lo", "cap_hi", "key_peak"):
                vector = name in ("operator", "center_error")
                x = np.asarray(f[name], dtype=np.float64)
                require((x.shape == (p,) if vector else x.size == 1)
                        and np.isfinite(x).all() and (x >= 0.).all(), "invalid " + name)
                if vector:
                    # Preserve outwardness and keep nonzero products normal.
                    x = np.where(x > 0., np.maximum(x, 2.**-300), x)
                    require((x <= 2.**70).all(), "oversized " + name)
                value = torch.from_numpy(x if vector else x.reshape(())).to(device)
                setattr(self, name, value)
        require(0. <= float(self.cap_lo) <= float(self.cap_hi) <= 2.**60,
                "invalid sealed cap")
        require(float(norm(self.center.double()).amax()) <= 1.5 * float(self.cap_hi),
                "center too large compared with sealed cap")
        require(float(self.k[:self.sealed].abs().amax()) <= float(self.key_peak) <= 512.,
                "invalid sealed key peak")
        self.current_k = self.k[-1].clone()
        self.current_v = self.v[-1].clone()
        self.used = n - 1

    def reset(self):
        self.used = self.n - 1
        self.k[-1].zero_()
        self.v[-1].zero_()

    def step(self, arm):
        require(self.used == self.n - 1, "unexpected cache length")
        self.k[self.used].copy_(self.current_k)
        self.v[self.used].copy_(self.current_v)
        result = arm(self)
        self.used += 1
        return result

    def verify_append(self):
        require(self.used == self.n, "append did not commit")
        for stored, source in ((self.k, self.current_k), (self.v, self.current_v)):
            require(torch.equal(stored[-1].view(torch.int16), source.view(torch.int16)),
                    "append words changed")


def stats(samples):
    return {"p50": statistics.median(samples),
            "p95": sorted(samples)[math.ceil(len(samples)*.95)-1],
            "samples": samples}


def words(x):
    return x.contiguous().view(torch.int16).cpu().numpy().view(np.uint16).tolist()


def measure(path, args, device, pressure):
    a = Cache(path, device)
    arms = (flash, candidate)
    outputs = {arm: [] for arm in arms}
    times = {arm: [] for arm in arms}
    sync = torch.cuda.synchronize if device.type == "cuda" else lambda: None
    for r in range(-args.warmup, args.repeats):
        for arm in (arms if r % 2 == 0 else arms[::-1]):
            a.reset()
            if pressure is not None:
                pressure.add_(1)
            sync()
            t0 = time.perf_counter_ns()
            result = a.step(arm)
            sync()
            ms = (time.perf_counter_ns() - t0) * 1.e-6
            a.verify_append()
            if r >= 0:
                outputs[arm].append(result)
                times[arm].append(ms)
    for arm, rows in outputs.items():
        for row in rows[1:]:
            for x, y in zip(row, rows[0]):
                if isinstance(x, torch.Tensor):
                    same = torch.equal(x.contiguous().view(torch.uint8),
                                       y.contiguous().view(torch.uint8))
                else:
                    same = x == y
                require(same, arm.__name__ + " varied across measured repeats")
    y, b, ids, retry = outputs[candidate][0]
    dense = outputs[flash][0][0]
    require(torch.isfinite(dense).all().item(), "nonfinite dense result")
    return dict(file=path.name, sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                rows=a.n, sealed_pages=a.pages, suffix_rows=a.n - a.sealed,
                opened_pages=a.pages if retry else ids.numel(),
                initial_opened_page_ids=ids.tolist(), fallback=retry,
                appended_k_words=words(a.current_k), appended_v_words=words(a.current_v),
                words=words(y), issued_error=b.tolist(), flash_words=words(dense),
                candidate_ms=stats(times[candidate]), flash_ms=stats(times[flash]),
                paired_ratio=stats([c/f for c, f in zip(times[candidate], times[flash])]))


@torch.inference_mode()
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--repeats", type=int, default=32)
    parser.add_argument("--warmup", type=int, default=6)
    parser.add_argument("--pressure-mib", type=int, default=0)
    parser.add_argument("--cpu-test", action="store_true", help="math SDPA smoke test only")
    args = parser.parse_args()
    require(args.repeats > 0 and args.warmup >= 0 and args.pressure_mib >= 0,
            "invalid repetition or pressure count")
    paths = sorted(args.inputs.glob("*.npz")) if args.inputs.is_dir() else [args.inputs]
    require(paths, "no inputs")
    device = torch.device("cpu" if args.cpu_test else "cuda:0")
    backend = SDPBackend.MATH if args.cpu_test else SDPBackend.FLASH_ATTENTION
    pressure = (torch.zeros(args.pressure_mib * 2**18, device=device, dtype=torch.int32)
                if args.pressure_mib else None)
    info = dict(schema=1, torch=torch.__version__, cuda=torch.version.cuda, numpy=np.__version__,
                python=platform.python_version(), dense_backend=str(backend),
                device="CPU TEST" if args.cpu_test else torch.cuda.get_device_name(device),
                capability=None if args.cpu_test else torch.cuda.get_device_capability(device),
                script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                warmup=args.warmup, repeats=args.repeats, pressure_mib=args.pressure_mib,
                timing="Synchronized resident step wall milliseconds, nearest-rank p95. "
                       "Flash first on even rounds starting at zero. Pressure and reset untimed.",
                measured_dram_bytes=None, groups=[])
    with sdpa_kernel(backend):
        for path in paths:
            row = measure(path, args, device, pressure)
            info["groups"].append(row)
            print(path.name, "opened", row["opened_pages"],
                  "p95 ms", row["candidate_ms"]["p95"], row["flash_ms"]["p95"], flush=True)
    args.output.write_text(json.dumps(info, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
