#!/usr/bin/env python3
"""Constructed C2 cases. All controls start from the same resident FP64 arrays."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np
import torch

from exact_tc_c2_row import check, screen, summary
from replay_tc_c2_directional import digest, file_digest, measure


def fixture(d, seed, m):
    """The row family with arbitrary integral grid codes at intervening positions."""
    if d % 2 != 1 or d < 2*m+1 or d > 1023:
        raise ValueError("need 2m+1 <= odd d <= 1023")
    rng = np.random.default_rng(seed)
    unit = 1 << (256*d-1).bit_length()
    x = np.zeros((d+1, d))
    x[0, 0:-1:2] = rng.choice((-1, 1), (d-1)//2)
    x[0, -1] = 1
    x[1:] = rng.choice((-1, 1), (d, d))/unit
    x[1+np.arange(d), np.arange(d)] *= unit
    chosen = 2*rng.choice((d-1)//2, m, replace=False)
    raw = 20.*rng.integers(-3, 4, (m, d))
    raw[:, 1], raw[:, -1] = 60, 8
    raw[np.arange(m), chosen] = 5
    expected = np.rint(raw/20).astype(np.int8)
    expected[:, -1] = x[0, chosen] > 0
    return x, raw, expected


def check_matrix(x):
    """Check condition (1) with integer reductions. Retain only ternary y."""
    n, d = x.shape
    if not (2 <= n <= 1025 and 1 <= d <= 1024 and x.dtype == np.float64):
        raise ValueError("unsupported dimensions or dtype")
    if not (np.abs(x) <= 1).all() or not np.array_equal(x[0], x[0].astype(np.int8)):
        raise ValueError("need a ternary first row and bounded discarded entries")
    y = x[0].astype(np.int8)
    unit = 1 << (256*d-1).bit_length()
    scaled = np.abs(x[1:])*unit
    a = scaled.astype(np.int64)
    if not np.array_equal(a, scaled):
        raise ValueError("off the power-of-two lattice")
    # Each partial sum is nonnegative and at most 2^10 * 2^10 * 2^36.
    b = np.einsum("ij,ij->j", a, a).tolist()
    gaps = np.einsum("ij,ij->j", a, a.sum(axis=1, keepdims=True)-a).tolist()
    energy = sum(b)+int(np.count_nonzero(y))*unit**2
    if not energy:
        raise ValueError("positive energy required")
    for u, g in zip(b, gaps, strict=True):
        # Evaluate the final comparison in unbounded integers.
        if 20*(abs(50*d*(u-unit**2)+energy)+50*d*g) > 50*d*unit**2:
            return None
    return y


def read(y, raw, checked=True):
    """Return a whole certified bank or None. The unchecked proxy is a control."""
    if y is None:
        return None
    if raw.dtype != np.float64 or raw.ndim != 2 or raw.shape[1] != len(y):
        raise ValueError("unsupported weight matrix")
    if not (np.abs(raw) <= 2**32).all():
        raise ValueError("out-of-range weights")
    b = raw.astype(np.int64)
    if not np.array_equal(b, raw):
        raise ValueError("require integral raw weights")
    out = []
    count = int(np.count_nonzero(y))
    key = y.tolist()
    for row in b.tolist():
        width = max(map(abs, row)) or 1
        s, v, f2 = count, 0, 0
        codes = []
        for j, (a, u) in enumerate(zip(key, row, strict=True)):
            m = 1+s
            c, den = 3*u*m-a*v, width*m
            q, r = divmod(c, den)
            q += int(2*r > den or (2*r == den and q % 2 == 1))
            q = max(-3, min(3, q))
            if checked and j:
                left, right = 2*c-(2*q-1)*den, (2*q+1)*den-2*c
                gap = right if q == -3 else left if q == 3 else min(left, right)
                if gap <= 0 or (19*gap)**2 <= m*m*(4*f2+v*v):
                    return None
            codes.append(q)
            e = q*width-3*u
            v += e*a
            f2 += e*e
            s -= a*a
        out.append(codes)
    return np.array(out, np.int8)


def self_test():
    cases = 0
    for d in (3, 5, 7, 9):
        for seed in range(4):
            x, w, truth = fixture(d, seed, (d-1)//2)
            state = check_matrix(x)
            rows = [list(map(F, a)) for a in x.tolist()]
            assert state.tolist() == summary(rows)
            assert np.array_equal(read(state, w), truth)
            reference, _ = check(rows, w.tolist())
            assert all(z == (r, d, d) for z, r in zip(reference, truth.tolist(), strict=True))
            x[1, :2] = 1
            assert check_matrix(x) is None
            cases += 1
    rng = np.random.default_rng(712)
    yes = no = 0
    for d in (3, 5, 7):
        x, _, _ = fixture(d, 82, 1)
        y = check_matrix(x)
        for row in rng.integers(-30, 31, (200, d)).astype(np.float64):
            prefix, _ = screen(list(map(F, y.tolist())), row.tolist())
            result = read(y, row[None, :])
            if len(prefix) == d:
                assert result.tolist() == [prefix]
                yes += 1
            else:
                assert result is None
                no += 1
    assert yes and no
    return dict(family_cases=cases, passes=yes, abstentions=no)


@torch.inference_mode()
def replay(d, seed, m, repeats):
    x, raw, expected = fixture(d, seed, m)
    xx, ww = torch.from_numpy(x), torch.from_numpy(raw)
    truth = torch.from_numpy(expected)
    order = ["row", "proxy", "feature", "sample", "adjacent", "fd16"]
    records = {key: dict(repeats_ms=[]) for key in order}
    for rep in range(repeats+1):
        cut = rep % len(order)
        for key in order[cut:]+order[:cut]:
            entry = records[key]
            if key not in ("row", "proxy"):
                measure(key, None, xx, ww, truth, entry, not rep)
                continue
            start = perf_counter()
            state = check_matrix(x) if key == "row" else x[0].astype(np.int8)
            ready = perf_counter()
            codes = read(state, raw, checked=key == "row")
            end = perf_counter()
            if codes is None or not np.array_equal(codes, expected):
                raise AssertionError((d, key, "incomplete or different, no success timing"))
            if not rep:
                entry.update(retained_bytes=state.nbytes, matrix_test=key == "row",
                             certified_codes=m*d if key == "row" else 0, fallback_codes=0)
            else:
                entry["repeats_ms"].append(dict(build=1000*(ready-start), screen=1000*(end-ready),
                                                total=1000*(end-start)))
    for rec in records.values():
        samples = rec["repeats_ms"]
        rec["median_ms"] = {k: median(a[k] for a in samples) for k in samples[0]}
    source = {n: file_digest(Path(__file__).with_name(n)) for n in
              ("replay_tc_c2_row.py", "replay_tc_c2_directional.py", "replay_tc_c2_sample_space.py",
               "replay_tc_c2_schur.py", "replay_tc_c2.py", "exact_tc_c2_row.py")}
    return dict(seed=seed, d=d, n=d+1, outputs=m, sources=source, activations=digest(xx),
                raw=digest(ww), codes=digest(truth), last_ones=int(expected[:, -1].sum()),
                direct_misses=int((np.rint(raw/20) != expected).sum()), torch=torch.__version__,
                numpy=np.__version__, threads=torch.get_num_threads(), warmups=1, repeats=repeats,
                methods=records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--width", type=int, nargs="+", default=[63, 255, 511, 1023])
    parser.add_argument("--rows", type=int, default=16)
    parser.add_argument("--seed", type=int, default=18029)
    parser.add_argument("--repeats", type=int, default=5)
    args = parser.parse_args()
    if not __debug__ or args.repeats < 3 or args.rows < 1:
        parser.error("need assertions, 3+ repeats and a positive row count")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    if args.self_test:
        print(json.dumps(self_test()))
        return
    for d in args.width:
        print(json.dumps(replay(d, args.seed, args.rows, args.repeats)), flush=True)


if __name__ == "__main__":
    main()
