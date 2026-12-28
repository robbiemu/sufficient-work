#!/usr/bin/env python3
"""Full-product information after fixed pooled probes on a shared head.

A full modular minor proves a rational and real rank lower bound. A matching
dimension bound is required for an exact answer. Only features are loaded.
See drafts/tc-mean-screen.md.
"""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import platform

import numpy as np

PRIMES = (65521, 65519)


def digest(path):
    h = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def reduced(x, p):
    """Map finite binary32 values to residues without forming large integers."""
    if not (2 < p < 65536 and all(p % k for k in range(2, isqrt(p)+1))):
        raise ValueError("need a small odd prime")
    if x.dtype != np.float32 or x.ndim != 2 or not np.isfinite(x).all():
        raise ValueError("expected a matrix of finite binary32 entries")
    u = x.view(np.uint32)
    exp = (u >> 23) & 255
    m = (u & 0x7fffff).astype(np.int64)
    m[exp != 0] += 1 << 23
    m[(u >> 31) != 0] *= -1
    powers = np.array([pow(2, max(1, e)-150, p) for e in range(255)], dtype=np.int64)
    return (m*powers[exp]) % p


def pivots(a, p):
    """In-place modular elimination. All products are below 2^32 in magnitude."""
    if a.dtype != np.int64 or not 2 < p < 65536 or (a < 0).any() or (a >= p).any():
        raise ValueError("invalid residue range")
    m, n = a.shape
    order = np.arange(m)
    cols = []
    for j in range(n):
        i = len(cols)
        if i == m:
            break
        good = np.flatnonzero(a[i:, j])
        if not good.size:
            continue
        s = i + int(good[0])
        if s != i:
            a[[i, s]] = a[[s, i]]
            order[[i, s]] = order[[s, i]]
        cols.append(j)
        # Work only on the trailing block. Earlier pivot columns vanish
        # in all remaining rows by construction.
        pivot = (a[i, j+1:]*pow(int(a[i, j]), -1, p)) % p
        for b in range(i+1, m, 96):
            tail = a[b:b+96, j+1:]
            tail -= a[b:b+96, j:j+1]*pivot
            tail %= p
    return order[:len(cols)].tolist(), cols


def proof(v, x, selected, p):
    rows = np.vstack((v, x[selected]))
    a = reduced(rows, p)
    prefix = len(v)
    if len(pivots(a[:prefix].copy(), p)[0]) != prefix:
        raise ValueError("validation rank not discharged")
    # Preserve validation indices first. Each pivot row is an original
    # direction modulo earlier ones. A square leading block suffices if full.
    cap = min(a.shape)
    # Pivot columns of the transpose select original rows in order.
    col, keep = pivots(a[:cap].T.copy(), p)
    if len(keep) < cap and len(a) > cap:
        col, keep = pivots(a.T.copy(), p)
    if len(keep) != cap:
        raise ValueError("dimension upper bound not matched")
    # Validation directions come first, even on a dependent prefix.
    if not set(range(prefix)).issubset(keep):
        raise ValueError("need a basis extending validation")
    return dict(prime=p, minor=cap, columns=col,
                additional=[selected[i-prefix] for i in keep if i >= prefix])


def check(path, receipt):
    source = json.loads(receipt.read_text())
    manifest = Path(__file__).resolve().parents[1]/"artifacts/tc_spark_public_trace_manifest.json"
    pin = json.loads(manifest.read_text())["files"][path.name]["sha256"]
    ext = Path(__file__).with_name("audit_tc_t2_extrema.py")
    if (source["input_sha256"] != pin or path.name != source["trace"] or digest(path) != pin or
            source["script_sha256"] != digest(ext) or source["query_ids"] != [0, 12, 24, 36]):
        raise ValueError("input or extrema receipt changed")
    with np.load(path, allow_pickle=False) as f:
        v = f["validation_h"][source["query_ids"]]
        x = f["candidate_h"]
    if x.shape != (source["candidates"], source["width"]) or v.shape != (4, x.shape[1]):
        raise ValueError("feature shape changed")
    results = {}
    for name, screen in source["screen"].items():
        cases = []
        for k, cut in enumerate(screen["by_cut"]):
            chosen = cut["forced_rows"]
            if (cut["unresolved_pairs"] or cut["unresolved"] or chosen != sorted(set(chosen)) or
                    not all(type(i) is int and 0 <= i < len(x) for i in chosen)):
                raise ValueError("need exact ambiguity sets")
            mask = np.zeros(len(x), dtype=bool)
            mask[chosen] = True
            if cut["forced"] != len(chosen) or sha256(mask.tobytes()).hexdigest() != cut["forced_sha256"]:
                raise ValueError("ambiguity set mismatch")
            witnesses = [proof(v, x, chosen, p) for p in PRIMES]
            rank = witnesses[0]["minor"]-len(v)
            cases.append(dict(cut_index=k, ambiguous=len(chosen), validation_rank=len(v),
                              additional=rank, saved_vs_independent=len(chosen)-rank,
                              forced_sha256=cut["forced_sha256"], witnesses=witnesses))
        results[name] = cases
    return dict(input_sha256=pin, trace=path.name, receipt_sha256=digest(receipt),
                width=x.shape[1], screen=results)


def test():
    values = np.array([[0., -0., 1., -3., np.finfo("f").max, 2.**-149,
                        -2.**-126, 2.**-32, 1 + 2.**-23]], dtype=np.float32)
    rng = np.random.default_rng(90214)
    checked = 0
    for p in PRIMES:
        for row in (values, rng.normal(size=(17, 19)).astype(np.float32)):
            expected = []
            for a in row.ravel():
                f = F(float(a))
                expected.append((f.numerator*pow(f.denominator, -1, p)) % p)
            assert expected == reduced(row, p).ravel().tolist()
            checked += row.size
        v, x = values[:, :3].copy(), np.array([[1, 2, 3], [2, 4, -7], [1, 0, 1]], dtype=np.float32)
        assert proof(v, x, [0, 1, 2], p)["minor"] == 3
        assert len(pivots(reduced(np.vstack([v, x[:2]]), p), p)[0]) == 2
        assert proof(v, x, [0], p)["additional"] == [0]
        assert proof(v, x, [], p)["additional"] == []
        assert len(pivots(reduced(np.array([[p]], dtype=np.float32), p), p)[0]) == 0
    # Two ambiguous examples with a common hidden direction. V=e0, H=1,
    # y=t=0. Known classes 0 and 1 have candidate and validation logit 0.
    # Hidden class 2 contributes exp(b) and exp(2b) respectively. The two
    # flags at 5/8 vary but one measurement of b supplies both scores.
    from exact_tc_t2_fallback import exact_decision
    for b in (-2, 0, 2):
        for h in (1, 2):
            assert exact_decision([0, 0, h*b], [0]*3, 0, 0, 1, F(5, 8)) == (b >= 0)
    return dict(residues=checked, dependent_cases=2, exact_flags=6)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--earlier", type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--trace", type=Path)
    mode.add_argument("--self-test", action="store_true")
    opt = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    if opt.self_test:
        result = dict(self_test=test())
    elif opt.earlier is None:
        parser.error("need extrema receipt")
    else:
        result = check(opt.trace, opt.earlier)
    result.update(script_sha256=digest(Path(__file__)), numpy=np.__version__,
                  python=platform.python_version())
    print(json.dumps(result, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
