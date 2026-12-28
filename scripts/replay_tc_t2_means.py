#!/usr/bin/env python3
"""One-request head screening with validation probes, pooled labels and a mean.

See drafts/tc-mean-screen.md. Reuse only validation data within the call.
The optional screening pass reports coverage without attempting a return.
"""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import platform
from statistics import median
from time import perf_counter
from typing import NamedTuple

import numpy as np

import replay_tc_t2_certified as dense
from replay_tc_t2_reuse import chunks, passed
from exact_tc_t2_fallback import exact_decision, score_bounds

ORDER = ("dense", "probe", "pooled", "mean")


class Query(NamedTuple):
    ids: np.ndarray
    slots: np.ndarray
    sub: np.ndarray
    peak: np.ndarray
    center: np.ndarray
    unseen: int


def prepare(method, w, y, t, mv, k):
    q = mv[0]
    if not 1 <= k <= len(w) or method not in ORDER[1:]:
        raise ValueError("unexpected cap or method")
    top = np.argpartition(q, -k, axis=1)[:, -k:].ravel()
    ids = np.unique(np.concatenate([top, t] + ([y] if method != "probe" else []))).astype(np.intp)
    slots = np.full(len(w), -1, dtype=np.int32)
    slots[ids] = np.arange(len(ids))
    mask = slots < 0
    unseen = len(w)-len(ids)
    peak = q[:, mask].max(axis=1, initial=0.)
    if method == "mean" and unseen:
        center = np.zeros(w.shape[1])
        for a in range(0, len(w), 4096):
            block = slice(a, a+4096)
            center += w[block][mask[block]].sum(axis=0, dtype=np.float64)
        center /= unseen
    else:
        center = np.empty(0)
    return Query(ids, slots, w[ids], peak, center, unseen)


def conditional(lib, wmax, x, query):
    # Encode a lower bound on the unread partition as one more mass.
    z, r = dense.logits(lib, "fp32", query.sub, x, wmax)
    if query.center.size:
        est = (query.center*x).sum(axis=1)
        est = np.ldexp(np.floor(np.ldexp(est, 110)), -110)
        z = np.column_stack((z, est))
    if lib.masses(*z.shape, z):
        raise ArithmeticError("conditional mass span")
    if query.center.size:
        z[:, -1] *= query.unseen
    z /= z.sum(axis=1, keepdims=True)
    f = 1/(1-np.minimum(r, 16)/32)
    for _ in range(5):
        f *= f
    return z[:, :len(query.ids)], z[:, len(query.ids):].sum(axis=1), f*dense.SLACK, r >= 16


def bounds(lib, wmax, x, y, v, t, mv, query):
    p, rest, fx, bad = conditional(lib, wmax, x, query)
    q, off, fv = mv
    # Validation residual is q (zero at own label) minus off at that label.
    pos = np.column_stack([(p*row[query.ids]).sum(axis=1) for row in q])
    neg = p[:, query.slots[t]]*off
    shift = (y[:, None] == t)*off
    debit = q[:, y].T
    first = pos+shift
    last = first+rest[:, None]*query.peak
    charge = neg+debit
    if not np.isfinite(fv).all():
        raise ArithmeticError("validation radius")
    g = fx[:, None]*fv
    g = (g*g)*dense.SLACK
    down = lambda a: np.nextafter(a, -np.inf)
    up = lambda a: np.nextafter(a, np.inf)
    lo = down(down(first/g)-up(charge*g))
    hi = up(up(last*g)-down(charge/g))
    if query.unseen:
        lo = np.minimum(lo, down(down(shift/g)-up(debit*g)))
        hi = np.maximum(hi, up(up((query.peak+shift)*g)-down(debit/g)))
    h, dh = dense.features(x, v)
    corners = [a*b for a in (down(h-dh), up(h+dh)) for b in (lo, hi)]
    lower, upper = down(np.minimum.reduce(corners)), up(np.maximum.reduce(corners))
    lower[bad], upper[bad] = -np.inf, np.inf
    return lower, upper


def screen(lib, wmax, x, y, v, t, cuts, mv, query):
    flags, masks = [], []
    for sl in chunks(len(y)):
        lo, hi = bounds(lib, wmax, x[sl], y[sl], v, t, mv, query)
        answer, pending = dense.decide(lo, lo, hi, cuts)
        flags.append(answer)
        masks.append(pending)
    return np.concatenate(flags), np.concatenate(masks)


def initial(flags, pending, query):
    return dict(ids=len(query.ids), omitted=query.unseen, mean_rows=int(bool(query.center.size)),
                payload_bytes=sum(a.nbytes for a in query[:-1]),
                gathered_bytes=query.sub.nbytes, mean_bytes=query.center.nbytes,
                pending_sha256=dense.flags_hash(pending), early_sha256=dense.flags_hash(flags),
                early_yes=flags.sum(axis=(0, 1)).tolist(),
                early_no=(~pending & ~flags).sum(axis=(0, 1)).tolist(),
                pending_pairs=pending.sum(axis=(0, 1)).tolist(),
                pending_rows=pending.any(axis=1).sum(axis=0).tolist())


def counts(lib, data, k, answer=None):
    w, x, y, v, t, cuts = data
    wmax = dense.max_norm(w)
    mv = dense.masses(lib, "fp64", w, v, t, wmax)
    previous = None
    result = {}
    for method in ORDER[1:]:
        query = prepare(method, w, y, t, mv, k)
        flags, pending = screen(lib, wmax, x, y, v, t, cuts, mv, query)
        if answer is not None:
            passed(flags, pending, answer)
        stats = initial(flags, pending, query)
        if previous is not None:
            before, after = previous.any(axis=1), pending.any(axis=1)
            stats.update(new_pairs=(previous & ~pending).sum(axis=(0, 1)).tolist(),
                         lost_pairs=(~previous & pending).sum(axis=(0, 1)).tolist(),
                         new_rows=(before & ~after).sum(axis=0).tolist(),
                         lost_rows=(~before & after).sum(axis=0).tolist())
        previous = pending
        result[method] = stats
    return result


def run(lib, data, method, k, answer, check):
    w, x, y, v, t, cuts = data
    n, c, q = len(x), len(w), len(t)
    start = perf_counter()
    wmax = dense.max_norm(w)
    setup = perf_counter()
    mv = dense.masses(lib, "fp64", w, v, t, wmax)
    valid = perf_counter()
    query = prepare(method, w, y, t, mv, k) if method != "dense" else None
    built = perf_counter()
    if query:
        flags, pending = screen(lib, wmax, x, y, v, t, cuts, mv, query)
    else:
        flags = np.zeros((n, q, cuts.shape[1]), dtype=bool)
        pending = np.ones_like(flags)
    if check:
        passed(flags, pending, answer)
    first = pending.copy()
    rows = np.flatnonzero(pending.any(axis=(1, 2)))
    split = perf_counter()
    for sl in chunks(len(rows)):
        idx = rows[sl]
        mx = dense.masses(lib, "fp32", w, x[idx], y[idx], wmax)
        a, mask = dense.decide(*dense.score(mx, mv, y[idx], t, *dense.features(x[idx], v)), cuts)
        if check:
            passed(a, mask, answer[idx])
        flags[idx] = np.where(pending[idx], a, flags[idx])
        pending[idx] &= mask
        del mx
    wide = np.flatnonzero(pending.any(axis=(1, 2)))
    last = perf_counter()
    extra = dict(rational=0, decimal=0)
    for sl in chunks(len(wide)):
        idx = wide[sl]
        mx = dense.masses(lib, "fp64", w, x[idx], y[idx], wmax)
        a, mask = dense.decide(*dense.score(mx, mv, y[idx], t, *dense.features(x[idx], v)), cuts)
        if check:
            passed(a, mask, answer[idx])
        flags[idx] = np.where(pending[idx], a, flags[idx])
        pending[idx] &= mask
        del mx
        for row, j, z in np.argwhere(pending[idx]):
            i = idx[row]
            flags[i, j, z], mode = dense.exact_pair(w, x[i], v[j], int(y[i]), int(t[j]), cuts[j, z])
            extra[mode] += 1
    end = perf_counter()
    if not np.array_equal(flags, answer):
        raise AssertionError("final decision")
    probes = len(query.ids) if query else 0
    mean = int(bool(query and query.center.size))
    additional = sum(extra.values())+int(c > 256)*extra["rational"]
    # A wide tie after a directed audit costs two products per side.
    stages = dict(norm=setup-start, validation=valid-setup, build=built-valid,
                  screen=split-built, full32=last-split, wide_and_exact=end-last, total=end-start)
    report = dict(flags_sha256=dense.flags_hash(flags), accepts=flags.sum(axis=0).tolist(),
                  full32=len(rows), full32_sha256=dense.flags_hash(first),
                  full64=len(wide), full64_sha256=dense.flags_hash(wide.astype("<i8")),
                  exact=extra, candidate_probes=n*probes, repeated_probes=len(rows)*probes,
                  extra_mean_dots=n*mean, added_vectors=mean*(c-probes),
                  norm_bytes=8, validation_bytes=sum(a.nbytes for a in mv),
                  query_bytes=sum(a.nbytes for a in query[:-1]) if query else 0,
                  row_products=n*(probes+mean)+(q+len(rows)+len(wide)+2*additional)*c)
    ms = {key: 1000*z for key, z in stages.items()}
    ms["wall"] = 1000*(perf_counter()-start)
    return report, ms


def benchmark(lib, data, k, repeats):
    ref = dense.execute(lib, "fp64", *data)
    answer = ref["flags"]
    covered = counts(lib, data, k, answer)
    if data[-1].shape[1] != 2 or not (data[-1][:, 1] > 0).all():
        raise ValueError("need the two-cutoff public panel")
    positive = (*data[:-1], data[-1][:, 1:])
    records = {}
    for j in range(repeats+1):
        i = j % len(ORDER)
        for method in ORDER[i:]+ORDER[:i]:
            ledger, times = run(lib, positive, method, k, answer[:, :, 1:], not j)
            if not j:
                records[method] = dict(ledger=ledger, samples_ms=[])
                if method in covered and ledger["full32"] != covered[method]["pending_rows"][1]:
                    raise AssertionError("initial reread count changed")
            elif records[method]["ledger"] != ledger:
                raise AssertionError("different decision or repair ledger")
            else:
                records[method]["samples_ms"].append(times)
    for rec in records.values():
        samples = rec["samples_ms"]
        rec["medians_ms"] = {key: median(x[key] for x in samples) for key in samples[0]}
    return dict(reference_sha256=dense.flags_hash(answer), reference_pending=int(ref["pending"].sum()),
                reference_ms=ref["ms"], screen=covered, positive_only=records)


def test(lib):
    rng = np.random.default_rng(3669)
    stats = dict(bounds=0, decisions=0, exact_ties=0, banks=0)
    for rep in range(9):
        c = (8, 4, 1, 2, 7, 9, 18, 16, 13)[rep]
        w = (rng.integers(-5, 6, (c, 16))/8).astype(np.float32)
        x = (rng.integers(-3, 4, (6, 16))/4).astype(np.float32)
        v = (rng.integers(-3, 4, (2, 16))/4).astype(np.float32)
        y = rng.integers(0, c, len(x))
        t = rng.integers(0, c, len(v))
        k = min(2, c)
        x[0] = 0
        if rep == 0:
            w.fill(0)
            w[1, :2] = 1, 2
            x.fill(0)
            x[:, 0] = 1
            v.fill(0)
            v[:, :2] = [[1, 1], [-1, -1]]
            y.fill(2)
            t.fill(0)
            k = 1
        elif rep <= 3:
            w.fill(0)
            v.fill(0)
            v[:, 0] = 1, -1
            x.fill(0)
            x[:3, 0] = -1, 0, 1
            t.fill(0)
            y.fill(c-1)
        dense.validate(w, x, y)
        dense.validate(w, v, t)
        base = np.array([-1/4, 0., 1/8, 1/4])
        cuts = np.tile(np.concatenate([np.nextafter(base, -np.inf), base, np.nextafter(base, np.inf)]),
                       (len(v), 1))
        truth = np.empty((len(y), len(t), cuts.shape[1]), dtype=bool)
        encl = {}
        for i in range(len(x)):
            for j in range(len(v)):
                a, b, h = dense.exact_products(w, x[i], v[j])
                args = a, b, int(y[i]), int(t[j]), h
                blo, bhi = score_bounds(*args, 128)
                encl[i, j] = blo, bhi
                for z, val in enumerate(cuts[j]):
                    cut = F(float(val))
                    if blo > cut or bhi <= cut:
                        truth[i, j, z] = blo > cut
                    else:
                        truth[i, j, z] = exact_decision(*args, cut)
                    stats["exact_ties"] += int(blo == cut == bhi)
        wmax = dense.max_norm(w)
        mv = dense.masses(lib, "fp64", w, v, t, wmax)
        for method in ORDER:
            if method != "dense":
                query = prepare(method, w, y, t, mv, k)
                lo, hi = bounds(lib, wmax, x, y, v, t, mv, query)
                for key, (blo, bhi) in encl.items():
                    assert F(float(lo[key])) <= blo <= bhi <= F(float(hi[key]))
                    stats["bounds"] += 1
                if rep == 0:
                    stats[method] = [lo[0, 0].item(), hi[0, 0].item()]
            report, _ = run(lib, (w, x, y, v, t, cuts), method, k, truth, True)
            stats["decisions"] += truth.size
            stats["banks"] += 1
        if rep == 0:
            assert stats["mean"][1] < 1/8 < stats["pooled"][1]
        counts(lib, (w, x, y, v, t, cuts), k, truth)
    return stats


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lib", type=Path, required=True)
    p.add_argument("--trace", type=Path)
    p.add_argument("--counts", action="store_true")
    p.add_argument("--self-test", action="store_true")
    p.add_argument("--cap", type=int, default=512)
    p.add_argument("--repeats", type=int, default=4)
    opt = p.parse_args()
    lib = dense.load_kernel(opt.lib)
    if opt.self_test:
        print(json.dumps(test(lib), sort_keys=True))
        return
    if not opt.trace or opt.repeats <= 0:
        p.error("need a public trace and positive repetitions")
    data, meta = dense.trace_data(opt.trace)
    meta.update(numpy=np.__version__, python=platform.python_version(), cap=opt.cap,
                lib_sha256=dense.digest(opt.lib), sources={p.name: dense.digest(p) for p in
                [Path(__file__), Path(dense.__file__), Path(__file__).with_name("tc_strict_dot.cpp"),
                 Path(__file__).with_name("replay_tc_t2_reuse.py")]})
    if opt.counts:
        meta["unchecked_screen"] = counts(lib, data, opt.cap)
    else:
        meta.update(benchmark(lib, data, opt.cap, opt.repeats))
    print(json.dumps(meta, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
