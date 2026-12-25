#!/usr/bin/env python3
"""Cold sparse sign screen, a resident-normalizer control, and charged full repair."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np

from exact_tc_t2_signs import sign_screen
from replay_tc_t2_certified import (CHUNK, SLACK, digest, execute, features, flags_hash,
                                    load_kernel, logits, max_norm, trace_data)

CAPS = [8, 64, 512]


def integers(x):
    # Stored binary32 |x| >= 2^-32 (unless zero), so this rescaling is exact.
    return list(map(int, np.ldexp(x.astype(np.float64), 55)))


def exact_row(a, b):
    return Fraction(sum(i*j for i, j in zip(a, integers(b), strict=True)), 1 << 110)


def feature_signs(x, v):
    h, radius = features(x, v)
    out = np.sign(h).astype(int)
    for i, j in np.argwhere(np.abs(h) <= radius):
        z = exact_row(integers(x[i]), v[j])
        out[i, j] = int(z > 0) - int(z < 0)
    return out


def cold(lib, w, x, y, v, t, cap):
    start = perf_counter()
    if not 1 <= cap < len(w):
        raise ValueError("expected 1 <= cap < class count")
    wmax = max_norm(w)
    norm_time = perf_counter()-start
    z, r = logits(lib, "fp64", w, v, wmax)
    tables = []
    refined = 0
    for row, error, vec, label in zip(z, r, v, t, strict=True):
        row[label] = -np.inf
        k = min(cap+1, len(w)-1)
        boundary = np.partition(row, -k)[-k]
        possible = np.flatnonzero(row >= np.nextafter(boundary-2*error, -np.inf))
        a = integers(vec)
        tables.append(sorted((-exact_row(a, w[i]), int(i)) for i in possible)[:k])
        refined += len(possible)
    del row, z
    built = perf_counter()
    h = feature_signs(x, v)
    flags = np.full(h.shape, -1, dtype=np.int8)
    probes = np.zeros(len(x), dtype=int)
    for i, (feature, label) in enumerate(zip(x, y, strict=True)):
        seen = {}
        a = None

        def read(index):
            nonlocal a
            if index not in seen:
                if a is None:
                    a = integers(feature)
                seen[index] = exact_row(a, w[index])
            return seen[index]

        for j, table in enumerate(tables):
            answer = sign_screen(len(w), int(h[i, j]), int(label), int(t[j]), table, read)
            if answer is not None:
                flags[i, j] = answer
        probes[i] = len(seen)
    end = perf_counter()
    shortcut = (y[:, None] == t) | (h == 0)
    return flags, probes, dict(validation_refinements=refined, validation_rows=len(v)*len(w)+refined,
                                table_entries=sum(map(len, tables)), direct_shortcuts=int(shortcut.sum()),
                                # IDs fit uint32. Store logits as signed integers in 160 bits
                                # (absolute logit <= 2^34, scaled by 2^110).
                                packed_bytes=24*sum(map(len, tables))), (norm_time, 0., built-start-norm_time, end-built)


def cached_normalizers(lib, w, x, wmax):
    # Cache the maximum, the shifted partition and a multiplicative error factor.
    out = []
    for i in range(0, len(x), CHUNK):
        z, radius = logits(lib, "fp64", w, x[i:i+CHUNK], wmax)
        anchor = z.max(axis=1)
        if lib.masses(len(z), len(w), z):
            raise ArithmeticError("partition outside domain")
        out.append(np.stack([anchor, z.sum(axis=1), multiplier(radius)], axis=1))
    return np.concatenate(out)


def multiplier(radius):
    if (radius > 1e-4).any():
        raise ArithmeticError("expected small FP64 radius")
    # e^r <= 1/(1-r) covers logit error. Same mass and reduction slack as dense.
    return SLACK / (1-radius)


def cached(lib, w, x, y, v, t, cap):
    start = perf_counter()
    wmax = max_norm(w)
    norm_time = perf_counter()-start
    if not 1 <= cap < len(w):
        raise ValueError("expected 1 <= cap < class count")
    t = t.astype(np.intp, copy=False)
    cache = cached_normalizers(lib, w, x, wmax)
    prepared = perf_counter()
    q, radius = logits(lib, "fp64", w, v, wmax)
    if lib.masses(len(q), len(w), q):
        raise ArithmeticError("validation outside domain")
    total = q.sum(axis=1)
    q[np.arange(len(t)), t] = 0
    q /= total[:, None]
    off = q.sum(axis=1)
    fq = multiplier(radius)**2
    # Sorting makes no assumption about the exact order. Bound the entire
    # complement by the largest remaining computed probability times fq.
    ids = np.unique(np.concatenate((np.argpartition(q, -cap, axis=1)[:, -cap:].ravel(), t)))
    sub = w[ids]
    where = np.searchsorted(ids, t)
    mask = np.ones(len(w), dtype=bool)
    mask[ids] = False
    rest = q[:, mask].max(axis=1, initial=0.)
    built = perf_counter()
    h = feature_signs(x, v)
    flags = np.full(h.shape, -1, dtype=np.int8)
    for i in range(0, len(x), CHUNK):
        sl = slice(i, i+CHUNK)
        # The very same FP64 dot, independent of tile and class count, is
        # evaluated again on the union. Append the cached maximum as anchor.
        z, r = logits(lib, "fp64", sub, x[sl], wmax)
        zz = np.column_stack((z, cache[sl, 0]))
        if (z.max(axis=1) > cache[sl, 0]).any() or lib.masses(len(zz), len(ids)+1, zz):
            raise ArithmeticError("incompatible cached anchor")
        p = zz[:, :-1] / cache[sl, 1, None]
        fp = multiplier(r)*cache[sl, 2]
        pos = np.column_stack([(p*row[ids]).sum(axis=1) for row in q])
        neg = p[:, where]*off + q[:, y[sl]].T
        g = fp[:, None]*fq
        # Use the simplex constraint after enclosing the inspected mass.
        # Subtract only a lower bound. A final factor covers comparison rounding.
        seen_lo = np.nextafter(p.sum(axis=1)/(fp*SLACK), -np.inf)
        unseen = np.nextafter(1-seen_lo, np.inf)
        if (unseen < 0).any():
            raise ArithmeticError("invalid probability enclosure")
        positive = pos > neg*g*g*SLACK
        negative = (pos+unseen[:, None]*rest)*g*g*SLACK < neg
        same = y[sl, None] == t
        flags[sl] = np.where(h[sl] == 0, 0, np.where(same | positive, h[sl] > 0,
                                                    np.where(negative, h[sl] < 0, -1)))
    end = perf_counter()
    return flags, np.full(len(x), len(ids)), dict(
        validation_rows=len(v)*len(w), ids=len(ids), cache_rows=len(x)*len(w), cache_bytes=cache.nbytes,
        query_state_bytes=q.nbytes+off.nbytes+fq.nbytes+rest.nbytes+ids.nbytes+where.nbytes,
        gathered_weight_bytes=sub.nbytes, direct_shortcuts=int(((y[:, None] == t) | (h == 0)).sum())
    ), (norm_time, prepared-start-norm_time, built-prepared, end-built)


def compare(lib, data, caps, repeats):
    w, x, y, v, t, _ = data
    cuts = np.zeros((len(v), 1))
    truth = execute(lib, "fp64", w, x, y, v, t, cuts)["flags"][:, :, 0]
    cases = [("dense", 0)] + [(name, k) for k in caps for name in ("cold", "cached")]
    records = {}
    for iteration in range(repeats+1):
        order = iteration % len(cases)
        for name, k in cases[order:] + cases[:order]:
            start = perf_counter()
            if name == "dense":
                flags = np.full(truth.shape, -1, dtype=np.int8)
                probes, setup, times = np.zeros(len(x), int), {}, (0., 0., 0., 0.)
            else:
                flags, probes, setup, times = (cold if name == "cold" else cached)(lib, w, x, y, v, t, k)
            done = flags >= 0
            rows = np.flatnonzero(~done.all(axis=1))
            split = perf_counter()
            if len(rows):
                # Deliberately reread all validation rows and every ambiguous
                # candidate. Charge both the first and any repair products.
                xx, yy = (x, y) if len(rows) == len(x) else (x[rows], y[rows])
                fallback = execute(lib, "fp32", w, xx, yy, v, t, cuts)
                flags[rows] = np.where(done[rows], flags[rows], fallback["flags"][:, :, 0])
                wide = int(fallback["pending"].any(axis=(1, 2)).sum())
                if sum(fallback["repairs"].values()):
                    raise AssertionError("additional repairs need separate accounting")
            else:
                wide = 0
            end = perf_counter()
            if not np.array_equal(flags, truth):
                raise AssertionError((name, k, "wrong sign", np.argwhere(flags != truth)[:2]))
            ledger = dict(method=name, cap=k, **setup, early_pairs=int(done.sum()),
                          beyond_shortcuts=int(done.sum())-setup.get("direct_shortcuts", 0),
                          early_accept=int((done & truth).sum()), early_reject=int((done & ~truth).sum()),
                          full_pairs_skipped=(len(x)-len(rows))*len(v),
                          maxnorm_scans=int(name != "dense")+int(bool(len(rows))),
                          early_by_query=done.sum(axis=0).tolist(), early_rows=len(x)-len(rows),
                          fallback_rows=len(rows), wide_rows=wide, early_mask_sha256=flags_hash(done),
                          probes=int(probes.sum()), reread_probes=int(probes[rows].sum()),
                          fallback_pairs_computed=len(rows)*len(v),
                          candidate_products=int(probes.sum())+(len(rows)+wide)*len(w),
                          validation_fallback=len(v)*len(w) if len(rows) else 0)
            ledger["all_head_products"] = (ledger["candidate_products"] + ledger["validation_fallback"]
                                           + setup.get("validation_rows", 0) + setup.get("cache_rows", 0))
            key = f"{name}_{k}"
            if iteration == 0:
                records[key] = dict(ledger=ledger, samples_ms=[])
            else:
                record = records[key]
                if record["ledger"] != ledger:
                    raise AssertionError("changed screening work")
                norms = 1000*times[0] + (fallback["ms"]["prepare"] if len(rows) else 0.)
                record["samples_ms"].append(dict(partition=1000*times[1], screen_norm=1000*times[0],
                    validation=1000*times[2], screen=1000*times[3], fallback=1000*(end-split),
                    total=1000*(end-start), resident=1000*(end-start-times[1])-norms))
    for record in records.values():
        samples = record["samples_ms"]
        record["median_ms"] = {k: median(s[k] for s in samples) for k in samples[0]}
    return dict(flags_sha256=flags_hash(truth), pairs=truth.size,
                accepts=int(truth.sum()), rejects=int((~truth).sum()), records=records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace", type=Path, required=True)
    parser.add_argument("--lib", type=Path, required=True)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--queries", type=int, choices=(1, 4), default=4)
    parser.add_argument("--caps", type=int, nargs="+", default=CAPS)
    args = parser.parse_args()
    if args.repeats < 1 or min(args.caps) < 1:
        parser.error("positive budgets required")
    data, meta = trace_data(args.trace, args.limit)
    w, x, y, v, t, _ = data
    if max(args.caps) >= len(w):
        parser.error("cap must be smaller than head")
    count = args.queries
    meta.update(query_ids=meta["query_ids"][:count], thresholds=[[0.]]*count, cutoff_bits32=[[0]]*count)
    result = compare(load_kernel(args.lib), (w, x, y, v[:count], t[:count], None), args.caps, args.repeats)
    print(json.dumps(dict(**meta, **result, script_sha256=digest(Path(__file__)),
                          dense_sha256=digest(Path(__file__).with_name("replay_tc_t2_certified.py")),
                          binary_sha256=digest(args.lib), warmups=1, repeats=args.repeats), indent=2))


if __name__ == "__main__":
    main()
