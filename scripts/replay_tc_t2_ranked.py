#!/usr/bin/env python3
"""Strict zero-cutoff replay with a reusable ranked candidate tail. See tc-ranked-tail.md."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
from statistics import median
from time import perf_counter
from typing import NamedTuple

import numpy as np

from exact_tc_t2_fallback import exact_decision
from replay_tc_t2_certified import (CHUNK, SLACK, digest, exact_products, execute, flags_hash,
                                    load_kernel, logits, max_norm, trace_data, validate)
from replay_tc_t2_signs import feature_signs, multiplier


class Cache(NamedTuple):
    anchor: np.ndarray
    total: np.ndarray
    off: np.ndarray
    factor: np.ndarray
    ids: np.ndarray
    top: np.ndarray
    first: np.ndarray
    mass: np.ndarray


class Query(NamedTuple):
    q: np.ndarray
    off: np.ndarray
    factor: np.ndarray
    first: np.ndarray
    mass: np.ndarray
    ids: np.ndarray
    slots: np.ndarray
    sub: np.ndarray


def probabilities(lib, w, x, y, wmax):
    p, radius = logits(lib, "fp64", w, x, wmax)
    anchor = p.max(axis=1)
    if lib.masses(len(p), len(w), p):
        raise ArithmeticError("logit span exceeds polynomial domain")
    total = p.sum(axis=1)
    p[np.arange(len(y)), y] = 0
    p /= total[:, None]
    return p, anchor, total, p.sum(axis=1), multiplier(radius)**2


def blocks(tail):
    # Removed entries are zero padding. Partition only at the leading rank
    # of each block. The order inside the rest of a block is immaterial.
    c = tail.shape[1]
    starts = (1 << np.arange(c.bit_length())) - 1
    tail.partition(c-1-starts[::-1], axis=1)
    descending = tail[:, ::-1]
    return descending[:, starts], np.add.reduceat(descending, starts, axis=1)


def build_cache(lib, w, x, y, wmax, k):
    if not 1 <= k < len(w):
        raise ValueError("expected 1 <= k < classes")
    n, b = len(x), len(w).bit_length()
    cache = Cache(np.empty(n), np.empty(n), np.empty(n), np.empty(n),
                  np.empty((n, k), np.int32), np.empty((n, k)), np.empty((n, b)), np.empty((n, b)))
    for i in range(0, n, CHUNK):
        sl = slice(i, i+CHUNK)
        p, cache.anchor[sl], cache.total[sl], cache.off[sl], cache.factor[sl] = probabilities(
            lib, w, x[sl], y[sl], wmax)
        ids = cache.ids[sl]
        ids[:] = np.argpartition(p, -k, axis=1)[:, -k:]
        cache.top[sl] = np.take_along_axis(p, ids, axis=1)
        np.put_along_axis(p, ids, 0., axis=1)
        cache.first[sl], cache.mass[sl] = blocks(p)
        del p
    return cache


def build_query(lib, w, v, t, wmax, cap):
    if not 0 <= cap < len(w):
        raise ValueError("expected 0 <= cap < classes")
    q, _, _, off, factor = probabilities(lib, w, v, t, wmax)
    t = t.astype(np.intp, copy=False)
    top = np.argpartition(q, -cap, axis=1)[:, -cap:].ravel() if cap else t[:0]
    ids = np.unique(np.concatenate((t, top)))
    slots = np.full(len(w), -1, dtype=np.int32)
    slots[ids] = np.arange(len(ids))
    tail = q.copy()
    tail[:, ids] = 0
    return Query(q, off, factor, *blocks(tail), ids, slots, w[ids])


def inspect(lib, cache, query, x, y, t, wmax):
    # The reader receives just the gathered head, never the full candidate logits.
    pos, neg = np.empty((len(x), len(t))), np.empty((len(x), len(t)))
    for i in range(0, len(x), CHUNK):
        sl = slice(i, i+CHUNK)
        z, _ = logits(lib, "fp64", query.sub, x[sl], wmax)
        anchored = np.column_stack((z, cache.anchor[sl]))
        if (z.max(axis=1) > cache.anchor[sl]).any() or lib.masses(*anchored.shape, anchored):
            raise ArithmeticError("incompatible cached anchor")
        p = anchored[:, :-1] / cache.total[sl, None]
        p[query.ids == y[sl, None]] = 0
        ids, heavy = cache.ids[sl], cache.top[sl]
        slots = query.slots[ids]
        row, col = np.nonzero(slots >= 0)
        if not np.array_equal(p[row, slots[row, col]], heavy[row, col]):
            raise ArithmeticError("inconsistent recomputed probability")
        outside = np.where(slots < 0, heavy, 0.)
        for j, q in enumerate(query.q):
            pos[sl, j] = (p*q[query.ids]).sum(axis=1) + (outside*q[ids]).sum(axis=1)
        neg[sl] = p[:, query.slots[t]]*query.off + query.q[:, y[sl]].T*cache.off[sl, None]
    guard = (cache.factor[:, None]*query.factor)**2 * SLACK
    return pos, neg, guard


def upper(cache, query, *, single=False):
    if single:
        return np.minimum(cache.first[:, :1]*query.mass.sum(axis=1),
                          cache.mass.sum(axis=1, keepdims=True)*query.first[:, 0])
    return np.minimum(cache.first[:, None, :]*query.mass,
                      cache.mass[:, None, :]*query.first).sum(axis=2)


def screen(h, same, terms, tail):
    pos, neg, guard = terms
    positive = pos > neg*guard
    negative = (pos+tail)*guard < neg
    return np.where(h == 0, 0, np.where(same | positive, h > 0, np.where(negative, h < 0, -1))).astype(np.int8)


def coverage(done, truth, shortcut, h):
    active = done & ~shortcut
    return dict(early_pairs=int(done.sum()), early_rows=int(done.all(axis=1).sum()),
                early_accept=int((done & truth).sum()), early_reject=int((done & ~truth).sum()),
                early_by_query=done.sum(axis=0).tolist(), early_accept_by_query=(done & truth).sum(axis=0).tolist(),
                beyond_shortcuts=int(active.sum()), positive_alignment=int((active & (truth == (h > 0))).sum()),
                negative_alignment=int((active & (truth != (h > 0))).sum()), early_mask_sha256=flags_hash(done))


def trial(lib, data, cache, wmax, cap, truth, norm_ms, cache_ms):
    w, x, y, v, t, cuts = data
    start = perf_counter()
    query = build_query(lib, w, v, t, wmax, cap)
    built = perf_counter()
    h, same = feature_signs(x, v), y[:, None] == t
    terms = inspect(lib, cache, query, x, y, t, wmax)
    flags = screen(h, same, terms, upper(cache, query))
    done = flags >= 0
    rows = np.flatnonzero(~done.all(axis=1))
    split = perf_counter()
    if len(rows):
        xx, yy = (x, y) if len(rows) == len(x) else (x[rows], y[rows])
        fallback = execute(lib, "fp32", w, xx, yy, v, t, cuts)
        flags[rows] = np.where(done[rows], flags[rows], fallback["flags"][:, :, 0])
        pending, repairs, ms = fallback["pending"][:, :, 0], fallback["repairs"], fallback["ms"]
    else:
        pending, repairs, ms = np.zeros((0, len(t)), bool), dict(decimal=0, rational=0), {}
    end = perf_counter()

    # Coverage-only ablation and correctness checks are outside both timers.
    peak = screen(h, same, terms, upper(cache, query, single=True))
    peak_done = peak >= 0
    if (not np.array_equal(flags, truth) or not np.array_equal(peak[peak_done], truth[peak_done])
            or (len(rows) and not np.array_equal(fallback["flags"][:, :, 0], truth[rows]))):
        raise AssertionError(("decision differs from guarded FP64", cap))
    n, c, q, m = len(x), len(w), len(v), len(query.ids)
    wide = int(pending.any(axis=1).sum())
    # A wide rational repair tries the two directed audit products first.
    extra = repairs["decimal"] + (1 + int(c > 256))*repairs["rational"]
    candidate = n*m + (len(rows)+wide+extra)*c
    validation = q*c*int(bool(len(rows))) + extra*c
    shortcut = same | (h == 0)
    demand, wide_demand = (~done).sum(axis=0), pending.sum(axis=0)
    ledger = dict(method="ranked", cap=cap, k=cache.ids.shape[1], blocks=cache.mass.shape[1],
                  cache_bytes=sum(a.nbytes for a in cache), norm_bytes=8, cache_rows=n*c,
                  query_state_bytes=sum(a.nbytes for a in query[:-1]), gathered_weight_bytes=query.sub.nbytes,
                  ids=m, ids_sha256=flags_hash(query.ids), probes=n*m, reread_probes=len(rows)*m,
                  requested_probes_by_query=[n*(cap+1)]*q, validation_rows=q*c,
                  validation_products_by_query=[c*(1+int(bool(len(rows))))]*q,
                  maxnorm_scans=1+int(bool(len(rows))), direct_shortcuts=int(shortcut.sum()),
                  same_labels=int(same.sum()), zero_features=int((h == 0).sum()),
                  **coverage(done, truth, shortcut, h), fallback_rows=len(rows),
                  fallback_demand_by_query=demand.tolist(), fallback_product_demand_by_query=(c*demand).tolist(),
                  fallback_pairs_computed=len(rows)*q, full_pairs_skipped=(n-len(rows))*q,
                  wide_rows=wide, wide_pending_by_query=wide_demand.tolist(),
                  wide_product_demand_by_query=(c*wide_demand).tolist(),
                  pending_sha256=flags_hash(pending), exact_repairs=repairs, candidate_products=candidate,
                  validation_fallback=validation, resident_head_products=candidate+q*c+validation,
                  all_head_products=n*c+candidate+q*c+validation,
                  single_block=coverage(peak_done, truth, shortcut, h),
                  dyadic_only=int((done & ~peak_done).sum()), single_only=int((peak_done & ~done).sum()))
    total = norm_ms + cache_ms + 1000*(end-start)
    samples = dict(screen_norm=norm_ms, cache=cache_ms, validation=1000*(built-start), reader=1000*(split-start),
                   screen=1000*(split-built), fallback=1000*(end-split), fallback_norm=ms.get("prepare", 0.),
                   fallback_validation=ms.get("validation", 0.), fallback_head=ms.get("head_and_masses", 0.),
                   fallback_guard=ms.get("score_and_guard", 0.), wide_and_exact=ms.get("fallback", 0.),
                   total=total, resident=total-cache_ms-norm_ms-ms.get("prepare", 0.))
    return ledger, samples


def compare(lib, data, k, caps, repeats, common_ms=0.):
    w, x, y, v, t, cuts = data
    if cuts.shape != (len(t), 1) or np.any(cuts != 0):
        raise ValueError("expected one zero cutoff per query")
    answer = execute(lib, "fp64", *data)
    truth = answer["flags"][:, :, 0]
    records = {}
    for iteration in range(repeats+1):
        start = perf_counter()
        wmax = max_norm(w)
        split = perf_counter()
        cache = build_cache(lib, w, x, y, wmax, k)
        built = perf_counter()
        for cap in (caps if iteration % 2 == 0 else reversed(caps)):
            ledger, samples = trial(lib, data, cache, wmax, cap, truth, 1000*(split-start), 1000*(built-split))
            samples["total_with_input_check"] = samples["total"] + common_ms
            key = f"ranked_{cap}"
            if not iteration:
                records[key] = dict(ledger=ledger, samples_ms=[])
            else:
                if records[key]["ledger"] != ledger:
                    raise AssertionError(("changed screening work", cap))
                records[key]["samples_ms"].append(samples)
        checksum = hashlib.sha256()
        for array in cache:
            checksum.update(array)
        if not iteration:
            frozen = checksum.hexdigest()
        elif checksum.hexdigest() != frozen:
            raise AssertionError("changed candidate summary")
        del cache
    for record in records.values():
        samples = record["samples_ms"]
        record["median_ms"] = {key: median(s[key] for s in samples) for key in samples[0]}
    return dict(flags_sha256=flags_hash(truth), cache_sha256=frozen, pairs=truth.size, accepts=int(truth.sum()),
                rejects=int((~truth).sum()), reference_pending=int(answer["pending"].sum()),
                reference_repairs=answer["repairs"], records=records)


def test(lib):
    rng = np.random.default_rng(2421)
    for c in (2, 3, 9, 31, 32, 33):
        p = rng.integers(0, 16, size=(5, c)).astype(float)
        ordered = np.sort(p, axis=1)[:, ::-1]
        starts = (1 << np.arange(c.bit_length())) - 1
        first, mass = blocks(p)
        assert np.array_equal(first, ordered[:, starts])
        assert np.array_equal(mass, np.add.reduceat(ordered, starts, axis=1))

    checked = 0

    def check(w, x, y, v, t, k, cap):
        nonlocal checked
        validate(w, x, y)
        validate(w, v, t)
        data = w, x, y, v, t, np.zeros((len(t), 1))
        report = compare(lib, data, k, (0, cap), 1)
        expected = np.empty((len(y), len(t)), bool)
        for i, j in np.ndindex(expected.shape):
            a, b, h = exact_products(w, x[i], v[j])
            expected[i, j] = exact_decision(a, b, int(y[i]), int(t[j]), h, 0)
        assert flags_hash(expected) == report["flags_sha256"]
        checked += expected.size
        wm = max_norm(w)
        cache = build_cache(lib, w, x, y, wm, k)
        full, _ = logits(lib, "fp64", w, x, wm)
        p = probabilities(lib, w, x, y, wm)[0]
        for l in (0, cap):
            query = build_query(lib, w, v, t, wm, l)
            probe, _ = logits(lib, "fp64", query.sub, x, wm)
            assert probe.tobytes() == full[:, query.ids].tobytes()
            pos, _, _ = inspect(lib, cache, query, x, y, t, wm)
            direct = np.column_stack([(p*q).sum(axis=1) for q in query.q])
            assert (pos <= direct*SLACK).all()
            for single in (False, True):
                assert (direct <= (pos+upper(cache, query, single=single))*SLACK).all()
        return [report["records"][f"ranked_{l}"]["ledger"] for l in (0, cap)]

    # A strictly better block bound at identical probes. The label is
    # included in the other side's tail, making the relaxation nontrivial.
    w = np.zeros((9, 16), np.float32)
    w[[2, 3], 0], w[[0, 3], 1] = [2.25, 2], [1.25, 2]
    x, v = np.eye(1, 16, dtype=np.float32), np.eye(1, 16, 1, dtype=np.float32)
    x[0, 2] = v[0, 2] = 1
    ranked, _ = check(w, x, np.array([0]), v, np.array([1]), 1, 1)
    assert ranked["dyadic_only"] == ranked["negative_alignment"] == 1

    # Two opposite signs and an exact zero on one repaired row. Reading one
    # more pivot per query discovers the previously omitted positive overlap.
    w = np.zeros((5, 16), np.float32)
    w[[2, 3], 0], w[3, 1] = [5, 4], 4
    v = np.repeat(v, 3, axis=0)
    v[:, 2] = [1, -1, 0]
    labels, plus = check(w, x, np.array([0]), v, np.ones(3, int), 1, 1)
    assert labels["fallback_rows"] == labels["wide_rows"] == labels["exact_repairs"]["rational"] == 1
    assert labels["fallback_demand_by_query"] == [1, 1, 0]
    assert plus["early_rows"] == 1 and plus["early_accept"] == 1
    assert labels["all_head_products"] == 56 and plus["all_head_products"] == 22

    # Each own-label probability rounds to one. Direct off-label sums still
    # separate the two positive components at the allowed logit span.
    w = np.zeros((3, 16), np.float32)
    w[0, 0] = w[1, 1] = 256
    sharp, _ = check(w, x, np.array([0]), v[:1], np.ones(1, int), 1, 1)
    assert sharp["negative_alignment"] == sharp["early_reject"] == 1

    # The distinct-label sign changes at exp(a)=1+sqrt(3) when both logits
    # on class 2 equal a. Fix one and perturb the other by a binary32 step.
    w = np.zeros((3, 16), np.float32)
    w[2, 0] = 1
    a = np.float32(np.log(1 + np.sqrt(3)))
    x = np.zeros((3, 16), np.float32)
    x[:, 0] = [np.nextafter(a, np.float32(0)), a, np.nextafter(a, np.float32(2))]
    loose, near = check(w, x, np.zeros(3, int), x[1:2], np.ones(1, int), 1, 2)
    # The cached tail still includes the label probe in the first case.
    assert loose["fallback_rows"] == loose["wide_rows"] == 1
    assert near["early_accept"] == 2 and near["early_reject"] == 1

    # A final short tile, tied top entries, repeated labels, and opposite H.
    w = rng.integers(-3, 4, (7, 16)).astype(np.float32)/4
    x = rng.integers(-3, 4, (CHUNK+1, 16)).astype(np.float32)/4
    x[0] = 0
    check(w, x, np.arange(len(x)) % len(w), x[1:5], np.array([0, 0, 3, 5]), 2, 3)
    return dict(self_test="passed", exact_pairs=checked, rank_rows=30, seed=2421,
                dyadic_only_witness=ranked["dyadic_only"], shared_repair_rows=labels["fallback_rows"],
                near_accepts=near["early_accept"], near_rejects=near["early_reject"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lib", type=Path, required=True)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--self-test", action="store_true")
    inputs.add_argument("--trace", type=Path)
    parser.add_argument("--offset", type=int, choices=(0, 1), default=0)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("enable assertions")
    lib = load_kernel(args.lib)
    if args.self_test:
        result = test(lib)
    else:
        if args.repeats < 1 or (args.limit is not None and args.limit < 1):
            parser.error("positive repeats and candidate count required")
        if args.trace.name not in ("head_public_code.npz", "head_public_prose.npz"):
            parser.error("expected a pinned public Qwen panel")
        (w, x, y, v, t, _), meta = trace_data(args.trace, args.limit)
        if args.offset:
            ids = [i+args.offset for i in meta["query_ids"]]
            with np.load(args.trace, allow_pickle=False) as f:
                v, t = f["validation_h"][ids], f["validation_labels"][ids]
            start = perf_counter()
            validate(w, v, t)
            meta["common_validation_ms"] += 1000*(perf_counter()-start)
            meta["query_ids"] = ids
        cuts = np.zeros((len(t), 1))
        meta.update(thresholds=cuts.tolist(), cutoff_bits32=[[0]]*len(t), offset=args.offset)
        report = compare(lib, (w, x, y, v, t, cuts), 512, (0, 512), args.repeats, meta["common_validation_ms"])
        result = dict(**meta, **report, chunk=CHUNK, warmups=1, repeats=args.repeats)
    source = Path(__file__)
    result.update(script_sha256=digest(source), dense_sha256=digest(source.with_name("replay_tc_t2_certified.py")),
                  signs_sha256=digest(source.with_name("replay_tc_t2_signs.py")),
                  kernel_sha256=digest(source.with_name("tc_strict_dot.cpp")), binary_sha256=digest(args.lib),
                  numpy=np.__version__, python=platform.python_version())
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
