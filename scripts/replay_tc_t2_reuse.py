#!/usr/bin/env python3
"""T2. Pay for a first panel, then answer a second one without refitting cutoffs.

The first pass emits both decisions and the chosen candidate state. Small cases
compare with exact rational scoring. Wide runs compare every flag with the
guarded FP64 reference. See drafts/tc-online-reuse.md for the arithmetic model.
"""
import argparse
import gzip
import json
from pathlib import Path
import platform
from statistics import median
from time import perf_counter
from typing import NamedTuple

import numpy as np

import replay_tc_t2_certified as dense
from replay_tc_t2_ranked import Cache, Query, upper

ORDER = ("fresh", "compact", "full", "joint")
K = 512
BLOCK = dense.CHUNK


class Panel(NamedTuple):
    v: np.ndarray
    t: np.ndarray
    cuts: np.ndarray


def candidate(lib, w, x, y, wmax):
    """Same products, masses, reduction order and factor as dense.masses(fp32)."""
    p, radius = dense.logits(lib, "fp32", w, x, wmax)
    anchor = p.max(axis=1)
    if lib.masses(*p.shape, p):
        raise ArithmeticError("candidate span")
    if (radius >= 16).any():
        raise ArithmeticError("unsupported candidate radius")
    factor = 1/(1-radius/32)
    for _ in range(5):
        factor *= factor
    total = p.sum(axis=1)
    p[np.arange(len(p)), y] = 0
    off = p.sum(axis=1)/total
    p /= total[:, None]
    return (p, off, dense.SLACK*factor), anchor, total


def pack(mx, anchor, total, k):
    """Consume the first-pass tile after scoring. Own-label entries are zero."""
    p, off, factor = mx
    ids = np.argpartition(p, -k, axis=1)[:, -k:].astype(np.int32)
    top = np.take_along_axis(p, ids, axis=1)
    np.put_along_axis(p, ids, 0., axis=1)
    return Cache(anchor, total, off, factor, ids, top, p.max(axis=1, keepdims=True),
                 p.sum(axis=1, keepdims=True))


def gather(w, mv, t, k):
    q, off, factor = mv
    ids = np.unique(np.concatenate((t.astype(np.intp), np.argpartition(q, -k, axis=1)[:, -k:].ravel())))
    if len(ids) >= 200000:
        raise ValueError("too many gathered classes plus anchor")
    slots = np.full(len(w), -1, dtype=np.int32)
    slots[ids] = np.arange(len(ids))
    tail = q.copy()
    tail[:, ids] = 0
    return Query(q, off, factor, tail.max(axis=1, keepdims=True), tail.sum(axis=1, keepdims=True),
                 ids, slots, w[ids])


def interval(lib, x, y, panel, query, cache, wmax):
    """Enclose a signed score using both signs of H and the omitted overlap."""
    v, t, _ = panel
    z, _ = dense.logits(lib, "fp32", query.sub, x, wmax)
    p = np.column_stack((z, cache.anchor))
    if (z.max(axis=1) > cache.anchor).any() or lib.masses(*p.shape, p):
        raise ArithmeticError("incompatible anchor")
    p = p[:, :-1] / cache.total[:, None]
    p[query.ids == y[:, None]] = 0
    slots = query.slots[cache.ids]
    row, col = np.nonzero(slots >= 0)
    if not np.array_equal(p[row, slots[row, col]], cache.top[row, col]):
        raise ArithmeticError("gathered logits disagree with cache")
    heavy = np.where(slots < 0, cache.top, 0.)
    pos = np.column_stack([(p*q[query.ids]).sum(axis=1) + (heavy*q[cache.ids]).sum(axis=1)
                           for q in query.q])
    pos += (y[:, None] == t) * cache.off[:, None] * query.off
    neg = p[:, query.slots[t]]*query.off + query.q[:, y].T*cache.off[:, None]
    tail = upper(cache, query, single=True)
    g = (cache.factor[:, None]*query.factor)**2 * dense.SLACK
    down = lambda a: np.nextafter(a, -np.inf)
    up = lambda a: np.nextafter(a, np.inf)
    lo = down(down(pos/g) - up(neg*g))
    hi = up(up(up(pos+tail)*g) - down(neg/g))
    h, dh = dense.features(x, v)
    corners = [a*b for a in (down(h-dh), up(h+dh)) for b in (lo, hi)]
    return down(np.minimum.reduce(corners)), up(np.maximum.reduce(corners))


def chunks(n):
    for start in range(0, n, BLOCK):
        yield slice(start, min(n, start+BLOCK))


def passed(flags, mask, truth):
    if ((flags != truth) & ~mask).any():
        raise AssertionError("incorrect decision before repair")


def solve(lib, w, x, y, panel, truth, wmax, k, write=None, saved=None, check=False):
    """Warm-up validates initial flags. Timed repair replaces only unresolved flags."""
    v, t, cuts = panel
    n, c, q = len(x), len(w), len(t)
    building = saved is None
    compact = not building and write == "compact"
    if not building and write not in ("compact", "full"):
        raise ValueError("no cache for this reader")
    start = perf_counter()
    mv = dense.masses(lib, "fp64", w, v, t, wmax)
    query = gather(w, mv, t, k) if compact else None
    ready = perf_counter()
    out, masks, state = [], [], []
    cache_time = 0.
    for j, sl in enumerate(chunks(n)):
        xx, yy = x[sl], y[sl]
        if compact:
            lo, hi = interval(lib, xx, yy, panel, query, saved[j], wmax)
            decision, mask = dense.decide(lo, lo, hi, cuts)
        else:
            if building:
                mx, anchor, total = candidate(lib, w, xx, yy, wmax)
            else:
                mx = saved[j]
            decision, mask = dense.decide(*dense.score(mx, mv, yy, t, *dense.features(xx, v)), cuts)
            if building and write:
                tick = perf_counter()
                state.append(pack(mx, anchor, total, k) if write == "compact" else mx)
                cache_time += perf_counter()-tick
            del mx
        out.append(decision)
        masks.append(mask)
    flags, pending = np.concatenate(out), np.concatenate(masks)
    if check:
        passed(flags, pending, truth)
    first = pending.copy()
    split = perf_counter()
    rows = np.flatnonzero(pending.any(axis=(1, 2))) if compact else np.empty(0, int)
    # The same validation masses and maximum norm are still resident.
    for sl in chunks(len(rows)):
        ids = rows[sl]
        mx = dense.masses(lib, "fp32", w, x[ids], y[ids], wmax)
        fixed, mask = dense.decide(*dense.score(mx, mv, y[ids], t, *dense.features(x[ids], v)), cuts)
        if check:
            passed(fixed, mask, truth[ids])
        flags[ids] = np.where(pending[ids], fixed, flags[ids])
        pending[ids] &= mask
    wide = np.flatnonzero(pending.any(axis=(1, 2)))
    narrow_end = perf_counter()
    repairs = dict(decimal=0, rational=0)
    for sl in chunks(len(wide)):
        ids = wide[sl]
        mx = dense.masses(lib, "fp64", w, x[ids], y[ids], wmax)
        fixed, mask = dense.decide(*dense.score(mx, mv, y[ids], t, *dense.features(x[ids], v)), cuts)
        if check:
            passed(fixed, mask, truth[ids])
        flags[ids] = np.where(pending[ids], fixed, flags[ids])
        pending[ids] &= mask
        for a, b, u in np.argwhere(pending[ids]):
            i = ids[a]
            flags[i, b, u], mode = dense.exact_pair(w, x[i], v[b], int(y[i]), int(t[b]), cuts[b, u])
            repairs[mode] += 1
    end = perf_counter()
    if not np.array_equal(flags, truth):
        raise AssertionError("different cutoff decisions")
    per_side = sum(repairs.values()) + (c > 256)*repairs["rational"]
    probes = len(query.ids) if compact else 0
    candidate_rows = n*int(building)+len(rows)+len(wide)+per_side
    if state and any(a.base is not None for tile in state for a in tile):
        raise AssertionError("unaccounted backing storage")
    ledger = dict(flags_sha256=dense.flags_hash(flags), accepts=flags.sum(axis=0).tolist(),
                  initial_accept=(flags & ~first).sum(axis=0).tolist(),
                  initial_reject=(~flags & ~first).sum(axis=0).tolist(),
                  initial_pending_sha256=dense.flags_hash(first), pending_by_cut=first.sum(axis=(0, 1)).tolist(),
                  pending_rows_by_cut=first.any(axis=1).sum(axis=0).tolist(),
                  initial_missing_rows=int(first.any(axis=(1, 2)).sum()), full32_rereads=len(rows),
                  wide_rereads=len(wide), repair=repairs, exact_calls=per_side,
                  retained_bytes=sum(a.nbytes for tile in state for a in tile), ids=probes,
                  probes=n*probes, duplicate_probes=len(rows)*probes, candidate_head=n*probes+candidate_rows*c,
                  validation_head=(q+per_side)*c, validation_bytes=sum(a.nbytes for a in (query or mv)),
                  gathered_bytes=query.sub.nbytes if compact else 0)
    ms = dict(validation=ready-start, initial=split-ready-cache_time, extra_cache=cache_time,
              narrow=narrow_end-split, wide=end-narrow_end, total=end-start)
    return state, ledger, {key: 1000*z for key, z in ms.items()}


def joined(panels):
    return Panel(*(np.concatenate(parts) for parts in zip(*panels, strict=True)))


def run(lib, w, x, y, panels, answers, method, k, warm):
    refs = [np.concatenate(answers, axis=1)] if method == "joint" else answers
    start = perf_counter()
    bound = dense.max_norm(w)
    tasks = [joined(panels)] if method == "joint" else panels
    setup = 1000*(perf_counter()-start)
    cache = None
    ledgers = []
    times = dict(setup=setup)
    for i, (batch, ref) in enumerate(zip(tasks, refs, strict=True)):
        form = method if method in ("compact", "full") else None
        built, ledger, phases = solve(lib, w, x, y, batch, ref, bound, k, form, cache, warm)
        if not i and form:
            cache = built
        ledgers.append(ledger)
        times.update({f"call{i}_{name}": val for name, val in phases.items()})
    times["total"] = setup + sum(times[f"call{i}_total"] for i in range(len(tasks)))
    # Includes inter-call bookkeeping and result auditing. No file I/O.
    times["wall"] = 1000*(perf_counter()-start)
    work = dict(calls=ledgers, norm_scans=1, norm_bytes=8, cache_bytes=ledgers[0]["retained_bytes"],
                head_products=sum(l["candidate_head"]+l["validation_head"] for l in ledgers))
    return work, times


def compare(lib, w, x, y, panels, k, repeats, answers=None):
    if not 1 <= k < len(w) or len(panels) != 2 or repeats < 1:
        raise ValueError("need a valid cap, two panels and a positive repeat count")
    if answers is None:
        answers = [dense.execute(lib, "fp64", w, x, y, *panel)["flags"] for panel in panels]
    records = {}
    for rep in range(repeats+1):
        shift = rep % len(ORDER)
        for method in ORDER[shift:]+ORDER[:shift]:
            work, sample = run(lib, w, x, y, panels, answers, method, k, not rep)
            if not rep:
                records[method] = dict(ledger=work, samples_ms=[])
            else:
                if records[method]["ledger"] != work:
                    raise AssertionError("screening work changed")
                records[method]["samples_ms"].append(sample)
    for r in records.values():
        samples = r["samples_ms"]
        r["median_ms"] = {name: median(s[name] for s in samples) for name in samples[0]}
    return dict(records=records, flags_sha256=[dense.flags_hash(a) for a in answers],
                pairs_per_call=[a.shape[0]*a.shape[1] for a in answers],
                comparisons=sum(a.size for a in answers), repeats=repeats, warmups=1, k=k)


def specifications(filename):
    domain = {"head_public_code.npz": "qwen_code", "head_public_prose.npz": "qwen_prose"}[filename]
    with gzip.open(dense.ROOT / "artifacts/tc_t_shared_spark.json.gz") as stream:
        rows = json.load(stream)["staged"][domain]
    if rows[0]["kind"] != "setup" or rows[0]["trace"] != filename:
        raise ValueError("unexpected staged trace")
    with gzip.open(dense.ROOT / "artifacts/tc_t_precision_spark.json.gz") as stream:
        original = json.load(stream)["dense"][domain]
    for offset in (0, 48):
        spec, = [z for z in rows if z.get("method") == "dense" and z["q"] == 4
                 and z["offset"] == offset and z["cut"] == ".90"]
        words = {tuple(z["thresholds"]) for z in original if z.get("q") == 4 and z["trace"] == filename
                 and z["offset"] == offset and z["cut"] == ".90"}
        if words != {tuple(spec["thresholds"])}:
            raise ValueError("threshold sources disagree")
        yield offset, spec


def replay(lib, path, repeats):
    (w, x, y, v, t, cuts), meta = dense.trace_data(path)
    with np.load(path, allow_pickle=False) as f:
        queries, labels = f["validation_h"], f["validation_labels"]
    panels, plans = [], []
    for offset, spec in specifications(path.name):
        ids = spec["query_ids"]
        if ids != [offset//12 + j for j in (0, 12, 24, 36)]:
            raise ValueError("different validation parents")
        thresholds = np.column_stack((np.zeros(4), spec["thresholds"]))
        if not np.array_equal(thresholds.astype(np.float32), thresholds) or not np.isfinite(thresholds).all():
            raise ValueError("need finite stored cutoff words")
        if not offset:
            if not np.array_equal(cuts, thresholds) or meta["query_ids"] != ids:
                raise ValueError("different first panel")
        else:
            v, t = queries[ids], labels[ids]
            start = perf_counter()
            dense.validate(w, v, t)
            meta["common_validation_ms"] += 1000*(perf_counter()-start)
        panels.append(Panel(v, t, thresholds))
        plans.append(dict(offset=offset, query_ids=ids, thresholds=thresholds.tolist(),
                          cutoff_bits32=thresholds.astype(np.float32).view(np.uint32).tolist()))
    for name in ("query_ids", "thresholds", "cutoff_bits32"):
        del meta[name]
    return dict(**meta, panels=plans, **compare(lib, w, x, y, panels, K, repeats))


def test(lib):
    from fractions import Fraction as F
    from exact_tc_t2_fallback import exact_decision, score_bounds

    for name in ("head_public_code.npz", "head_public_prose.npz"):
        assert [s["query_ids"] for _, s in specifications(name)] == [[0, 12, 24, 36], [4, 16, 28, 40]]
    rng = np.random.default_rng(9073)
    checks = calls = rereads = exact = 0

    def check(w, x, y, first, second, k):
        nonlocal checks, calls, rereads, exact
        dense.validate(w, x, y)
        wmax = dense.max_norm(w)
        answers = []
        for v, t, cuts in (first, second):
            dense.validate(w, v, t)
            mv = dense.masses(lib, "fp64", w, v, t, wmax)
            query = gather(w, mv, t, k)
            truth = np.empty((len(x), *cuts.shape), dtype=bool)
            for sl in chunks(len(x)):
                mx, anchor, total = candidate(lib, w, x[sl], y[sl], wmax)
                ref = dense.masses(lib, "fp32", w, x[sl], y[sl], wmax)
                assert all(np.array_equal(a, b) for a, b in zip(mx, ref, strict=True))
                cache = pack(mx, anchor, total, k)
                lo, hi = interval(lib, x[sl], y[sl], Panel(v, t, cuts), query, cache, wmax)
                for r, row in enumerate(x[sl]):
                    i = sl.start+r
                    for j, val in enumerate(v):
                        a, b, h = dense.exact_products(w, row, val)
                        terms = a, b, int(y[i]), int(t[j]), h
                        left, right = score_bounds(*terms, 144)
                        assert F(float(lo[r, j])) <= left <= right <= F(float(hi[r, j]))
                        checks += 1
                        for u, cut in enumerate(cuts[j]):
                            truth[i, j, u] = exact_decision(*terms, F(float(cut)))
                            calls += 1
            answers.append(truth)
        result = compare(lib, w, x, y, (first, second), k, 1, answers)
        later = result["records"]["compact"]["ledger"]["calls"][1]
        rereads += later["full32_rereads"]
        exact += later["repair"]["rational"]

    # Flat head gives ties of both signs. Test adjacent binary64 cutoffs.
    w = np.zeros((4, 16), np.float32)
    x = np.eye(3, 16, dtype=np.float32)
    x[:, 0] = [1, -1, 0]
    v = x[:1].copy()
    t = np.ones(1, dtype=np.int64)
    zero = Panel(v, t, np.zeros((1, 3)))
    for z in (-.25, .25):
        cuts = np.array([[np.nextafter(z, -np.inf), z, np.nextafter(z, np.inf)]])
        check(w, x, np.zeros(3, int), zero, Panel(v, t, cuts), 3)
    assert exact and rereads
    w = rng.integers(-4, 5, (9, 16)).astype(np.float32)/4
    x = rng.integers(-4, 5, (BLOCK+1, 16)).astype(np.float32)/4
    y = np.arange(len(x)) % len(w)
    cuts = np.array([[0., .125], [0., -.25], [0., .5]])
    for k in (1, 4, 8):
        check(w, x, y, Panel(x[:3], y[:3], cuts), Panel(x[4:7], y[[3, 3, 1]], cuts), k)
    return dict(seed=9073, score_intervals=checks, exact_comparisons=calls,
                compact_reread_rows=rereads, compact_rational_repairs=exact)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lib", type=Path, required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--self-test", action="store_true")
    source.add_argument("--trace", type=Path)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if not __debug__ or args.repeats < 3:
        parser.error("enable assertions and use at least three repeats")
    lib = dense.load_kernel(args.lib)
    result = test(lib) if args.self_test else replay(lib, args.trace, args.repeats)
    deps = ("replay_tc_t2_ranked.py", "replay_tc_t2_certified.py", "replay_tc_t2_signs.py", "tc_strict_dot.cpp",
            "audit_tc_t2_cutoff.py", "exact_tc_t2_sparse_ties.py", "exact_tc_t2_fallback.py",
            "audit_tc_t2_rational_ties.py")
    result.update(script_sha256=dense.digest(Path(__file__)), binary_sha256=dense.digest(args.lib),
                  dependencies_sha256={n: dense.digest(Path(__file__).with_name(n)) for n in deps},
                  numpy=np.__version__, python=platform.python_version())
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
