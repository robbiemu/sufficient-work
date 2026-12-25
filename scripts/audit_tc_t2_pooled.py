#!/usr/bin/env python3
"""Cold class-probe lower bounds and same-budget controls for T2.

An oracle reveals H, validation residuals and labels, with arbitrary independent
finite completions of the unread *candidate logits*. Its advice excludes norms,
a normalizer, cross-candidate relations and the kernel's input/span promises.
Charge a distinct candidate/class pair once. The 4096 policy must decide within
that many distinct probes or take a full scan. This diagnostic times no method.
"""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import platform

import numpy as np

import exact_tc_t2_fallback as exact
import replay_tc_t2_certified as dense
import replay_tc_t2_means as means
import replay_tc_t2_reuse as reuse

TOP, CAP, SEED, TILE = 512, 4096, 48261, 16


def down(x):
    return np.nextafter(x, -np.inf)


def up(x):
    return np.nextafter(x, np.inf)


def residuals(mv, t):
    """Validation r = q - e_t, with the negative entry computed as -Q."""
    q, off, fv = mv
    if not np.isfinite(fv).all():
        raise ArithmeticError("validation radius")
    # Keep even the candidate zero-radius factor and the final screen slack.
    # fv includes the actual validation logit radius and reduction allowance.
    f = up(dense.SLACK*fv)
    g = up(up(f*f)*dense.SLACK)
    lo, hi = down(q / g[:, None]), up(q * g[:, None])
    idx = np.arange(len(t)), t
    lo[idx], hi[idx] = -up(off*g), -down(off/g)
    if not (np.isfinite(lo) & np.isfinite(hi) & (lo <= hi)).all():
        raise ArithmeticError("invalid validation interval")
    return lo, hi


def signs(lo, hi, y, left, right, tau):
    """Certified negative/positive b_s = H (r_s - r_y) - tau for one query.

    Factor as H (r_s - (r_y + tau/H)). Enclose the shared threshold once
    per candidate. Comparing residual endpoints avoids rounding a subtraction
    for every class. Use ordinary four-corner intervals if H can be zero.
    """
    crossing = (left <= 0) & (right >= 0)
    a = tau / np.where(crossing, 1., left)
    b = tau / np.where(crossing, 1., right)
    lower = down(lo[y] + down(np.minimum(a, b)))
    upper = up(hi[y] + up(np.maximum(a, b)))
    neg, pos = hi < lower[:, None], lo > upper[:, None]
    rev = right < 0
    neg[rev], pos[rev] = pos[rev], neg[rev]
    for i in np.flatnonzero(crossing):
        d = down(lo - hi[y[i]]), up(hi - lo[y[i]])
        corners = [h*z for h in (left[i], right[i]) for z in d]
        neg[i] = up(np.maximum.reduce(corners)) < tau
        pos[i] = down(np.minimum.reduce(corners)) > tau
    # The two residuals here are identical, even for y=t. At zero, neither
    # sign holds and this is a known zero, separate from unresolved signs.
    idx = np.arange(len(y)), y
    neg[idx], pos[idx] = tau > 0, tau < 0
    return neg, pos


def mandatory(x, y, v, t, cuts, mv, truth, pool):
    """Union adverse classes across all queries for each candidate and cut."""
    lo, hi = residuals(mv, t)
    n, q, levels = truth.shape
    c = lo.shape[1]
    counts = np.zeros((n, levels), np.int64)
    missing = np.zeros_like(counts)
    accept_need = np.zeros_like(counts)
    totals = np.zeros((levels, 4), np.int64)
    for sl in reuse.chunks(n):
        h, dh = dense.features(x[sl], v)
        left, right = down(h-dh), up(h+dh)
        for k in range(levels):
            union = np.zeros((len(y[sl]), c), bool)
            accepts = np.zeros_like(union)
            for j in range(q):
                tau = cuts[j, k]
                neg, pos = signs(lo[j], hi[j], y[sl], left[:, j], right[:, j], tau)
                # The score minus tau is sum_s p_s b_s. Increasing one
                # unread logit makes its probability approach one. A strict
                # adverse coefficient then reverses this exact flag.
                need = np.where(truth[sl, j, k, None], neg, pos)
                union |= need
                accepts |= neg & truth[sl, j, k, None]
                totals[k] += (np.count_nonzero(neg), np.count_nonzero(pos),
                              len(y[sl]) if tau == 0 else 0, np.count_nonzero(need))
            counts[sl, k] = union.sum(axis=1)
            accept_need[sl, k] = accepts.sum(axis=1)
            missing[sl, k] = counts[sl, k] - union[:, pool.ids].sum(axis=1)
    return counts, missing, accept_need, totals


def floor_report(k, truth, counts, missing, accept_need, totals, pool, pending, ledger, cap):
    n, q = truth.shape[:2]
    c, p = len(pool.slots), len(pool.ids)
    neg, pos, zero_y, adverse = map(int, totals[k])
    rows, outside = counts[:, k], missing[:, k]
    has_accept = truth[:, :, k].any(axis=1)
    deferred = pending[:, :, k].any(axis=1)
    forced = rows > cap
    if ((outside > 0) & ~deferred).any():
        raise AssertionError("pooled screen skipped a mandatory class")
    if p <= cap and (forced & ~deferred).any():
        raise AssertionError("pooled screen beat the cap floor")
    cold = int(rows.sum())
    capped = int(np.where(forced, c, rows).sum())
    fixed = int((outside > 0).sum())
    return dict(negative=neg, positive=pos, known_zero_y=zero_y,
                unresolved_other=n*q*c-neg-pos-zero_y, adverse_before_union=adverse,
                mandatory_by_candidate=rows.tolist(), outside_pool_by_candidate=outside.tolist(),
                mandatory_distinct=cold, mandatory_beyond_pool=int(outside.sum()),
                candidates_with_accept=int(has_accept.sum()), forced_at_cap=int(forced.sum()),
                forced_with_accept=int((forced & has_accept).sum()),
                forced_by_accepts_alone=int((accept_need[:, k] > cap).sum()),
                forced_without_accept=int((forced & ~has_accept).sum()),
                cap_distinct_floor=capped, pooled_pending=int(deferred.sum()),
                pooled_pending_forced_at_cap=int((forced & deferred).sum()),
                pooled_pending_forced_by_ids=fixed,
                pooled_fixed_ids_distinct_floor=n*p+fixed*(c-p),
                pooled_charged_above_cold=ledger["candidate_charged"]-cold,
                pooled_distinct_above_cold=ledger["candidate_distinct"]-cold,
                pooled_distinct_above_cap=ledger["candidate_distinct"]-capped,
                pooled_charged_above_cap=ledger["candidate_charged"]-capped)


def query_for(w, q, ids):
    ids = np.sort(np.asarray(ids, dtype=np.intp))
    slots = np.full(len(w), -1, dtype=np.int32)
    slots[ids] = np.arange(len(ids))
    peak = q.max(axis=1, where=(slots < 0)[None, :], initial=0.)
    return means.Query(ids, slots, w[ids], peak, np.empty(0), len(w)-len(ids))


def controls(w, y, t, mv, top):
    base = means.prepare("probe", w, y, t, mv, top)
    pool = means.prepare("pooled", w, y, t, mv, top)
    if not np.array_equal(np.union1d(base.ids, y), pool.ids):
        raise AssertionError("pooled IDs differ from base plus labels")
    q = mv[0]
    other = np.flatnonzero(base.slots < 0)
    size = len(pool.ids)-len(base.ids)
    rank = np.lexsort((other, -q[:, other].max(axis=0)))
    uniform = np.random.default_rng(SEED).choice(other, size, replace=False)
    return dict(probe=base, pooled=pool,
                validation=query_for(w, q, np.concatenate((base.ids, other[rank[:size]]))),
                uniform=query_for(w, q, np.concatenate((base.ids, uniform))))


class Gather:
    """Expose an already computed subset to the unmodified screen guard."""

    def __init__(self, lib, z):
        self.masses = lib.masses
        self.z = z

    def head(self, wide, n, c, d, w, x, out):
        if wide or (n, c) != self.z.shape:
            raise AssertionError("unexpected cached head request")
        out[:] = self.z
        return 0


def pooled_views(lib, data, wmax, mv, base, pool):
    """Same physical pooled probes, conditioning on either subset of extras.

    Omission restores a class to the unseen set, including its peak. Group
    by own extra ID so each means.bounds call uses one ordinary query bank.
    """
    w, x, y, v, t, cuts = data
    result = {key: (np.zeros((len(y), *cuts.shape), bool), np.zeros((len(y), *cuts.shape), bool))
              for key in ("pooled", "own_only", "others_only")}
    extra = np.where(base.slots[y] < 0, y.astype(np.intp), -1)
    for label in np.unique(extra):
        rows = np.flatnonzero(extra == label)
        own, others = base, pool
        if label >= 0:
            own = query_for(w, mv[0], np.append(base.ids, label))
            others = query_for(w, mv[0], pool.ids[pool.ids != label])
        for sl in reuse.chunks(len(rows)):
            idx = rows[sl]
            z, _ = dense.logits(lib, "fp32", pool.sub, x[idx], wmax)
            for key, query in (("pooled", pool), ("own_only", own), ("others_only", others)):
                cached = Gather(lib, z[:, pool.slots[query.ids]])
                lo, hi = means.bounds(cached, wmax, x[idx], y[idx], v, t, mv, query)
                flags, pending = result[key]
                flags[idx], pending[idx] = dense.decide(lo, lo, hi, cuts)
    return result


def full32(lib, data, wmax, mv, needed, truth):
    """One offline shared pass. Only pending flags can incur a repair charge."""
    w, x, y, v, t, cuts = data
    flags = np.zeros_like(truth)
    pending = np.ones_like(truth)
    for sl in reuse.chunks(len(needed)):
        idx = needed[sl]
        mx = dense.masses(lib, "fp32", w, x[idx], y[idx], wmax)
        scored = dense.score(mx, mv, y[idx], t, *dense.features(x[idx], v))
        flags[idx], pending[idx] = dense.decide(*scored, cuts)
        del mx
    reuse.passed(flags, pending, truth)
    return flags, pending


def ledger(query, flags, pending, repair, ref):
    """One counterfactual standalone call per cut, with pooled rereads charged."""
    truth = ref["flags"]
    reuse.passed(flags, pending, truth)
    low, ambiguous = repair
    wide = pending & ambiguous
    final = np.where(wide, truth, np.where(pending, low, flags))
    if not np.array_equal(truth, final):
        raise AssertionError("wrong repaired flags")
    n, q, levels = final.shape
    c, p = len(query.slots), len(query.ids)
    by_cut = []
    for k in range(levels):
        rows = int(pending[:, :, k].any(axis=1).sum())
        idx = np.flatnonzero(wide[:, :, k].any(axis=1))
        exact_calls = int((wide[:, :, k] & ref["pending"][:, :, k]).sum())
        if c > 256 and exact_calls:
            raise ArithmeticError("unaccounted wide exact repair")
        candidate = n*p + (rows+len(idx)+exact_calls)*c
        validation = (q+exact_calls)*c
        by_cut.append(dict(flags_sha256=dense.flags_hash(final[:, :, k:k+1]),
                           full32=rows, full64=len(idx), exact=exact_calls,
                           full32_sha256=dense.flags_hash(pending[:, :, k:k+1]),
                           full64_sha256=dense.flags_hash(idx.astype("<i8")),
                           candidate_probes=n*p, repeated_probes=rows*p,
                           candidate_distinct=n*p+rows*(c-p), candidate_charged=candidate,
                           validation_charged=validation, row_products=candidate+validation))
    # Bytes are for the physical bank. Temporary projected views and audit
    # workspace are outside this counterfactual product ledger.
    return dict(physical_ids_sha256=dense.flags_hash(query.ids.astype("<i8")),
                **means.initial(flags, pending, query), by_cut=by_cut)


def attribution(screens, rows):
    pending = {key: mask.any(axis=1) if rows else mask for key, (_, mask) in screens.items()}
    gain = pending["probe"] & ~pending["pooled"]
    own, others = ~pending["own_only"], ~pending["others_only"]

    def count(mask):
        return mask.reshape(-1, mask.shape[-1]).sum(axis=0).tolist()

    return dict(gain=count(gain), lost=count(~pending["probe"] & pending["pooled"]),
                only_own_suffices=count(gain & own & ~others),
                only_others_suffice=count(gain & ~own & others),
                either_suffices=count(gain & own & others),
                neither_suffices=count(gain & ~own & ~others))


def compare(lib, data, top, cap):
    w, x, y, v, t, cuts = data
    n, c, q = len(x), len(w), len(t)
    ref = dense.execute(lib, "fp64", *data)
    truth = ref["flags"]
    if c > 256 and ref["pending"].any():
        raise ArithmeticError("expected separated public FP64 reference")
    wmax = dense.max_norm(w)
    mv = dense.masses(lib, "fp64", w, v, t, wmax)
    queries = controls(w, y, t, mv, top)
    base, pool = queries["probe"], queries["pooled"]
    if len(pool.ids) > cap:
        raise ValueError("pooled query exceeds the policy cap")
    screens = pooled_views(lib, data, wmax, mv, base, pool)
    for key, query in queries.items():
        if key != "pooled":
            screens[key] = means.screen(lib, wmax, x, y, v, t, cuts, mv, query)
    needed = np.flatnonzero(np.logical_or.reduce([m.any(axis=(1, 2)) for _, m in screens.values()]))
    repair = full32(lib, data, wmax, mv, needed, truth)
    reports = {key: ledger(queries.get(key, pool), *screen, repair, ref)
               for key, screen in screens.items()}
    evidence = mandatory(x, y, v, t, cuts, mv, truth, pool)
    floors = [floor_report(k, truth, *evidence, pool, screens["pooled"][1],
                           reports["pooled"]["by_cut"][k], cap) for k in range(cuts.shape[1])]
    # The reference supplies FP64 repairs. The two ablations project the very
    # same physical pool. No additional candidate head products in either case.
    costs = dict(reference_fp64=(n+q)*c, reference_exact=2*c*sum(ref["repairs"].values()),
                 validation_fp64=q*c, screens_fp32=n*sum(len(b.ids) for b in queries.values()),
                 union_full32=len(needed)*c)
    return dict(top_per_query=top, cap=cap, uniform_seed=SEED, tile=TILE,
                reference_sha256=dense.flags_hash(truth), reference_pending=int(ref["pending"].sum()),
                accepts_by_query=truth.sum(axis=0).tolist(),
                audit=dict(products=costs, row_products=sum(costs.values()), norm_scans=2),
                screen=reports, added_ids=len(pool.ids)-len(base.ids),
                candidates_with_own_extra=int((base.slots[y] < 0).sum()),
                pooled_gains_by_row=attribution(screens, True),
                pooled_gains_by_pair=attribution(screens, False), floor_by_cut=floors)


def coefficient_signs(b, y, t, h, tau):
    """Tiny independent check by integer exponential intervals and grouping."""
    r, dl, du = exact._residuals(b, t, 192)
    out = []
    for s in range(len(b)):
        corners = [h*(a-z)/d-tau for a in r[s] for z in r[y] for d in (dl, du)]
        if min(corners) > 0:
            out.append(1)
        elif max(corners) < 0:
            out.append(-1)
        else:
            # Check a claimed exact zero after multiplying through by Z_v.
            groups = {}
            for k, exp in enumerate(b):
                a = h*((k == s)-(s == t)-(k == y)+(y == t))-tau
                groups[exp] = groups.get(exp, 0)+a
            assert not any(groups.values())
            out.append(0)
    return np.array(out)


def check_small(lib, data, top, cap, stats):
    w, x, y, v, t, cuts = data
    dense.validate(w, x, y)
    dense.validate(w, v, t)
    report = compare(lib, data, top, cap)
    wmax = dense.max_norm(w)
    mv = dense.masses(lib, "fp64", w, v, t, wmax)
    lo, hi = residuals(mv, t)
    h, dh = dense.features(x, v)
    truth = np.zeros((len(x), *cuts.shape), bool)
    needed = np.zeros((len(x), cuts.shape[1], len(w)), bool)
    for j in range(len(t)):
        for k, tau in enumerate(cuts[j]):
            neg, pos = signs(lo[j], hi[j], y, down(h[:, j]-dh[:, j]), up(h[:, j]+dh[:, j]), tau)
            cut = F(float(tau))
            for i in range(len(x)):
                a, b, dot = dense.exact_products(w, x[i], v[j])
                args = a, b, int(y[i]), int(t[j]), dot, cut
                truth[i, j, k] = exact.exact_decision(*args)
                exact_sign = coefficient_signs(b, int(y[i]), int(t[j]), dot, cut)
                assert (exact_sign[neg[i]] == -1).all() and (exact_sign[pos[i]] == 1).all()
                assert exact_sign[y[i]] == int(tau < 0)-int(tau > 0)
                needed[i, k] |= neg[i] if truth[i, j, k] else pos[i]
                stats["coefficient_checks"] += len(w)
                stats["ties"] += int(exact.exact_tie(*args))
    assert dense.flags_hash(truth) == report["reference_sha256"]
    stats["exact_decisions"] += truth.size
    queries = controls(w, y, t, mv, top)
    pool = queries["pooled"]
    for k, floor in enumerate(report["floor_by_cut"]):
        assert floor["mandatory_by_candidate"] == needed[:, k].sum(axis=1).tolist()
        assert floor["outside_pool_by_candidate"] == needed[:, k, pool.slots < 0].sum(axis=1).tolist()
    for key in ("pooled", "own_only", "others_only"):
        flags, mask = np.empty_like(truth), np.empty_like(truth)
        for i, label in enumerate(y):
            base = queries["probe"].ids
            ids = pool.ids
            if key == "own_only":
                ids = np.union1d(base, [label])
            elif key == "others_only":
                ids = np.union1d(base, pool.ids[pool.ids != label])
            query = query_for(w, mv[0], ids)
            sl = slice(i, i+1)
            flags[sl], mask[sl] = means.screen(lib, wmax, x[sl], y[sl], v, t, cuts, mv, query)
        assert dense.flags_hash(flags) == report["screen"][key]["early_sha256"]
        assert dense.flags_hash(mask) == report["screen"][key]["pending_sha256"]
        stats["projection_checks"] += truth.size
    for k, entry in enumerate(report["screen"]["pooled"]["by_cut"]):
        single = (*data[:-1], cuts[:, k:k+1])
        replay, _ = means.run(lib, single, "pooled", top, truth[:, :, k:k+1], True)
        for key in ("row_products", "flags_sha256", "full32", "full64", "full32_sha256",
                    "full64_sha256", "candidate_probes", "repeated_probes"):
            assert replay[key] == entry[key]
        stats["ledger_checks"] += 1
    return report


def test(lib):
    stats = dict(coefficient_checks=0, exact_decisions=0, ties=0, projection_checks=0, ledger_checks=0)
    x = np.zeros((4, 16), np.float32)
    x[:, 0] = [1, -1, 0, 1]
    x[3, 1] = 1
    v = x[[0, 1, 3]]
    v[2, 1] = -1
    levels = np.array([-.75, -.25, .25, .75])
    cuts = np.tile(np.r_[0., np.nextafter(levels, -np.inf), levels,
                         np.nextafter(levels, np.inf)], (len(v), 1))
    for c in (1, 4):
        data = np.zeros((c, 16), np.float32), x, np.arange(4) % c, v, np.arange(3) % c, cuts
        check_small(lib, data, 1, c, stats)

    # Nonuniform exact tie and neighboring represented cutoffs.
    w = np.eye(4, 16, dtype=np.float32)
    x = np.zeros((3, 16), np.float32)
    x[:, 1] = [-1-2.**-10, -1, -1+2.**-10]
    x[:, 2], x[:, 4] = -1, x[:, 1]-1
    v = np.zeros((1, 16), np.float32)
    v[0, [1, 3, 4]] = [-1, -1, 1]
    cuts = np.array([[np.nextafter(.25, 0.), .25, np.nextafter(.25, 1.)]])
    data = w, x, np.zeros(3, int), v, np.ones(1, int), cuts
    tie = check_small(lib, data, 1, 4, stats)
    assert tie["reference_pending"] >= 3 and tie["accepts_by_query"] == [[2, 1, 1]]

    # Four rejecting queries, each with just two adverse classes at zero.
    # The common class is 1 and the second classes are 2,3,4,5.
    w = np.zeros((8, 16), np.float32)
    w[1, 1] = 2
    w[np.arange(2, 6), np.arange(2, 6)] = 1
    x = np.eye(1, 16, dtype=np.float32)
    v = np.eye(4, 16, 2, dtype=np.float32)
    v[:, :2] = 1
    data = w, x, np.array([7]), v, np.zeros(4, int), np.tile([0., .25], (4, 1))
    example = check_small(lib, data, 1, 3, stats)
    zero, positive = example["floor_by_cut"]
    assert zero["adverse_before_union"] == 8 and zero["mandatory_distinct"] == 5
    assert zero["mandatory_beyond_pool"] == 4 and zero["forced_at_cap"] == 1
    assert positive["mandatory_distinct"] == 1 and positive["forced_at_cap"] == 0
    for j, row in enumerate(v):
        a, b, h = dense.exact_products(w, x[0], row)
        assert not exact.exact_decision(a, b, 7, 0, h, 0)
        for s in (1, j+2):
            changed = a.copy()
            changed[s] = 8
            assert exact.exact_decision(changed, b, 7, 0, h, 0)
    stats["union_witness"] = dict(before=8, distinct=5, cap=3, flips=8)

    # Keep all validation logits unchanged, but concentrate the candidate on
    # class 1. Every other class, including y, is adverse at the positive cut.
    w[1, :2] = [8, -6]
    accept = check_small(lib, data, 1, 3, stats)
    floor = accept["floor_by_cut"][1]
    assert floor["mandatory_distinct"] == 7 and floor["forced_by_accepts_alone"] == 1
    assert accept["accepts_by_query"] == [[1, 1]]*4
    # Four equal peaks outside the base. The lowest ID breaks the tie.
    assert accept["screen"]["validation"]["physical_ids_sha256"] == dense.flags_hash(
        np.array([0, 1, 2], dtype="<i8"))
    stats["accept_witness"] = dict(distinct=7, cap=3, accepts=4)

    rng = np.random.default_rng(6948)
    w, x, v = [rng.integers(-4, 5, (n, 16)).astype(np.float32)/4 for n in (13, TILE+1, 4)]
    data = w, x, np.arange(len(x)) % 8, v, np.array([1, 5, 1, 3]), np.tile([0., .125, -.25], (4, 1))
    panel = check_small(lib, data, 1, len(w), stats)
    assert panel["added_ids"] > 0
    assert len({panel["screen"][m]["ids"] for m in ("pooled", "validation", "uniform")}) == 1
    assert stats["ties"]
    return stats


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lib", type=Path, required=True)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--trace", type=Path)
    mode.add_argument("--self-test", action="store_true")
    opt = p.parse_args()
    if not __debug__:
        p.error("enable assertions")
    dense.CHUNK = reuse.BLOCK = TILE
    lib = dense.load_kernel(opt.lib)
    if opt.self_test:
        result = dict(self_test=test(lib))
    else:
        data, meta = dense.trace_data(opt.trace)
        if data[-1].shape != (4, 2) or (data[-1][:, 0] != 0).any() or not (data[-1][:, 1] > 0).all():
            p.error("need the public two-cut panel")
        del meta["common_validation_ms"]
        result = dict(**meta, **compare(lib, data, TOP, CAP))
    deps = ("replay_tc_t2_means.py", "replay_tc_t2_certified.py", "replay_tc_t2_reuse.py",
            "replay_tc_t2_ranked.py", "replay_tc_t2_signs.py", "exact_tc_t2_signs.py",
            "tc_strict_dot.cpp", "audit_tc_t2_cutoff.py",
            "exact_tc_t2_sparse_ties.py", "exact_tc_t2_fallback.py", "audit_tc_t2_rational_ties.py")
    result.update(script_sha256=dense.digest(Path(__file__)), lib_sha256=dense.digest(opt.lib),
                  sources={name: dense.digest(Path(dense.__file__).with_name(name)) for name in deps},
                  numpy=np.__version__, python=platform.python_version())
    print(json.dumps(result, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
