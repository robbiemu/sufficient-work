#!/usr/bin/env python3
"""What can any reader of a fixed pooled set decide?

The only advice is the validation residuals, labels and feature products.
An unread candidate logit may take any finite real value independently.
Compare with the measured masks without reading reference decision flags.
See drafts/tc-mean-screen.md.
"""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import platform

import numpy as np

import audit_tc_t2_pooled as cold
from audit_tc_t2_pooled import down, up
import exact_tc_t2_fallback as exact
import replay_tc_t2_certified as dense
import replay_tc_t2_means as means
import replay_tc_t2_reuse as reuse


def limits(lib, wm, x, y, v, t, mv, bank):
    """Enclose three limiting scores. The first uses the restricted softmax."""
    ids, slots = bank.ids, bank.slots
    if not bank.unseen or (slots[t] < 0).any() or (slots[y] < 0).any():
        raise ValueError("need all label entries and a nonempty complement")
    # Only the candidate normalization is restricted. Zero label slots, full
    # validation off-label sums and the usual error factors still apply.
    reduced = np.ascontiguousarray(mv[0][:, ids]), mv[1], mv[2]
    seen_lo, seen_hi = [], []
    for sl in reuse.chunks(len(x)):
        mx = dense.masses(lib, "fp64", bank.sub, x[sl], slots[y[sl]], wm)
        _, a, b = dense.score(mx, reduced, slots[y[sl]], slots[t], *dense.features(x[sl], v))
        seen_lo.append(a)
        seen_hi.append(b)
    lower, upper = [np.concatenate(seen_lo)], [np.concatenate(seen_hi)]
    # A limit at an unread class is H times its residual minus the offset.
    # The indices attaining these extrema need not be identified.
    lo, hi = cold.residuals(mv, t)
    mask = slots < 0
    h, dh = dense.features(x, v)
    for bound in (np.min, np.max):
        a = down(bound(lo[:, mask], axis=1) - hi[:, y].T)
        b = up(bound(hi[:, mask], axis=1) - lo[:, y].T)
        products = [r*s for r in (down(h-dh), up(h+dh)) for s in (a, b)]
        lower.append(down(np.minimum.reduce(products)))
        upper.append(up(np.maximum.reduce(products)))
    lower, upper = np.stack(lower), np.stack(upper)
    if not (np.isfinite(lower) & np.isfinite(upper) & (lower <= upper)).all():
        raise ArithmeticError("unusable score interval")
    return lower, upper


def classify(lower, upper, cuts):
    # Nonconstant combinations have strictly positive weights on every
    # limiting score. Interval equality by itself cannot prove a flip.
    below = (upper[..., None] < cuts).any(axis=0)
    above = (lower[..., None] > cuts).any(axis=0)
    yes = (lower[..., None] >= cuts).all(axis=0) & above
    no = (upper[..., None] <= cuts).all(axis=0)
    both = below & above
    assert not ((yes & no) | (both & (yes | no))).any()
    return yes, no, both, ~(yes | no | both)


def stats(lib, wm, x, y, v, t, cuts, mv, bank, earlier, pooled):
    flags, pending = means.screen(lib, wm, x, y, v, t, cuts, mv, bank)
    ids_hash = dense.flags_hash(bank.ids.astype("<i8"))
    screen = means.initial(flags, pending, bank)
    if pooled and (earlier["physical_ids_sha256"] != ids_hash or
                   any(earlier[name] != val for name, val in screen.items())):
        raise AssertionError("fixed screen or pooled IDs changed")
    lo, hi = limits(lib, wm, x, y, v, t, mv, bank)
    yes, no, both, unknown = classify(lo, hi, cuts)
    if ((both | (yes & ~flags) | (no & flags)) & ~pending).any():
        raise AssertionError("fixed-bank guard conflicts with limiting scores")
    report = []
    n, p, c = len(x), len(bank.ids), len(bank.slots)
    for k in range(cuts.shape[1]):
        forced = both[:, :, k].any(axis=1)
        unresolved = unknown[:, :, k].any(axis=1) & ~forced
        count = int(forced.sum())
        deferred = pending[:, :, k].any(axis=1)
        # A full read is required by this policy only after the bank.
        report.append(dict(forced=count, unresolved=int(unresolved.sum()),
                           forced_sha256=dense.flags_hash(forced),
                           forced_rows=np.flatnonzero(forced).tolist(),
                           forced_pairs=int(both[:, :, k].sum()),
                           yes=int(yes[:, :, k].sum()), no=int(no[:, :, k].sum()),
                           unresolved_pairs=int(unknown[:, :, k].sum()),
                           avoidable=int((deferred & ~forced & ~unresolved).sum()),
                           bank_reads=n*p, distinct_floor=n*p+count*(c-p),
                           rereading_floor=n*p+count*c))
    return dict(**screen, physical_ids_sha256=ids_hash, by_cut=report), both, unknown


def compare(lib, data, earlier):
    w, x, y, v, t, cuts = data
    wm = dense.max_norm(w)
    mv = dense.masses(lib, "fp64", w, v, t, wm)
    pool = means.prepare("pooled", w, y, t, mv, cold.TOP)
    other = np.flatnonzero(pool.slots < 0)
    rank = np.lexsort((other, -mv[0][:, other].max(axis=0)))
    assert len(pool.ids) < cold.CAP < len(w)
    extra = other[rank[:cold.CAP-len(pool.ids)]]
    more = cold.query_for(w, mv[0], np.r_[pool.ids, extra])
    result = {}
    for name, bank in (("pooled", pool), ("enlarged", more)):
        record, both, unknown = stats(lib, wm, x, y, v, t, cuts, mv, bank,
                                      earlier["screen"]["pooled"], name == "pooled")
        if name == "pooled":
            possible = both | unknown
        elif (both & ~possible).any():
            raise AssertionError("added information created ambiguity")
        result[name] = record
    # The FP32 replay and FP64 diagnostics are separate calls. Count both.
    return dict(screen=result, audit_rows=len(t)*len(w)+2*len(x)*(len(pool.ids)+len(more.ids)),
                norm_scans=1)


def test(lib):
    # Pool {0,one other}. At cutoff 5/8 one unread class of positive
    # coefficient suffices to reverse acceptance when its logit is decreased.
    w = np.zeros((3, 16), dtype=np.float32)
    w[0, 2] = 4
    x, v = np.eye(1, 16, dtype=np.float32), np.eye(1, 16, dtype=np.float32)
    v[0, 1] = 1
    t = y = np.array([0])
    mv = dense.masses(lib, "fp64", w, v, t, 4.)
    bank = means.prepare("pooled", w, y, t, mv, 1)
    assert len(bank.ids) == 2
    a, b = limits(lib, 4., x, y, v, t, mv, bank)
    assert (a[:, 0, 0] <= [.5, 1, 1]).all() and (b[:, 0, 0] >= [.5, 1, 1]).all()
    assert classify(a, b, np.array([[.625]]))[2].item()
    assert exact.exact_decision([0]*3, [0]*3, 0, 0, 1, F(5, 8))
    changed = [0]*3
    changed[int(np.flatnonzero(bank.slots < 0).item())] = -2
    assert all(changed[i] == 0 for i in bank.ids)
    assert not exact.exact_decision(changed, [0]*3, 0, 0, 1, F(5, 8))

    # An unattained endpoint at the cutoff and a constant tie.
    point = np.array([[[.5, .5]], [[1., .5]], [[1., .5]]])
    y0, n0, _, u0 = classify(point, point, np.array([[.5], [.5]]))
    assert y0[0, 0, 0] and n0[0, 1, 0] and not u0.any()
    rng = np.random.default_rng(71267)
    checks = 0
    for _ in range(5):
        w, x, v = [rng.integers(-3, 4, (m, 16)).astype(np.float32)/4 for m in (9, 17, 3)]
        wm = dense.max_norm(w)
        y, t = np.arange(len(x)) % 5, np.array([0, 5, 1])
        mv = dense.masses(lib, "fp64", w, v, t, wm)
        bank = cold.query_for(w, mv[0], np.arange(6))
        lo, hi = limits(lib, wm, x, y, v, t, mv, bank)
        for i, xx in enumerate(x):
            for j, vv in enumerate(v):
                a, b, h = dense.exact_products(w, xx, vv)
                # Approximate each limit by a finite rational completion.
                # A gap >=256 vs the dominant logit bounds the missing mass
                # fraction by 9*2^-256. The residual range is at most 2.
                rows = [a[:6] + [-300]*3]
                for target in (min, max):
                    ind = target(range(6, 9), key=b.__getitem__)
                    rows.append([300 if k == ind else z for k, z in enumerate(a)])
                for r, row in enumerate(rows):
                    l, u = exact.score_bounds(row, b, int(y[i]), int(t[j]), h, 160)
                    slack = 18*abs(h)*F(1, 2**256)
                    assert F(float(lo[r, i, j])) <= l-slack <= u+slack <= F(float(hi[r, i, j]))
                    checks += 1
    return dict(limit_enclosures=checks, tie_cases=2, missing_favorable=1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lib", required=True, type=Path)
    parser.add_argument("--earlier", type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--trace", type=Path)
    mode.add_argument("--self-test", action="store_true")
    opt = parser.parse_args()
    if not __debug__:
        parser.error("run with assertions")
    dense.CHUNK = reuse.BLOCK = cold.TILE
    lib = dense.load_kernel(opt.lib)
    if opt.self_test:
        result = dict(self_test=test(lib))
    else:
        if not opt.earlier:
            parser.error("need pooled audit receipt")
        earlier = json.loads(opt.earlier.read_text())
        data, meta = dense.trace_data(opt.trace)
        del meta["common_validation_ms"]
        if (earlier["script_sha256"] != dense.digest(Path(cold.__file__)) or
                any(meta[k] != earlier[k] for k in meta)):
            raise ValueError("input or source revision differs")
        result = dict(**meta, earlier_sha256=dense.digest(opt.earlier), **compare(lib, data, earlier))
    result.update(script_sha256=dense.digest(Path(__file__)), lib_sha256=dense.digest(opt.lib),
                  pooled_sha256=dense.digest(Path(cold.__file__)), numpy=np.__version__,
                  python=platform.python_version())
    print(json.dumps(result, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
