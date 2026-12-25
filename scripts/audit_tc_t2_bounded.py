#!/usr/bin/env python3
"""Finite witness pairs with fixed pooled rows, validation logits and head norm.

The measured head is BF16-exact. The alternative heads are allowed to be
rational. This is an offline information test before any full candidate reads.
"""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import platform

import numpy as np

import audit_tc_t2_extrema as limits
import audit_tc_t2_pooled as cold
import exact_tc_t2_fallback as exact
import replay_tc_t2_certified as dense
import replay_tc_t2_means as means
import replay_tc_t2_reuse as reuse


def dictionaries(mv, bank):
    """Prefix sums of sorted, unseen validation masses, in both orders."""
    q = mv[0]
    outside = np.flatnonzero(bank.slots < 0)
    if not outside.size:
        raise ValueError("empty complement")
    ordered = []
    for row in q:
        ids = outside[np.argsort(row[outside], kind="stable")]
        qr = row[ids]
        ordered.append((ids, qr, np.r_[0., qr.cumsum()], np.r_[0., qr[::-1].cumsum()]))
    return ordered


def prepare(lib, wm, x, y, levels, bank):
    """Positive candidate weights for the bank and both target logits."""
    z, r = dense.logits(lib, "fp64", bank.sub, x, wm)
    if (r >= 16).any() or (levels < 0).any() or (levels > 100).any():
        raise ArithmeticError("bad radius or level")
    z = np.column_stack([z, -levels, levels])
    if lib.masses(*z.shape, z):
        raise ArithmeticError("target span")
    low, high = z[:, -2], z[:, -1]
    observed = z[:, :-2].sum(axis=1)
    z[np.arange(len(y)), bank.slots[y]] = 0.
    off = z[:, :-2].sum(axis=1)
    f = 1/(1-r/32)
    for _ in range(5):
        f *= f
    return z[:, :-2], low, high, off, f*dense.SLACK, observed


def target_bounds(z, low, high, off, fx, observed, y, bank, mv, j, t, order, h, dh, tau):
    """One feasible pair of assignments. Rounded sorting affects only choice.

    Give the first k unseen IDs (ordered by validation residual) one common
    logit and the rest the other one, then swap. No exact split is required.
    """
    q, offq, fv = mv
    _, qr, before, after = order
    n = len(qr)
    ry = np.where(y == t, -offq[j], q[j, y])
    safe_h = np.where(np.abs(h) < 2.**-64, 1., h)
    k = np.searchsorted(qr, ry + tau/safe_h)
    shift = (y == t)*offq[j]
    seen = (z*q[j, bank.ids]).sum(axis=1)
    ft = z[:, bank.slots[t]]*offq[j]
    g = fx*fv[j]
    g *= g
    g *= dense.SLACK
    if not np.isfinite(g).all():
        raise ArithmeticError("missing weight guard")
    boxes = []
    for first, second in ((low, high), (high, low)):
        extra = k*first + (n-k)*second
        denom = observed + extra
        mass = off + extra
        pos = (seen + before[k]*first + after[n-k]*second + shift*mass)/denom
        neg = (ft + q[j, y]*mass)/denom
        a = cold.down(cold.down(pos/g)-cold.up(neg*g))
        b = cold.up(cold.up(pos*g)-cold.down(neg/g))
        corners = [u*v for u in (cold.down(h-dh), cold.up(h+dh)) for v in (a, b)]
        left, right = cold.down(np.minimum.reduce(corners)), cold.up(np.maximum.reduce(corners))
        if not (np.isfinite(left) & np.isfinite(right) & (left <= right)).all():
            raise ArithmeticError("invalid box")
        boxes.append((left, right))
    return boxes, k


def witnesses(lib, wm, data, mv, bank, levels, tiny=False):
    w, x, y, v, t, cuts = data
    if (bank.slots[t] < 0).any() or (bank.slots[y] < 0).any():
        raise ValueError("need all labels")
    order = dictionaries(mv, bank)
    both = np.zeros((len(x), *cuts.shape), bool)
    evidence = {}
    checked = 0
    for sl in reuse.chunks(len(y)):
        h, dh = dense.features(x[sl], v)
        args = prepare(lib, wm, x[sl], y[sl], levels[sl], bank)
        for j, tt in enumerate(t):
            for c, tau in enumerate(cuts[j]):
                boxes, k = target_bounds(*args, y[sl], bank, mv, j, tt, order[j], h[:, j], dh[:, j], tau)
                (a, b), (e, f) = boxes
                mask = ((b < tau) & (e > tau)) | ((f < tau) & (a > tau))
                both[sl, j, c] = mask
                if mask.any() and str(c) not in evidence:
                    u = int(np.flatnonzero(mask)[0])
                    i = sl.start+u
                    evidence[str(c)] = dict(candidate=i, query=j, level=int(levels[i]),
                                            first_group=int(k[u]), tau=float(tau),
                                            boxes=[[float(a[u]), float(b[u])], [float(e[u]), float(f[u])]])
                if tiny:
                    for u, xx in enumerate(x[sl]):
                        i = sl.start+u
                        logits, val, prod = dense.exact_products(w, xx, v[j])
                        ids = order[j][0]
                        for sign, (lower, upper) in zip((-1, 1), boxes, strict=True):
                            val0 = sign*int(levels[i])
                            for l, idx in enumerate(ids):
                                logits[idx] = val0 if l < k[u] else -val0
                            l, r = exact.score_bounds(logits, val, int(y[i]), int(tt), prod, 144)
                            assert F(float(lower[u])) <= l <= r <= F(float(upper[u]))
                            checked += 1
    return both, evidence, checked


def check_original(lib, wm, w, features):
    largest = 0.
    for sl in reuse.chunks(len(features)):
        z, rad = dense.logits(lib, "fp64", w, features[sl], wm)
        maximum = cold.up(np.max(np.abs(z), axis=1)+rad).max()
        if not maximum <= 128:
            raise ArithmeticError("original logit outside the promised range")
        largest = max(largest, float(maximum))
    return largest


def audit(lib, data, prev):
    from tc_t2_geometry import geometry
    w, x, y, v, t, cuts = data
    levels, max_id, summary = geometry(lib, w, x, v)
    wm = dense.max_norm(w)
    largest = check_original(lib, wm, w, np.vstack([x, v]))
    mv = dense.masses(lib, "fp64", w, v, t, wm)
    pool = means.prepare("pooled", w, y, t, mv, cold.TOP)
    source = prev["screen"]["pooled"]
    if source["physical_ids_sha256"] != dense.flags_hash(pool.ids.astype("<i8")):
        raise ValueError("pooled set changed")
    bank = cold.query_for(w, mv[0], np.union1d(pool.ids, [max_id]))
    both, evidence, _ = witnesses(lib, wm, data, mv, bank, levels)
    cases = []
    for k, old in enumerate(source["by_cut"]):
        forced = both[:, :, k].any(axis=1)
        earlier = np.zeros(len(x), bool)
        earlier[old["forced_rows"]] = True
        if (forced & ~earlier).any() or old["unresolved_pairs"]:
            raise AssertionError("new ambiguity outside sharp set")
        rows = np.flatnonzero(forced)
        cases.append(dict(forced_pairs=int(both[:, :, k].sum()), forced=len(rows),
                          prior_pairs=old["forced_pairs"], prior=old["forced"],
                          forced_sha256=dense.flags_hash(forced),
                          missing=np.flatnonzero(earlier & ~forced).tolist(),
                          witness=evidence.get(str(k))))
    products = dict(original=(len(x)+len(v))*len(w), validation=len(v)*len(w),
                    candidate=len(x)*len(bank.ids))
    return dict(max_id=max_id, original_abs_upper=largest, inspected=len(bank.ids),
                old_ids=len(pool.ids), geometry=summary, levels=levels.tolist(),
                head_products_outside_geometry=products, extra_norm_scans=1, by_cut=cases)


def test(lib):
    rng = np.random.default_rng(64592)
    checked = ambiguous = 0
    for n in (3, 6, 17, 41):
        w, x, v = [rng.integers(-3, 4, (m, 16)).astype(np.float32)/4 for m in (n, 17, 3)]
        x[0] = 0.
        x[1] = -v[0]
        x[2] = v[0]
        y = np.arange(len(x)) % 2
        t = np.array([0, 0, 1])
        cuts = np.tile([-.5, 0., .25], (len(v), 1))
        wm = dense.max_norm(w)
        mv = dense.masses(lib, "fp64", w, v, t, wm)
        bank = cold.query_for(w, mv[0], np.arange(n//2+1))
        lev = rng.integers(0, 25, len(x))
        lev[:3] = [0, 100, 100]
        flags, _, count = witnesses(lib, wm, (w, x, y, v, t, cuts), mv, bank, lev, True)
        checked += count
        ambiguous += int(flags.sum())
    return dict(boxes=checked, ambiguous=ambiguous, seed=64592)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lib", type=Path, required=True)
    parser.add_argument("--earlier", type=Path)
    case = parser.add_mutually_exclusive_group(required=True)
    case.add_argument("--trace", type=Path)
    case.add_argument("--self-test", action="store_true")
    opt = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    dense.CHUNK = reuse.BLOCK = 16
    lib = dense.load_kernel(opt.lib)
    if opt.self_test:
        result = dict(self_test=test(lib))
    else:
        if not opt.earlier:
            parser.error("need extrema receipt")
        data, meta = dense.trace_data(opt.trace)
        del meta["common_validation_ms"]
        earlier = json.loads(opt.earlier.read_text())
        if (earlier["script_sha256"] != dense.digest(Path(limits.__file__)) or
                any(earlier[k] != val for k, val in meta.items())):
            raise ValueError("changed input or source")
        result = dict(**meta, **audit(lib, data, earlier), earlier_sha256=dense.digest(opt.earlier),
                      geometry_sha256=dense.digest(Path(__file__).with_name("tc_t2_geometry.py")))
    result.update(script_sha256=dense.digest(Path(__file__)), lib_sha256=dense.digest(opt.lib),
                  python=platform.python_version(), numpy=np.__version__)
    print(json.dumps(result, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
