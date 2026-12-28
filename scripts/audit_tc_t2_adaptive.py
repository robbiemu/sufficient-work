#!/usr/bin/env python3
"""Necessary distances from a successful adaptive transcript to each candidate.

All calculations concern the actual head's transcript in a larger class.
The opposite decisions use bounded rational or real replacements. See
drafts/tc-adaptive-products.md. No new selection timing or BF16-only guarantee.
"""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import platform

import numpy as np

import audit_tc_t2_bounded as fixed
import audit_tc_t2_pooled as cold
from audit_tc_t2_pooled import down, up
import exact_tc_t2_fallback as exact
import replay_tc_t2_certified as dense
import replay_tc_t2_means as means
import replay_tc_t2_reuse as reuse
import tc_t2_geometry as geom

MAX_STEP, MAX_RADIUS = 10, 256


def movement(w, x, observed):
    """Safe movement in units of 1/32. The original candidate logits must be <=32 in magnitude."""
    upper = lambda z: up(z * (1 + 2.**-40))
    wn = upper(np.concatenate([dense.norm(w[i:i+4096]) for i in range(0, len(w), 4096)]))
    xm = upper(dense.max_norm(x))
    step = np.zeros(len(w), dtype=np.int64)
    for a in range(1, MAX_STEP+1):
        if up(xm*(a/32)) <= 96:
            step[up(5*up(wn+a/32)) <= 4] = a
    step[observed] = 0
    active = step > 0
    norm = up(wn[active]+step[active]/32).max(initial=0.)
    change = up(xm*(int(step.max())/32))
    if up(5*norm) > 4 or change > 96:
        raise ArithmeticError("movement budget failed")
    return step, dict(x_norm_upper=float(xm), changed_norm_upper=float(norm),
                      logit_change_upper=float(change),
                      counts=np.bincount(step, minlength=MAX_STEP+1).tolist())


def shifts(lib):
    # Row r contains the multipliers for all signed steps with a common anchor.
    # Reversing the columns reverses the assignment, including at zero.
    z = np.arange(1, MAX_RADIUS+1)[:, None]*np.arange(-MAX_STEP, MAX_STEP+1)[None, :]/32.
    if lib.masses(*z.shape, z):
        raise ArithmeticError("shift span")
    return z


def raw(lib, wm, w, x, y):
    z, r = dense.logits(lib, "fp64", w, x, wm)
    bound = up(np.abs(z).max(axis=1)+r).max()
    if not bound <= 32 or (r >= 16).any() or lib.masses(*z.shape, z):
        raise ArithmeticError("original logits or radii out of range")
    f = 1/(1-r/32)
    for _ in range(5):
        f *= f
    at = np.arange(len(y)), y
    own = z[at]
    z[at] = 0.
    return z, own, f*dense.SLACK, float(bound)


def shifted_boxes(table, step, z, own, fx, y, mv, j, t, h, dh, tau):
    """Enclose the scores for both signed perturbations at each trial radius."""
    q, off, fv = mv
    if step[t] or step[y].any():
        raise ValueError("every label must be fixed")
    ry = np.where(y == t, -off[j], q[j, y])
    split = ry+tau/np.where(np.abs(h) < 2.**-64, 1., h)
    # Rounding here chooses an assignment. No exact sign test is assumed.
    bins = MAX_STEP+np.where(q[j] > split[:, None], step, -step)
    ng = 2*MAX_STEP+1
    pm = np.empty((len(y), ng))
    qm = np.empty_like(pm)
    for i in range(len(y)):
        pm[i] = np.bincount(bins[i], weights=z[i], minlength=ng)
        qm[i] = np.bincount(bins[i], weights=z[i]*q[j], minlength=ng)

    f = fx*fv[j]
    g = (f*f*dense.SLACK)[:, None]
    if not np.isfinite(g).all():
        raise ArithmeticError("missing interval factor")
    at_zero = table[:, MAX_STEP]
    unchanged = own[:, None]*at_zero
    target = (z[:, t]*off[j])[:, None]*at_zero
    shift = ((y == t)*off[j])[:, None]
    boxes = []
    for mult in (table, table[:, ::-1]):
        mass = (pm[:, None, :]*mult).sum(axis=2)
        dot = (qm[:, None, :]*mult).sum(axis=2)
        denom = unchanged+mass
        pos = (dot + shift*mass)/denom
        neg = (target + q[j, y, None]*mass)/denom
        a = down(down(pos/g)-up(neg*g))
        b = up(up(pos*g)-down(neg/g))
        corners = [u[:, None]*v for u in (down(h-dh), up(h+dh)) for v in (a, b)]
        left, right = down(np.minimum.reduce(corners)), up(np.maximum.reduce(corners))
        if not (np.isfinite(left) & np.isfinite(right) & (left <= right)).all():
            raise ArithmeticError("invalid box")
        boxes.append((left, right))
    return boxes, bins


def radii(lib, data, step, wm, mv, tiny=False):
    w, x, y, v, t, cuts = data
    table = shifts(lib)
    needed = np.zeros((len(x), *cuts.shape), dtype=np.int64)
    examples = {}
    tested, largest = 0, 0.
    for sl in reuse.chunks(len(x)):
        h, dh = dense.features(x[sl], v)
        z, own, fx, peak = raw(lib, wm, w, x[sl], y[sl])
        largest = max(largest, peak)
        for j, tt in enumerate(t):
            for k, tau in enumerate(cuts[j]):
                boxes, bins = shifted_boxes(table, step, z, own, fx, y[sl], mv, j, tt,
                                            h[:, j], dh[:, j], tau)
                (a, b), (e, f) = boxes
                hit = ((b < tau) & (e > tau)) | ((f < tau) & (a > tau))
                first = np.where(hit.any(axis=1), hit.argmax(axis=1)+1, 0)
                needed[sl, j, k] = first
                if first.any() and str(k) not in examples:
                    u = int(np.flatnonzero(first)[0])
                    idx = int(first[u])-1
                    examples[str(k)] = dict(candidate=sl.start+u, query=j, tau=float(tau),
                                            radius=idx+1, boxes=[[float(l[u, idx]), float(r[u, idx])]
                                                                 for l, r in boxes])
                if tiny:
                    for u, xx in enumerate(x[sl]):
                        i = sl.start+u
                        logits, val, prod = dense.exact_products(w, xx, v[j])
                        for r in {1, 17, MAX_RADIUS, int(first[u]) or 1}:
                            for sign, (l, b) in zip((1, -1), boxes, strict=True):
                                new = [p+F(sign*r*(int(s)-MAX_STEP), 32)
                                       for p, s in zip(logits, bins[u], strict=True)]
                                lo, hi = exact.score_bounds(new, val, int(y[i]), int(tt), prod, 144)
                                assert F(float(l[u, r-1])) <= lo <= hi <= F(float(b[u, r-1]))
                                tested += 1
    return needed, examples, tested, largest


def audit(lib, data, earlier, pool_receipt):
    w, x, y, v, t, cuts = data
    maximum, wm, record = geom._maximum(w)
    if maximum != earlier["max_id"] or record["max_norm_squared_exact"] != earlier["geometry"]["max_norm_squared_exact"]:
        raise ValueError("different maximum")
    mv = dense.masses(lib, "fp64", w, v, t, wm)
    pooled = means.prepare("pooled", w, y, t, mv, cold.TOP)
    source = pool_receipt["screen"]["pooled"]
    if dense.flags_hash(pooled.ids.astype("<i8")) != source["physical_ids_sha256"]:
        raise ValueError("different pooled set")
    ids = np.union1d(pooled.ids, [maximum])
    step, budget = movement(w, x, ids)
    needed, examples, _, largest = radii(lib, data, step, wm, mv)
    cases = []
    for k, prev in enumerate(source["by_cut"]):
        r = needed[:, :, k]
        mask = (r > 0).any(axis=1)
        if (not set(np.flatnonzero(mask)) <= set(prev["forced_rows"]) or
                int((r > 0).sum()) > prev["forced_pairs"] or prev["unresolved_pairs"]):
            raise AssertionError("witness outside the earlier ambiguity count")
        cases.append(dict(pair_radii=r.tolist(), pairs=int((r > 0).sum()), rows=int(mask.sum()),
                          example=examples.get(str(k))))
    return dict(max_id=maximum, maximum=record, inspected=len(ids), budget=budget,
                original_abs_upper=largest, by_cut=cases,
                work=dict(head_certified_dots=(len(x)+len(v))*len(w), feature_dots=len(x)*len(v),
                          movement_norm_rows=len(x)+len(w), maximum_norm_rows=len(w),
                          groups=2*MAX_STEP+1, orientations=2, trial_radii=MAX_RADIUS,
                          pair_cuts=int(needed.size), class_classifications=int(needed.size)*len(w)))


def test(lib):
    rng = np.random.default_rng(8061)
    checked = pairs = 0
    for n in (3, 7, 13):
        w = rng.integers(-3, 4, (n, 16)).astype(np.float32)/16
        w[0].fill(0)
        w[-1].fill(0)
        w[-1, -1] = 7/8
        x, v = [rng.integers(-5, 6, (m, 16)).astype(np.float32)/4 for m in (7, 2)]
        x[0].fill(0)
        x[1:3] = (v[0], -v[0])
        y, t = np.arange(len(x)) % 2, np.array([0, 1])
        cuts = np.tile([-.125, 0., .25], (len(v), 1))
        dense.validate(w, x, y)
        dense.validate(w, v, t)
        step, _ = movement(w, x, [0, 1, n-1])
        wm = dense.max_norm(w)
        mv = dense.masses(lib, "fp64", w, v, t, wm)
        r, _, count, _ = radii(lib, (w, x, y, v, t, cuts), step, wm, mv, tiny=True)
        assert not r[0].any() and (n > 3 or not r.any())
        checked += count
        pairs += int((r > 0).sum())

    # One hidden row. Validation determines its coordinates along e_0..e_3.
    w = np.zeros((3, 16), np.float32)
    w[2, -1] = 7/8
    v = np.eye(16, dtype=np.float32)[:4]
    x = v[:1].copy()
    x[0, 4] = 4
    y, t = np.zeros(1, int), np.zeros(4, int)
    step, _ = movement(w, x, [0, 2])
    cuts = np.full((4, 1), 5/8)
    mv = dense.masses(lib, "fp64", w, v, t, 7/8)
    r, _, count, _ = radii(lib, (w, x, y, v, t, cuts), step, 7/8, mv, tiny=True)
    assert r[:, :, 0].tolist() == [[2, 0, 0, 0]]
    return dict(seed=8061, boxes=checked+count, random_pairs=pairs, single_row_radius=2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lib", type=Path, required=True)
    parser.add_argument("--bounded", type=Path)
    parser.add_argument("--extrema", type=Path)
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
        if not opt.bounded or not opt.extrema:
            parser.error("need both earlier receipts")
        data, meta = dense.trace_data(opt.trace)
        del meta["common_validation_ms"]
        earlier = json.loads(opt.bounded.read_text())
        prev = json.loads(opt.extrema.read_text())
        if (earlier["script_sha256"] != dense.digest(Path(fixed.__file__)) or
                earlier["earlier_sha256"] != dense.digest(opt.extrema) or
                any(earlier[k] != val for k, val in meta.items())):
            raise ValueError("changed input or source")
        result = dict(**meta, **audit(lib, data, earlier, prev),
                      bounded_sha256=dense.digest(opt.bounded), extrema_sha256=dense.digest(opt.extrema))
    result.update(script_sha256=dense.digest(Path(__file__)), lib_sha256=dense.digest(opt.lib),
                  python=platform.python_version(), numpy=np.__version__,
                  sources={Path(m.__file__).name: dense.digest(Path(m.__file__))
                           for m in (cold, dense, means, reuse, geom, fixed)})
    print(json.dumps(result, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
