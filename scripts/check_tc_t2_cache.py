#!/usr/bin/env python3
"""Check the assumptions of StrictCutoff.Inflation on small actual cache reads."""
import argparse
from fractions import Fraction as F
import json
from math import ceil, floor
from pathlib import Path
import random

import numpy as np

from exact_tc_t2_fallback import _exp_neg, score_bounds
from replay_tc_t2_reuse import Panel, candidate, dense, gather, interval, pack, upper

BITS = 896
SEED = 1940


def vector(*entries):
    return [*entries, *([0.]*(16-len(entries)))]


def off_label(logits, label):
    """Lower and upper vectors. Each numerator uses the opposite denominator."""
    bounds = [_exp_neg(max(logits)-a, BITS) for a in logits]
    lo, hi = zip(*bounds, strict=True)
    for mass, denom in ((lo, sum(hi)), (hi, sum(lo))):
        yield [F(v, denom) if i != label else F(0) for i, v in enumerate(mass)]


def read(lib, weights, x0, x, v, k, y, t):
    """Cache x0 but probe x. Only the deliberate stale witness changes x."""
    w, x0, x, v = (np.array(a, dtype=np.float32) for a in (weights, [x0], [x], [v]))
    yy, tt = np.array([y]), np.array([t])
    for features, labels in ((x0, yy), (x, yy), (v, tt)):
        dense.validate(w, features, labels)
    wm = dense.max_norm(w)
    mx, anchor, total = candidate(lib, w, x0, yy, wm)
    p = mx[0][0].copy()
    cache = pack(mx, anchor, total, k)
    query = gather(w, dense.masses(lib, "fp64", w, v, tt, wm), tt, k)
    lo, hi = interval(lib, x, yy, Panel(v, tt, np.zeros((1, 1))), query, cache, wm)
    lo, hi = F(float(lo[0, 0])), F(float(hi[0, 0]))
    a, b, h = dense.exact_products(w, x[0], v[0])
    low, high = score_bounds(a, b, y, t, h, BITS)

    # Independently check that fresh probes agree with the original entries.
    ids, top = query.ids, cache.ids[0]
    K, J = set(top.tolist()), set(ids.tolist())
    assert len(K) == k and t in J
    logits, _ = dense.logits(lib, "fp32", query.sub, x, wm)
    gathered = np.column_stack((logits, anchor))
    assert lib.masses(*gathered.shape, gathered) == 0
    probes = gathered[0, :-1] / total[0]
    probes[ids == y] = 0
    assert all(p[i] == probes[query.slots[i]] for i in K & J)
    if not np.array_equal(x0, x):
        assert hi < 0 < low
        return dict(kept=sorted(K), queried=sorted(J), stale=[float(lo), float(hi)],
                    new_score_1e18=[floor(low*10**18), ceil(high*10**18)])
    assert np.array_equal(probes, p[ids])
    assert lo <= low <= high <= hi

    # Rebuild the scalar terms in the actual reduction order, but reason
    # about their resulting FP64 words and all four corners over rationals.
    q = query.q[0]
    inspected = (p[ids]*q[ids]).sum() + (np.where(query.slots[top] < 0, cache.top[0], 0.)*q[top]).sum()
    inspected += (y == t)*cache.off[0]*query.off[0]
    negative = p[t]*query.off[0] + q[y]*cache.off[0]
    tail = upper(cache, query, single=True)[0, 0]
    gain = ((cache.factor[:, None]*query.factor)**2*dense.SLACK)[0, 0]
    aa, bb, uu, g = (F(float(z)) for z in (inspected, negative, tail, gain))
    assert g > 0
    for side, (u, r) in enumerate(zip(off_label(a, y), off_label(b, t), strict=True)):
        i0 = sum(u[i]*r[i] for i in K | J) + (y == t)*sum(u)*sum(r)
        b0 = u[t]*sum(r) + r[y]*sum(u)
        ut = [z if i not in K else 0 for i, z in enumerate(u)]
        rt = [z if i not in J else 0 for i, z in enumerate(r)]
        u0 = min(max(ut)*sum(rt), sum(ut)*max(rt))
        if side == 0:
            assert aa <= i0*g and bb <= b0*g
        else:
            assert i0 <= aa*g and b0 <= bb*g and u0 <= uu*g
    hh, dh = dense.features(x, v)
    hl = F(float(np.nextafter(hh-dh, -np.inf)[0, 0]))
    hr = F(float(np.nextafter(hh+dh, np.inf)[0, 0]))
    assert hl <= h <= hr
    for feature in (hl, hr):
        for endpoint in (aa/g-bb*g, (aa+uu)*g-bb/g):
            assert lo <= feature*endpoint <= hi
    return dict(interval=[float(lo), float(hi)], sign=(h > 0)-(h < 0))


def cases():
    rng = random.Random(SEED)
    for c in (2, 3, 4, 6, 11):
        for _ in range(3):
            w = [[rng.randrange(-256, 257)/64 for _ in range(16)] for _ in range(c)]
            x, v = [[rng.randrange(-10000, 10001)/4096 for _ in range(16)] for _ in range(2)]
            yield w, x, v
    for size, width in ((2.**-32, 2.**-32), (1., 127.), (4096., 2.**-5)):
        w = [vector(i*width, 1816. if size == 4096 else 0.) for i in (-1, -1, 0, 0, 1, 1)]
        for sign in (-1, 0, 1):
            yield w, vector(size), vector(sign*size)
    for sign in (-1, 0, 1):
        yield [vector()]*6, vector(1 if sign else 0), vector(sign)


def check(lib):
    signs = {-1: 0, 0: 0, 1: 0}
    for w, x, v in cases():
        c = len(w)
        for k in sorted({1, c//2, c-1}):
            for y, t in ((0, 0), (0, 1), (c-1, 0), (c-1, c-1)):
                signs[read(lib, w, x, x, v, k, y, t)["sign"]] += 1
    assert sum(signs.values()) == 288 and all(signs.values())

    # The ideal normalized-table conditions do not hold as equalities
    # on these rounded words, even though the inequalities above do.
    x, xp, v = vector(1, 0, 1), vector(0, 1, 1), vector(0, 0, 1, 1)
    w = np.zeros((6, 16), np.float32)
    mx, anchor, total = candidate(lib, w, np.array([x], np.float32), np.array([0]), 0.)
    entry = F(float(mx[0][0, 1]))
    cache = pack(mx, anchor, total, 2)
    diffs = [6*entry-1, F(float(cache.off[0]))-5*entry, F(float(cache.mass[0, 0]))-3*entry]
    assert diffs == [F(-1, 2**54), F(3, 2**55), F(1, 2**55)]

    a = [0, 11/16, 11/8, 35/32, 0, 0]
    b = [0, 0, 13/8, 0, 35/32, 11/16]
    w = [vector(i, j, 0, k) for i, j, k in zip(a, [*a[:5], 4], b, strict=True)]
    old = read(lib, w, x, x, v, 2, 0, 1)
    bad = read(lib, w, x, xp, v, 2, 0, 1)
    new = read(lib, w, xp, xp, v, 2, 0, 1)
    assert bad["kept"] == [2, 3] and bad["queried"] == [1, 2, 4]
    assert old["interval"][1] < 0 < new["interval"][0]
    return dict(seed=SEED, bits=BITS, feature_sign_counts=signs, flat6=list(map(str, diffs)),
                before=old["interval"], after=new["interval"], **bad)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lib", type=Path, required=True)
    args = parser.parse_args()
    sources = ("tc_strict_dot.cpp", "replay_tc_t2_reuse.py", "replay_tc_t2_ranked.py",
               "replay_tc_t2_certified.py", "exact_tc_t2_fallback.py")
    print(json.dumps(dict(**check(dense.load_kernel(args.lib)), numpy=np.__version__,
                          script_sha256=dense.digest(Path(__file__)), binary_sha256=dense.digest(args.lib),
                          dependencies_sha256={n: dense.digest(Path(__file__).with_name(n)) for n in sources}),
                     indent=2))
