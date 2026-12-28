"""Small checks for bounded witnesses. Run with PYTHONPATH=scripts and strict library path."""
from collections import Counter
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from pathlib import Path
import sys

import numpy as np

import audit_tc_t2_bounded as bounded
import tc_t2_geometry as geom

if not __debug__:
    raise RuntimeError("enable assertions")
dense = bounded.dense
getcontext().prec = 130


def rational(a):
    return [F(float(z)) for z in a]


def dot(a, b):
    return sum(p*q for p, q in zip(a, b, strict=True))


def remove(a, b, scale):
    return [p-scale*q for p, q in zip(a, b, strict=True)]


def residual(a, basis):
    # Exact Gram-Schmidt in place of inverting the Gram matrix.
    for b in basis:
        a = remove(a, b, dot(a, b)/dot(b, b))
    return a


def decimal(a):
    return D(a.numerator)/D(a.denominator)


def softmax(logits):
    weights = [decimal(z).exp() for z in logits]
    total = sum(weights)
    return [m/total for m in weights]


def check_witnesses(lib):
    rng = np.random.default_rng(16981)
    w = rng.integers(-2, 3, (9, 16)).astype(np.float32)/128
    w[0] = w[4] = w[7] = 0
    w[[0, 4, 7], 15] = 1
    w[[4, 7], 0] = 2.**-32
    # Three indistinguishable binary64 norms. The last two tie exactly.
    v = np.zeros((4, 16), np.float32)
    v[:, :8] = rng.integers(-4, 5, (4, 8))/4
    x = rng.integers(-8, 9, (19, 16)).astype(np.float32)/4
    x[:, 9] += 9
    x[0, :8] = 0
    x[1, :8] = v[0, :8]
    x[2, :8] = -v[0, :8]
    x[3, 9] = 145
    x[4, 9] = 1
    x[4, 15] = 120
    ids = np.array([0, 2, 4, 6])
    hidden = sorted(set(range(len(w))) - set(ids))
    y, t = np.resize(ids, len(x)), np.array([2, 0, 2, 6])
    cuts = np.tile([-.125, -.00390625, 0., .00390625, .125, .625], (4, 1))
    dense.validate(w, x, y)
    dense.validate(w, v, t)
    lev, max_id, summary = geom.geometry(lib, w, x, v)
    assert max_id == 4 and summary["exact_rows"] == 3
    W, X, V = ([rational(z) for z in rows] for rows in (w, x, v))
    assert F(summary["max_norm_squared_exact"]) == max(dot(r, r) for r in W) == 1 + F(1, 2**64)
    basis = []
    for row in V:
        b = residual(row, basis)
        assert dot(b, b) > 0
        basis.append(b)
    proj = [remove(row, residual(row, basis), 1) for row in W]
    assert max(dot(r, r) for r in proj) <= F(summary["projected_head_norm_upper"])**2 <= F(1, 100)
    wm = dense.max_norm(w)
    bound = bounded.check_original(lib, wm, w, np.vstack((x, v)))
    assert max(abs(dot(r, z)) for r in W for z in X+V) <= F(bound) <= 128
    tracker = Counter()
    completions = {}
    for i, xx in enumerate(X):
        d = residual(xx, basis)
        d2 = dot(d, d)
        assert d2 >= F(summary["residual_norm_lower"])**2 > 0
        assert dot(xx, xx)-d2 <= F(summary["projected_candidate_norm_upper"])**2
        for k in hidden:
            for sign in (-1, 1):
                target = sign*int(lev[i])
                new = remove(proj[k], d, (dot(proj[k], xx)-target)/d2)
                assert dot(new, xx) == target
                assert all(dot(new, vv) == dot(W[k], vv) for vv in V)
                assert dot(new, new) <= F(summary["replacement_norm_upper"])**2 < F(16, 25)
                assert max(abs(dot(new, z)) for z in X) <= F(summary["replacement_abs_logit_upper"]) <= 128
                completions[i, k, sign] = new
                tracker["exact_replacement_rows"] += 1
                tracker["exact_candidate_dots"] += len(X)
                tracker["exact_validation_dots"] += len(V)
    mv = dense.masses(lib, "fp64", w, v, t, wm)
    bank = bounded.cold.query_for(w, mv[0], ids)
    order = bounded.dictionaries(mv, bank)
    flags, _, _ = bounded.witnesses(lib, wm, (w, x, y, v, t, cuts), mv, bank, lev)
    h, dh = dense.features(x, v)
    args = bounded.prepare(lib, wm, x, y, lev, bank)
    for j, vv in enumerate(V):
        ordered = order[j][0]
        assert sorted(ordered) == hidden
        val = softmax([dot(row, vv) for row in W])
        val[t[j]] -= 1
        for c, tau in enumerate(cuts[j]):
            boxes, ks = bounded.target_bounds(*args, y, bank, mv, j, t[j], order[j], h[:, j], dh[:, j], tau)
            for i, xx in enumerate(X):
                k = ks[i]
                assert 0 <= k <= len(hidden)
                tracker["split_empty" if k == 0 else "split_full" if k == len(hidden) else "split_inside"] += 1
                product = dot(xx, vv)
                tracker["h_sign_" + str(int(product > 0) - int(product < 0))] += 1
                tracker["labels_equal" if y[i] == t[j] else "labels_differ"] += 1
                scores = []
                for sign, (lo, hi) in zip((-1, 1), boxes, strict=True):
                    new = W.copy()
                    for p, a in enumerate(ordered):
                        new[a] = completions[i, a, sign if p < k else -sign]
                    assert all(new[a] == W[a] for a in ids)
                    cand = softmax([dot(row, xx) for row in new])
                    cand[y[i]] -= 1
                    score = decimal(product)*dot(cand, val)
                    assert D(float(lo[i])) <= score <= D(float(hi[i]))
                    scores.append(score)
                    tracker["direct_decimal_scores"] += 1
                if flags[i, j, c]:
                    assert min(scores) < D(float(tau)) < max(scores)
                    tracker["strict_witnesses"] += 1
    assert tracker["strict_witnesses"] and all(tracker[z] for z in ("split_inside", "split_empty", "split_full"))
    print("nonorthogonal panel", summary["level_counts"], dict(tracker))


def boundary(lib):
    # The hidden row is class 1. At x0, its logit a gives score (1+e^a)/(2+e^a).
    w = np.zeros((3, 16), np.float32)
    w[2, 15] = .875
    v = np.eye(4, 16, dtype=np.float32)
    y, t = np.zeros(2, int), np.zeros(4, int)
    cuts = np.full((4, 1), .625)
    mv = dense.masses(lib, "fp64", w, v, t, .875)
    bank = bounded.cold.query_for(w, mv[0], [0, 2])
    for R, expected in ((256, 1), (512, 0), (2048, 0)):
        x = np.array([v[0], v[0]])
        x[:, 4] = 4, R
        dense.validate(w, x, y)
        dense.validate(w, v, t)
        levels, max_id, _ = geom.geometry(lib, w, x, v)
        assert max_id == 2 and levels.tolist() == [expected, 100]
        flags, _, _ = bounded.witnesses(lib, .875, (w, x, y, v, t, cuts), mv, bank, levels)
        assert flags[0, 0, 0] == bool(expected)
        # Exact validation forces the projection to zero. The second candidate
        # requires |a| <= 4*128/R, met by adding (a/4)e4 to the zero hidden row.
        a = min(F(1), F(512, R))
        assert a/4 < F(7, 8) and R*(a/4) <= 128
        vals = []
        for pos in (False, True):
            z = (decimal(a) if pos else -decimal(a)).exp()
            vals.append((1+z)/(2+z))
        if R <= 512:
            # e^(1/2) > 1+1/2, giving e^(-a) < 2/3 for a >= 1/2.
            assert a >= F(1, 2) and vals[0] < D(".625") < vals[1]
        else:
            # All feasible a have exp(a) >= 1+a >= 3/4 > 2/3.
            assert F(1)-a > F(2, 3) and D(".625") < vals[0]
        print("R", R, "level", int(levels[0]), "tested magnitude", str(a), "scores", list(map(float, vals)))

    x = np.repeat(v[:1], 129, axis=0)
    x[:, 4] = 4
    x[-1, 4] = 256
    levels, _, _ = geom.geometry(lib, w, x, v)
    assert levels.tolist() == [1]*128+[100]
    print("cross-tile limit checked at 129 candidates")

    def reject(name, func, *args):
        try:
            func(*args)
        except (ArithmeticError, ValueError) as exc:
            assert name in str(exc), str(exc)
        else:
            raise AssertionError(name)

    x = x[:2].copy()
    reject("dependent", geom.geometry, lib, w, x, v[[0, 1, 2, 2]])
    reject("positive residual norm", geom.geometry, lib, w, v[:2], v)
    reject("maximum norm", geom.geometry, lib, w/2, x, v)
    w2 = w.copy()
    w2[0, 0] = .125
    reject("projection norm", geom.geometry, lib, w2, x, v)
    x[:, 4] = .5, 2048
    reject("zero level", geom.geometry, lib, w, x, v)
    x[:, 15] = 256
    reject("original logit", bounded.check_original, lib, .875, w, x)
    reject("empty complement", bounded.dictionaries, mv, bounded.cold.query_for(w, mv[0], range(3)))
    reject("need all labels", bounded.witnesses, lib, .875, (w, x, y+1, v, t, cuts), mv, bank, levels[:2])
    print("eight domain rejections checked")


if __name__ == "__main__":
    dense.CHUNK = bounded.reuse.BLOCK = 16
    lib = dense.load_kernel(Path(sys.argv[1]))
    boundary(lib)
    check_witnesses(lib)
