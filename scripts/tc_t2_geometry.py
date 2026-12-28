"""Outward certificate for bounded hidden-row completions at one candidate at a time.

Inputs must have passed replay_tc_t2_certified.validate for both feature arrays.
Only FP64 dots are used. In the weight slot of X V^T and X X^T, binary32 X is
valid because the wide kernel widens both operands and never packs either.
"""
from fractions import Fraction as F

import numpy as np

import replay_tc_t2_certified as dense


def down(z):
    return np.nextafter(z, -np.inf)


def up(z):
    return np.nextafter(z, np.inf)


def _inverse(v):
    """Exact (V V^T)^-1, with checked conversion to binary64 intervals."""
    rows = [[F(float(z)) for z in row] for row in v]
    a = [[sum(x*y for x, y in zip(r, s, strict=True)) for s in rows]
         + [F(i == j) for j in range(4)] for i, r in enumerate(rows)]
    # An independent panel gives a positive definite Gram, hence positive pivots.
    for i in range(4):
        pivot = a[i][i]
        if pivot <= 0:
            raise ArithmeticError("dependent validation rows")
        a[i] = [z/pivot for z in a[i]]
        for j in range(4):
            if j != i:
                a[j] = [x-a[j][i]*y for x, y in zip(a[j], a[i], strict=True)]
    inverse = [r[4:] for r in a]
    center = np.array(inverse, dtype=np.float64)
    lo, hi = down(center), up(center)
    for (i, j), z in np.ndenumerate(center):
        if not F(float(lo[i, j])) <= inverse[i][j] <= F(float(hi[i, j])):
            raise ArithmeticError("failed rational enclosure")
    return lo, hi


def _dot(a, b):
    """Broadcast interval inner products over the final axis of length four."""
    lo = hi = 0.
    for k in range(4):
        corners = [x[..., k]*y[..., k] for x in a for y in b]
        lo = down(lo + down(np.minimum.reduce(corners)))
        hi = up(hi + up(np.maximum.reduce(corners)))
    if not (np.isfinite(lo) & np.isfinite(hi) & (lo <= hi)).all():
        raise ArithmeticError("invalid projection interval")
    return lo, hi


def _projection(cross, inv):
    coeff = _dot(tuple(z[:, None, :] for z in cross), inv)
    return coeff, _dot(coeff, cross)[1]


def _products(lib, weights, inputs, maximum):
    z, r = dense.logits(lib, "fp64", weights, inputs, maximum)
    return down(z-r[:, None]), up(z+r[:, None])


def _maximum(w):
    # The norm error in tc-strict-product.md is below 2^-42 per nonzero row.
    norms = np.concatenate([dense.norm(w[i:i+4096]) for i in range(0, len(w), 4096)])
    largest = norms.max()
    lower = down(largest*(1-2.**-40))
    upper = up(norms*(1+2.**-40))
    possible = np.flatnonzero(upper >= lower)
    # Exact tie-break toward the smallest index, including rounded near ties.
    square, index = max((sum(F(float(z))**2 for z in w[i]), -int(i)) for i in possible)
    if square <= F(16, 25):
        raise ArithmeticError("need maximum norm above 4/5")
    return -index, largest, dict(max_norm_lower=float(lower), max_norm_upper=float(upper.max()),
                                 max_norm_squared_exact=str(square), exact_rows=len(possible))


def _levels(diagonal, absolute, lengths, local):
    # Multiply the norm-squared test by 100 and the logit test by 10 so
    # all constants are exact. diagonal is a strictly positive lower bound.
    def bounds(level):
        span = up(10*level + local)
        norm2 = up(1 + up(up(span*span)/diagonal))
        effect = up(up(span[:, None]*absolute) / diagonal[:, None])
        logit = up(lengths + effect).max(axis=1)
        return norm2, logit

    lo = np.zeros(len(diagonal), dtype=np.int64)
    hi = lo + 101
    for _ in range(7):
        mid = (lo+hi)//2
        norm2, logit = bounds(mid)
        ok = (norm2 < 64) & (logit <= 1280)
        lo, hi = np.where(ok, mid, lo), np.where(ok, hi, mid)
    norm2, logit = bounds(lo)
    if not ((norm2 < 64) & (logit <= 1280)).all():
        raise ArithmeticError("zero level is not certified")
    return lo, norm2.max(), logit.max()


def geometry(lib, w, x, v):
    """Return certified integer levels, a true maximum-row index, and diagnostics."""
    if (any(a.ndim != 2 for a in (w, x, v)) or not 1 <= len(w) <= 200000
            or not 1 <= len(x) <= 4096 or v.shape != (4, w.shape[1])
            or x.shape[1] != w.shape[1]):
        raise ValueError("expected validated W, X and a four-row validation panel")
    n, c = len(x), len(w)
    with np.errstate(over="raise", divide="raise", invalid="raise", under="ignore"):
        inv = _inverse(v)
        index, wm, stats = _maximum(w)
        wv = _products(lib, w, v, wm)
        max_w2 = max(_projection(tuple(z[:, i:i+4096].T for z in wv), inv)[1].max()
                     for i in range(0, c, 4096))
        if not up(100*max_w2) <= 1:
            raise ArithmeticError("validation projection norm exceeds budget 1/10")
        xm = dense.max_norm(x)
        xv = tuple(z.T for z in _products(lib, x, v, xm))
        coeff, norm2 = _projection(xv, inv)
        lengths = up(np.sqrt(norm2))
        levels = np.empty(n, dtype=np.int64)
        min_diag, max_norm2, max_logit = np.inf, 0., 0.
        for start in range(0, n, 128):
            sl = slice(start, start+128)
            a, b = _products(lib, x, x[sl], xm)
            p, q = _dot(tuple(z[sl, None, :] for z in coeff), xv)
            lo, hi = down(a-q), up(b-p)
            diagonal = np.diagonal(lo, offset=start)
            if not (diagonal > 0).all():
                raise ArithmeticError("positive residual norm not established")
            absolute = np.maximum(np.abs(lo), np.abs(hi))
            levels[sl], norm, logit = _levels(diagonal, absolute, lengths, lengths[sl])
            min_diag = min(min_diag, diagonal.min())
            max_norm2 = max(max_norm2, norm)
            max_logit = max(max_logit, logit)

        values, counts = np.unique(levels, return_counts=True)
        stats.update(max_id=index, projected_head_norm_upper=float(up(np.sqrt(max_w2))),
                     projected_candidate_norm_upper=float(lengths.max()),
                     residual_norm_lower=float(down(np.sqrt(min_diag))),
                     replacement_norm_upper=float(up(up(np.sqrt(max_norm2))/10)),
                     replacement_abs_logit_upper=float(min(128., up(max_logit/10))),
                     min_level=int(values[0]), max_level=int(values[-1]),
                     level_counts={str(k): int(m) for k, m in zip(values, counts, strict=True)},
                     work=dict(head_norm_rows=c, exact_head_norm_rows=stats["exact_rows"],
                               head_validation_row_dots=4*c, exact_validation_gram_dots=16,
                               candidate_norm_rows=2*n, validation_norm_rows=8,
                               candidate_validation_dots=4*n, candidate_pair_dots=n*n,
                               projection_quadratic_forms=c+n, residual_pair_bounds=n*n,
                               level_pair_tests=8*n*n))
        return levels, index, stats
