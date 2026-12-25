"""Certified dimension bound from strict Euclidean row-distance constraints."""

from math import isqrt

import numpy as np


def _quantize(x):
    """Integer A = nearest(S X), using binary32 bits even for subnormals."""
    bits = x.view(np.uint32)
    if np.any((bits & 0x7fffffff) > 0x45800000):  # 4096
        raise ValueError("nonfinite or out-of-range input")
    exp = ((bits >> 23) & 255).astype(np.int64)
    mant = (bits & 0x7fffff).astype(np.int64)
    mant[exp != 0] += 1 << 23
    # x = +/- mant * 2^(max(exp, 1)-150), mant < 2^24.
    power = 26 - max(0, int(exp.max()) - 126)
    shift = 150 - np.maximum(exp, 1) - power
    num = mant << np.maximum(-shift, 0)
    # A shift of 25 or more always rounds to zero, exactly only for zero.
    den = 1 << np.clip(shift, 0, 25)
    a = (num + den//2)//den
    inexact = int(np.count_nonzero(a*den != num))
    a[(bits >> 31) != 0] *= -1
    return a, 1 << power, inexact


def _ceil_sqrt(n):
    return isqrt(n-1) + 1 if n else 0


def rank_bound(x, r):
    """Bound dim(U) if dist(x[i], U) < r[i] for every i, counting all of U.

    A rank-k projection witness must survive rounding and multiplication by
    Q. Only the candidate Q uses floating-point linear algebra. Any bounded
    nonzero integer Q works, even if singular or unrelated to PCA.
    """
    x, r = np.asarray(x), np.asarray(r)
    if x.ndim != 2 or x.dtype != np.float32:
        raise ValueError("need a native binary32 matrix")
    m, d = x.shape
    if m > 1152 or d > 1024 or r.shape != (m,) or r.dtype != np.int64:
        raise ValueError("unsupported shape or radius type")
    if np.any((r < 1) | (r > 4096)):
        raise ValueError("unsupported radius")
    p = min(m, d)
    if not p:
        return dict(lower=0, rows=m, cols=d)
    a, scale, a_error4 = _quantize(x)
    a = np.ascontiguousarray(a if m >= d else a.T)
    f = a.astype(np.float64)
    _, vectors = np.linalg.eigh(f.T @ f)
    cap = 1 << 26
    q = np.asfortranarray(np.rint(vectors*cap), dtype=np.int64)
    if (q.shape != (p, p) or not np.any(q)
            or np.any((q < -cap) | (q > cap)) or np.any((a < -cap) | (a > cap))):
        raise ArithmeticError("invalid integer projection")
    # Every int64 dot has absolute product sum <= 1152*2^52 < 2^63.
    # Use Python integers for sums across matrix entries and all budgets.
    g = max(sum(map(abs, row.tolist())) for row in q.T @ q)
    z = a @ q
    divisor = 1 << max(0, int(np.abs(z).max()).bit_length() - 26)
    b = np.asfortranarray((z + divisor//2)//divisor)
    if np.any((b < -cap) | (b > cap)):
        raise ArithmeticError("invalid product scale")
    round_product_count = int(np.count_nonzero(b*divisor != z))
    b_error4 = round_product_count * divisor**2
    # Four times the squared Frobenius error in divisor*B is strictly
    # below this budget by the original row constraints and g > 0.
    radius2 = int(r @ r)
    u, v, w = 4*g*scale**2*radius2, g*a_error4, b_error4
    budget = u + v + w + 2*(_ceil_sqrt(u*v) + _ceil_sqrt(u*w) + _ceil_sqrt(v*w))
    h = b.T @ b
    diagonal = sorted(h.diagonal().tolist(), reverse=True)
    off2 = sum(t*t for row in h for t in row.tolist()) - sum(t*t for t in diagonal)
    # For a rank-k projector P, its off-diagonal squared norm is at most
    # k - k^2/p. Cauchy-Schwarz bounds the off-diagonal trace contribution.
    units = 4*divisor**2
    tail = sum(diagonal)
    lower = 0
    for k, top in enumerate(diagonal):
        gap = units*tail - budget
        if gap < 0 or p*gap**2 < units**2*k*(p-k)*off2:
            break
        lower = k+1
        tail -= top
    return dict(lower=lower, rows=m, cols=d, radius2=radius2, scale=scale,
                projection_norm2_upper=g, divisor=divisor, error4_upper=budget,
                round_input_count=a_error4, round_product_count=round_product_count,
                offdiag2=off2, energy=sum(diagonal), diagonal=diagonal)
