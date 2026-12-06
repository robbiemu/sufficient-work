"""Independent BF16 dense verifier and slow CPU fallback. Put scripts on PYTHONPATH."""
import numpy as np

from kv_cert_intervals import (down, exp_bounds, norm_bounds, positive_sum_bounds,
                               scores_shifted_exact, up)


def decode(x):
    if x.dtype != np.uint16:
        raise ValueError("expected uint16 BF16 words")
    if np.any((x & 0x7fff) >= 0x7f80):
        raise ValueError("nonfinite BF16 operand")
    return (x.astype(np.uint32) << 16).view(np.float32).astype(np.float64)


def encode(x):
    """Round a finite candidate via binary32, ties to even."""
    bits = x.astype(np.float32).view(np.uint32)
    return ((bits + 0x7fff + ((bits >> 16) & 1)) >> 16).astype(np.uint16)


def checked_dense(q, k, v, candidate=None):
    """Enclose the true normalized error of a BF16 candidate, or generate one.

    Accepts all finite BF16 inputs in the supported group layout. Raises on
    unsupported operands or an error enclosure exceeding 1/20 for any head.
    Returns the checked uint16 words and per-head binary64 upper bounds.
    """
    if not (q.ndim == 2 and 1 <= len(q) <= 128 and q.shape[1] == 128
            and k.ndim == 2 and 1 <= len(k) <= 65536 and k.shape[1] == 128
            and v.shape == k.shape and (candidate is None or candidate.shape == q.shape)):
        raise ValueError("expected [H,128] queries and [N,128] keys and values")
    query, keys, values = map(decode, (q, k, v))
    if not np.any(values):
        words = np.zeros_like(q) if candidate is None else candidate.copy()
        if np.any(decode(words)):
            raise ArithmeticError("nonzero return with zero values")
        return words, np.zeros(len(q))
    wl, wh = exp_bounds(*scores_shifted_exact(query, keys))
    zl = positive_sum_bounds(wl)[0]
    zh = positive_sum_bounds(wh)[1]
    center = np.einsum("ht,tc->hc", wl, values, optimize=False)
    if candidate is None:
        candidate = encode(center / wl.sum(axis=1)[:, None])
    y = decode(candidate)
    vl, vh = (x.max() for x in norm_bounds(values))
    if vl <= 0 or np.any(zl <= 0):
        raise ArithmeticError("no positive denominator bound")
    widths = positive_sum_bounds(up(wh - wl))[1]
    radius = up(up(up(2.**-35 * zh + widths) * vh) + 2.**-900)
    yz1, yz2 = zl[:, None] * y, zh[:, None] * y
    error = np.maximum(up(center - down(np.minimum(yz1, yz2))),
                       up(up(np.maximum(yz1, yz2)) - center))
    bound = up(up(norm_bounds(error)[1] + radius) / down(zl * vl))
    if not np.all((bound >= 0) & (bound <= down(0.05))):
        raise ArithmeticError(f"BF16 return could not be certified: {bound}")
    return candidate.copy(), bound
