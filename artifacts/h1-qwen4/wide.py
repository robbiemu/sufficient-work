"""The bounded path for binary64 factors and d up to 2048. No fallback hidden in this test."""

from fractions import Fraction
from math import isqrt
from time import perf_counter_ns

import numpy as np

from select_mask import Dense, Packed, Scale, floor_root, log_bounds, sign_text


def parameters(m, d):
    if not (1 <= m <= 8193 and 1 <= d <= 2048):
        raise ValueError("unsupported dimensions")
    n = 4 * m * d
    k = n.bit_length() - 1
    lo, hi = [2 * (k * a + b) for a, b in zip(log_bounds(2, 1, 28), log_bounds(n, 1 << k, 28))]

    def compute(t):
        q = 32 * d + floor_root(t * (32 * d) ** 2) + 1
        return Scale(q, floor_root(t * q * q), floor_root(t * 4096**2))

    p = compute(lo)
    if p != compute(hi) or hi - Fraction(p.beta, 4096) ** 2 > Fraction(1, 8) or p.q * d >= 2**31:
        raise ArithmeticError("uncertain threshold")
    return p


def row_exact(v, q):
    pairs = [float(a).as_integer_ratio() for a in v]
    denominator = max(y for _, y in pairs)
    values = [x * (denominator // y) for x, y in pairs]
    norm = sum(x * x for x in values)
    if not norm:
        return [0] * len(values)
    return [(-1 if x < 0 else 1) * isqrt((q * x) ** 2 // norm) for x in values]


def truncate(x, q):
    # Reject extreme exponents. The replay does not require them.
    if not (x.dtype == np.float64 and np.isfinite(x).all() and q <= 2**20):
        raise ValueError("expected finite binary64")
    bits = x.view(np.uint64) & ((1 << 63) - 1)
    if np.any((bits != 0) & ((bits < ((1023 - 400) << 52)) | (bits > ((1023 + 400) << 52)))):
        raise ValueError("exponent range")

    norm = np.sqrt((x * x).sum(axis=1, keepdims=True))
    y = (x * q) / np.where(norm == 0, 1, norm)
    near = np.flatnonzero(((y != 0) & (np.abs(y - np.rint(y)) <= 2.0**-18)).any(axis=1))
    r = y.astype(np.int32, order="C")
    for i in near:
        r[i] = row_exact(x[i], q)
    return r, len(near)


def propose(a, r, p):
    # Rebuild just the protected constraints, with unbounded integer coefficients.
    m, d = r.shape
    if not 1 <= m <= 16:
        raise ValueError("outside the short-list test")
    base = 1 << (16 * d - 1).bit_length()
    h = 4096 * p.q

    def compute(v):
        z = int(v) * p.beta
        return (-1 if z < 0 else 1) * (3 * base * abs(z) * h // (3 * h * h + z * z))

    coeff = np.array([[compute(v) for v in row] for row in r], dtype=np.int64)
    weights = np.full((2, m, d), base, dtype=np.int64)
    signs = np.empty(d, dtype=np.int8)
    for j in range(d):
        delta = coeff[:, j, None] * a[:, j]
        signs[j] = 1 if ((weights[0] - weights[1]) * delta).sum() <= 0 else -1
        for k, t in enumerate((1, -1)):
            weights[k] = (weights[k] * (base + t * signs[j] * delta) + base - 1) // base
    return signs


def bounded(a, x, method="packed", seed=104729):
    now = perf_counter_ns()
    m, d = x.shape
    if method not in ("packed", "dense", "draw"):
        raise ValueError("method")
    if a.shape != (d, d) or a.dtype != np.int8 or not np.all((a == 1) | (a == -1)):
        raise ValueError("table")

    p = parameters(m, d)
    r, exact = truncate(x, p.q)
    b = (m + d - 1) // d
    if 3 * b > 16:
        raise ValueError("repair budget")
    prep = perf_counter_ns()
    query = (Packed if method == "packed" else Dense)(a, p.q)
    built = perf_counter_ns()
    protected, history = [], []
    s = np.ones(d, dtype=np.int8)
    if method == "draw":
        s = (1 - 2 * np.random.default_rng(seed).integers(2, size=d)).astype(np.int8)
    for i in range(4):
        if i:
            s = propose(a, r[protected], p)
        peaks = np.abs(query(r * s)).max(axis=1)
        bad = np.flatnonzero(peaks > p.limit - d).tolist()
        if set(protected).intersection(bad):
            raise ArithmeticError("protected vector failed")
        history.append(dict(active=protected.copy(), mask=sign_text(s), peak=int(peaks.max()), bad=bad))
        if not bad or method == "draw":
            break
        protected.extend(bad[:b])
    return s, dict(
        method=method,
        params=vars(p),
        exact=exact,
        attempts=history,
        passed=not bad,
        prep_ns=prep - now,
        setup_ns=built - prep,
        total_ns=perf_counter_ns() - now,
    )


def score(a, x, n, s):
    """Compute transformed factors in binary64 for the measured mask, without digit arithmetic."""
    d = len(a)
    z = x @ ((a * s).astype(np.float64).T / np.sqrt(d))
    norm2 = np.sum(x * x, axis=1)
    co = d * np.max(abs(z), axis=1) ** 2 / np.where(norm2 == 0, 1, norm2)
    return z[:n], z[n:].T, float(co.max())
