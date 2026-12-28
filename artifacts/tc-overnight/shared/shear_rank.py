"""Exact rational subspace witnesses for the fixed-activation shear test.

A passed test exhibits two nonzero minors over the rationals. It uses an
ordinary small prime to check integer identities without large numerators.
Fail closed on degeneracy, missing pivots, or a failed arithmetic check.
"""
from hashlib import sha256
import math
import numpy as np

PRIMES = (65521, 65519, 65497)
assert all(all(p % d for d in range(2, math.isqrt(p)+1)) for p in PRIMES)


def cols(b):
    """Columns span the activation matrix. Remove only zeros and duplicates."""
    keep, seen = [], set()
    for i, v in enumerate(b.T):
        if np.any(v):
            key = (v + 0.).tobytes()
            if key not in seen:
                keep.append(i)
                seen.add(key)
    return keep


def residues(a, p):
    # Take any finite binary64 as its exact dyadic. Significands fit int64.
    assert a.dtype == np.float64 and np.isfinite(a).all() and p in PRIMES
    f, e = np.frexp(a)
    tab = np.array([pow(2, i-1073-53, p) for i in range(2098)], np.int64)
    return ((np.ldexp(f, 53).astype(np.int64) % p)*tab[e+1073]) % p


def eliminate(x, p, square=False):
    """Lexicographic pivots with row operations, residues in [0,p)."""
    a = np.array(x, np.int64, copy=True)
    m, n = a.shape
    assert m <= n and (not square or m == n)
    assert not a.size or (a.min() >= 0 and a.max() < p)
    if square:
        a = np.hstack([a, np.eye(n, dtype=np.int64)])
    pivots = []
    det = 1
    for j in range(n):
        i = len(pivots)
        if i == m:
            break
        ids = np.flatnonzero(a[i:, j])
        if not len(ids):
            if square:
                return None
            continue
        k = i+int(ids[0])
        if i != k:
            a[[i, k]] = a[[k, i]]
            det *= -1
        pivot = int(a[i, j])
        det = (det*pivot) % p
        row = (a[i]*pow(pivot, -1, p)) % p
        a -= a[:, j, None]*row[None, :]
        a %= p
        a[i] = row
        pivots.append(j)
    if len(pivots) != m:
        return None
    assert np.array_equal(a[:, pivots], np.eye(m, dtype=np.int64))
    return pivots, det, a[:, n:] if square else a


def directions(b, s, p):
    """Choose s rational null vectors using the reported invertible minor."""
    kept = cols(b)
    bp = residues(b[:, kept], p).T
    result = eliminate(bp, p)
    if result is None:
        return None
    piv, det, r = result
    free = sorted(set(range(b.shape[0])).difference(piv))
    if len(free) < s:
        return None
    v = np.zeros((b.shape[0], s), dtype=np.int64)
    # Values on the free rows are integers over Q. The pivot minor
    # uniquely sets the other entries in Q, with these same residues.
    for j, i in enumerate(free):
        v[i] = [pow(j+1, h, p) for h in range(s)]
    v[piv] = (-r[:, free] @ v[free]) % p
    assert not np.any(residues(b, p).T @ v % p)
    return dict(keep=kept, pivots=piv, det=det, free=free), v


def mod(a, p):
    # Every input and each exact multiple of p subtracted here is <2^52
    # in magnitude. Validate the quotient by checking the final range.
    assert np.isfinite(a).all() and np.max(np.abs(a)) < (1 << 51)
    out = a - np.floor(a/p)*p
    assert out.min() >= 0 and out.max() < p
    return out


def pin(a):
    return sha256(a.astype("<u2").tobytes()).hexdigest()


def invblock(a, p):
    """Invert using a square leading block. Absence of a pivot gives unknown."""
    n = len(a)
    if n <= 24:
        result = eliminate(a, p, square=True)
        if result is None:
            return None
        _, det, b = result
        return det, b.astype(np.float64)
    k = n//2
    result = invblock(a[:k, :k], p)
    if result is None:
        return None
    d, b = result
    x = mod(b @ a[:k, k:], p)
    w = mod(a[k:, :k] @ b, p)
    other = invblock(mod(a[k:, k:] - a[k:, :k] @ x, p), p)
    if other is None:
        return None
    f, y = other
    u = mod(x @ y, p)
    return d*f % p, np.block([[mod(b + u @ w, p), mod(-u, p)],
                             [mod(-y @ w, p), y]])


def minor(a, p, tick, block=384):
    """A nonzero determinant witness via Schur elimination in checked range."""
    m = len(a)
    assert 0 < m <= 8192 and m == a.shape[1] and 1 <= block <= 1024
    assert a.min() >= 0 and a.max() < p and a.dtype == np.int64
    assert m*p**2 + p < (1 << 51)
    ident = pin(a)
    a = np.ascontiguousarray(a, dtype=np.float64)
    ds = []
    while len(a):
        tick()
        k = min(block, len(a))
        result = invblock(a[:k, :k], p)
        if result is None:
            return None
        d, inv = result
        assert d != 0 and np.array_equal(mod(a[:k, :k] @ inv, p), np.eye(k))
        ds.append(d)
        if k == len(a):
            break
        # Keep intermediates small. Each dot has at most block terms.
        w = mod(inv @ a[:k, k:], p)
        for start in range(k, len(a), 256):
            tick()
            chunk = a[start:start+256]
            chunk[:, k:] = mod(chunk[:, k:] - chunk[:, :k] @ w, p)
        a = a[k:, k:]
    return dict(det=math.prod(ds) % p, block=block, pivots=ds, residue_sha256=ident)


def test(a, b, h, width, s, tick=lambda: None):
    """Tests a fixed frame, first using 65521 and then two fallback witnesses."""
    m, k = a.shape
    t = b.shape[1]+s
    n = k-t
    g = m//width
    assert h.shape == a.shape and b.shape[0] == k
    assert 0 < m <= 8192 and k <= 8192 and t <= 128
    assert 1 <= s <= t and n*s >= g and m % width == 0
    failed = []
    info = dict(s=s, left=n, right=t, width=width, g=g, failed=failed)
    for p in PRIMES:
        tick()
        direct = directions(b[-t:], s, p)
        if direct is None:
            failed.append([p, "activation minor"])
            continue
        frame, v = direct
        z = (residues(h[:, -t:], p) @ v) % p
        # Use the first g columns in (direction, left coordinate) order.
        al = residues(a[:, :min(n, g)], p)
        rows = np.empty((g, g), np.int64)
        for j in range(s):
            first = n*j
            if first >= g:
                break
            size = min(n, g-first)
            block = (al[:, :size]*z[:, j, None]).reshape(g, width, size)
            rows[:, first:first+size] = block.sum(1) % p
        cert = minor(rows, p, tick)
        if cert is not None:
            return dict(**info, certified=True, prime=p, frame=frame, response=cert)
        failed.append([p, "response pivot"])
    return dict(**info, certified=False)


def minimum(m, k, r):
    for s in range(1, k-r):
        if s*(k-r-s) >= m:
            return s
    raise ValueError("not enough coordinates")
