"""Generate supplied test instances separately from sign selection."""

import hashlib
import numpy as np


def walsh(d):
    if d <= 0 or d & (d - 1):
        raise ValueError("need a power of two")
    h = np.ones((1, 1), np.int8)
    while len(h) != d:
        h = np.block([[h, h], [h, -h]])
    return h


def paley(p=127):
    # Type I at the fixed primes used here. The skew character matrix has zero diagonal.
    if p not in (7, 31, 127):
        raise ValueError("unsupported prime")
    t = np.arange(p)
    chi = np.full(p, -1, np.int8)
    chi[t * t % p] = 1
    chi[0] = 0
    h = np.ones((p + 1, p + 1), np.int8)
    h[1:, 1:] = chi[(t[:, None] - t) % p] - np.eye(p, dtype=np.int8)
    return h


def mixed(d, seed=26095641):
    if d not in (128, 256, 512):
        raise ValueError("unsupported order")
    rng = np.random.default_rng(seed)

    def scramble(h):
        n = len(h)
        a = h[rng.permutation(n)][:, rng.permutation(n)]
        return a * (1 - 2 * rng.integers(0, 2, size=n, dtype=np.int8))

    def double(a, b):
        a, b = scramble(a), scramble(b)
        return np.block([[a, b], [a, -b]])

    a, b = paley(), walsh(128)
    if d == 128:
        return np.ascontiguousarray(scramble(a))
    h = double(a, b)
    if d == 512:
        h = double(h, double(a, a))
    return np.ascontiguousarray(scramble(h))


def examples(row):
    h = mixed(512)
    first = np.where(row < 0, -1, 1).astype(np.int8)
    return dict(walsh=walsh(512), paley=np.kron(paley(), walsh(4)), mixed=h, aligned=h * h[0] * first)


def check(h):
    d = len(h)
    if h.shape != (d, d) or h.dtype != np.int8 or not ((h == 1) | (h == -1)).all():
        raise ValueError("expected a sign table")
    a = h.astype(np.float64)
    if not np.array_equal(a @ a.T, d * np.eye(d)):
        raise ValueError("input is not Hadamard")
    # Row and column signs disappear when dephasing. Compute binary rank by XOR.
    bits = h * h[:1, :] * h[:, :1] * h[0, 0] < 0
    pivots = {}
    for row in np.packbits(bits, axis=1):
        x = int.from_bytes(row.tobytes(), "little")
        while x:
            b = x.bit_length()
            if b not in pivots:
                pivots[b] = x
                break
            x ^= pivots[b]
    return dict(sha256=hashlib.sha256(h.tobytes()).hexdigest(), rank=len(pivots))
