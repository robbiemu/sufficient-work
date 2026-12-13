"""Independent positive-support occupancy intervals, norm codes and FP32 observer."""
from bisect import bisect_left
from fractions import Fraction as F
from math import ceil, isqrt

import numpy as np

from common import DIM, PREC, T, UNIT, decode, digest, grid, pad, sqnorms


def weight_bounds(tickets, dots, maxima):
    lower, upper = (np.empty(dots.shape, dtype=object) for _ in range(2))
    for h, maximum in enumerate(maxima):
        triples = [tickets.point(int(maximum) - int(x)) for x in dots[:, h]]
        lower[:, h] = [x[1] for x in triples]
        upper[:, h] = [x[2] for x in triples]
    return lower, upper


POW_SCALE = 1 << 112


def power_interval(nlo, nhi, addition_lo, addition_hi, draws):
    lo = nlo * POW_SCALE // (nlo + addition_hi)
    hi = -(-nhi * POW_SCALE // (nhi + addition_lo))
    reslo = reshi = POW_SCALE
    for b in bin(draws)[2:]:  # left-to-right powers
        reslo = reslo * reslo // POW_SCALE
        reshi = -(-reshi * reshi // POW_SCALE)
        if b == "1":
            reslo = reslo * lo // POW_SCALE
            reshi = -(-reshi * hi // POW_SCALE)
    return reslo, reshi


def occupancy(lower, upper, proposal_ticks, draws, skip):
    """Rediscover competing-row acceptance vs first probe to a given address."""
    low_sum, high_sum = lower.sum(axis=0), upper.sum(axis=0)
    lo = hi = 0
    for i in range(len(lower)):
        if i in skip:
            continue
        lprod = hprod = POW_SCALE
        for h, d in enumerate(draws):
            wl, wh = lower[i, h], upper[i, h]
            if proposal_ticks is None:
                cl, ch = wl, wh
            else:
                cl = ch = int(proposal_ticks[i, h]) * (UNIT // T)
            ml, mh = power_interval(low_sum[h]-wl, high_sum[h]-wh, cl, ch, d)
            lprod = lprod * ml // POW_SCALE
            hprod = -(-hprod * mh // POW_SCALE)
        lo += POW_SCALE - hprod
        hi += POW_SCALE - lprod
    return lo, hi


def in_published(narrow, published):
    assert published[0] * POW_SCALE <= narrow[0] * (1 << 64)
    assert narrow[1] * (1 << 64) <= published[1] * POW_SCALE


def group4(a, pool):
    return np.concatenate((a[:pool].astype(object).reshape(-1, 4, a.shape[1]).sum(axis=1), a[pool:]))


S_CODES = [(128 + (c % 128)) << (c // 128) for c in range(266 * 128)]
S2_CODES = [s*s for s in S_CODES]


class ValueObserver:
    def __init__(self, words):
        self.e = grid(words)
        self.v = decode(words, self.e)
        energies = sqnorms(self.v)
        scaled = [int(x) << (2 * (140 + self.e)) for x in energies]
        codes = np.array([65535 if x == 0 else bisect_left(S2_CODES, x) for x in scaled], dtype="<u2")
        self.norm = np.array([0 if c == 65535 else S_CODES[c] for c in codes], dtype=object)
        assert all(0 <= s*s - x and (128*s)**2 <= x*129**2 for x, s in zip(scaled, self.norm))
        self.energy = energies
        self.codes = codes
        self.wire = pad(codes.tobytes())
        if not np.any(codes == 65535):
            lower = max(F(128), F(min(self.norm) * 128, 129))
            ratio = F(max(self.norm), 1) / lower
            t = F(499, 10000)
            self.draws = ceil(2 * (1 + (ratio + 1) * t / 3) * F(5075174, 1000000) / t**2)
        else:
            self.draws = None

    def check_extrema(self, published):
        assert self.draws == published["draws_per_head"]
        assert int(min(self.codes)) == published["minimum_code"]
        assert int(max(self.codes)) == published["maximum_code"]
        assert not published["contains_zero"]

    def output_words(self, ids, weight):
        v, w = self.v[ids], np.asarray(weight, dtype=object)
        num = w @ v
        den = int(w.sum()) << max(0, -self.e)
        return np.array([fp_nearest(int(z) << max(0, self.e), den) for z in num], dtype="<u4")

    def dense_audit(self, lower, upper):
        """Use per-coordinate sum of weighted absolute errors for the higher-precision words."""
        return Continuous(self, lower, upper)


def fp_units(word):
    w = int(word)
    sign, mag = divmod(w, 1 << 31)
    e, f = divmod(mag, 1 << 23)
    assert e < 255
    v = f if e == 0 else ((1 << 23) + f) << (e-1)
    return -v if sign else v


def fp_nearest(num, den):
    """Order exact distances to a binary64-estimated word and both neighbors."""
    if num == 0:
        return 0
    f = np.float32(F(num, den))
    candidates = [f, np.nextafter(f, np.float32(np.inf)), np.nextafter(f, np.float32(-np.inf))]
    words = [int(x.view(np.uint32)) for x in candidates if np.isfinite(x)]
    target = num << 149
    best = min(words, key=lambda w: (abs(fp_units(w)*den-target), w & 1))
    return 0 if fp_units(best) == 0 else best


class Continuous:
    def __init__(self, v, low, high):
        self.mass = sum(low)
        self.s2 = low @ v.energy
        factor = 1 << (149 + v.e)
        self.num = (low @ v.v) * factor
        self.diff = sum(high-low)
        self.abs_delta = (high-low) @ np.abs(v.v) * factor
        self.den = self.mass * self.s2 * factor**2

    def ceiling(self, words, require_target=True):
        x = np.array([fp_units(w) for w in words], dtype=object)
        residual = abs(self.num - self.mass * x) + self.abs_delta + self.diff * abs(x)
        sq = int(residual @ residual)
        if require_target:
            assert 400*sq <= self.den
        return (isqrt((10**24 * sq - 1) // self.den) + 1 if sq else 0)
