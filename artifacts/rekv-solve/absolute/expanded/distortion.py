"""A paid value radius and a prefix score envelope for the P3 Eq.4 reader."""
from hashlib import sha256
from math import ceil
from types import SimpleNamespace
import numpy as np
from kv_cert_intervals import distance_upper, down, exp_bounds, positive_sum_bounds, scores, up
from kv_refinekv_rescore import exact_sum, pages, rounded
from directed import D, HEADS, Reader, decode, decode_tape, encode_up
TARGET = .05
FORECASTS = (0., .25, .5, .6875, .75, 1.)
MODES = ("fixed", "weighted-first", "g0", "g0.25", "g0.5", "g0.6875", "g0.75", "g1",
         "gd0", "gd0.25", "gd0.5", "gd0.6875", "gd0.75", "gd1",
         "adaptive", "weighted", "learn", "learn-prior")
ADAPTIVE = ("adaptive", "weighted", "learn", "learn-prior")

def value_radius(cache):
    """The stored value center and its error enclose the true mean."""
    if hasattr(cache, "rho"):
        return cache.rho
    vectors = pages(cache.values, cache.n)
    mask = np.arange(vectors.shape[1])[None, :] < cache.c[:, None]
    radius = distance_upper(vectors, cache.vcenter[:, None])
    cache.rho = up(np.where(mask, radius, 0.).max(axis=1) + cache.verr)
    return cache.rho

class DistortionReader(Reader):
    def __init__(self, data, pages_d):
        super().__init__(data)
        self.pages_d = pages_d
        self.remaining_d = exact_sum(pages_d)
        self.ledger["value_radius"] = ((8 * data.p + 127) // 128) * 128
        self.ledger["coeff_write"] += 12 * data.p

    @property
    def d(self):
        return rounded(self.remaining_d)

    def rank_at(self, z, weighted):
        ids = np.flatnonzero(self.closed)
        m = self.m
        den = z + m
        mm = self.data.coeff[2][:, ids]
        dd = self.pages_d[:, ids]
        values = mm / den[:, None] + dd / z[:, None]
        if weighted:
            values *= (m / den + self.d / z)[:, None]
        self.ledger["coeff_read"] += 36 * len(ids)
        self.ledger["sort"] += self.data.p + 16 * len(ids)
        self.rankings += 1
        return ids[np.lexsort((ids, -values.max(axis=0)))]

    def rank(self, weighted=False):
        return self.rank_at(self.z, weighted)

    def rank_reduction(self, z, gain_share):
        ids = np.flatnonzero(self.closed)
        m, d = self.m, self.d
        total = z + m
        margin, distortion = self.data.coeff[2][:, ids], self.pages_d[:, ids]
        weight = np.maximum(0., m / total + d / z - .0225)
        if not np.any(weight):
            weight = m / total + d / z
        gain = margin * gain_share[:, None]
        normalized_effect = ((z / total**2)[:, None] * margin + distortion / z[:, None]
                             + (m / total**2 + d / z**2)[:, None] * gain)
        score = weight @ normalized_effect
        self.ledger["coeff_read"] += 36 * len(ids) + HEADS * 24
        self.ledger["sort"] += self.data.p + 16 * len(ids)
        self.rankings += 1
        return ids[np.lexsort((ids, -score))]

    def expand(self, ids):
        super().expand(ids)
        self.remaining_d -= exact_sum(self.pages_d[:, ids])
        self.ledger["coeff_read"] += 12 * len(ids)

    def bounds(self):
        al, ah, mh = self.remaining
        zl = al + self.opened[0]
        zh = ah + self.opened[1]
        frac = up(np.array(mh / (zl + mh), dtype=float))
        dist = up(np.array(self.remaining_d / zl, dtype=float))
        risk = up(2. * up(frac + dist))
        return rounded(zl, down), rounded(zh, up), risk

    def report(self, y, bound, actual):
        result = super().report(y, bound, actual)
        totals = HEADS * 272
        result["totals"] += totals
        result["state"] += totals + 12 * self.data.p
        result["spill_each_batch"] += 2 * totals * self.batches
        return result
