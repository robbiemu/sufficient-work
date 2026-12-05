#!/usr/bin/env python3
"""A paid value radius and a prefix score envelope for the P3 Eq.4 reader."""
import argparse
from hashlib import sha256
import json
from math import ceil
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np

from kv_cert_intervals import distance_upper, down, exp_bounds, positive_sum_bounds, scores, up
from kv_refinekv_rescore import exact_sum, pages, rounded

from directed import D, HEADS, Reader, decode, decode_tape, encode_up, groups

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


def probability_variation(data):
    """Upper TV from uniform using the prefix endpoints and mass interval."""
    cache = data.cache
    hl, hh = decode_tape(data.tape)
    mid = (cache.rlo + cache.rhi) * .5
    rad = (cache.rhi - cache.rlo) * .5
    rl, rh = scores(data.q, mid)
    rq = scores(np.abs(data.q), rad)[1]
    left, right = down(hl + down(rl - rq)), up(hh + up(rh + rq))
    wl, wh = exp_bounds(left, right)

    def blocks(x):
        return pages(x.T, cache.n).transpose(2, 0, 1)

    wl, wh = blocks(wl), blocks(wh)
    zl = np.maximum(data.coeff[0], positive_sum_bounds(wl)[0])
    zh = np.minimum(up(data.coeff[1] + data.coeff[2]), positive_sum_bounds(wh)[1])
    if not np.all((zl > 0) & (zl <= zh)):
        return np.ones_like(zh)
    pb_lo = np.maximum(0., down(wl / zh[..., None]))
    pb_hi = np.minimum(1., up(wh / zl[..., None]))
    c = cache.c
    valid = np.arange(wl.shape[2])[None, :] < c[:, None]
    excess = np.where(valid, np.maximum(0., up(pb_hi - down(1. / c[:, None]))), 0.)
    deficit = np.where(valid, np.maximum(0., up(up(1. / c[:, None]) - pb_lo)), 0.)
    return np.minimum(1., np.minimum(positive_sum_bounds(excess)[1], positive_sum_bounds(deficit)[1]))


def bounds_for_distortion(data, family):
    radius = up(value_radius(data.cache) / data.vhi)
    coefficient = np.minimum(1., up(radius*.5))[None, :]
    if family == "tv":
        coefficient = np.minimum(coefficient, up(radius[None, :] * probability_variation(data)))
    # The ideal normalized distortion term is
    # a ||nu_C - vbar_C|| / (2 Vhi). This upper constant follows from
    # convexity (radius) and the TV distance times twice that radius.
    high = up(data.coeff[1] * coefficient)
    code = encode_up(high)
    return decode(code)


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


def run(data, d_coeff, mode, ticks):
    r = DistortionReader(data, d_coeff)
    z0, m0 = r.z, r.m
    order = r.rank(weighted=mode == "weighted-first")
    used = opened = 0
    trajectory = []
    for j in range(ticks + 1):
        if r.can_stop():
            result = r.candidate()
            if np.all(result[1] <= down(.05)):
                return {**r.report(*result),
                        "trajectory_sha256": sha256(np.asarray(trajectory, dtype="<u4").tobytes()).hexdigest()}
        if j == ticks:
            break
        if j == ticks // 2:
            if mode.startswith("gd"):
                fraction = float(mode[2:])
                zpred = z0 + fraction * np.maximum(0., m0 - r.m)
                order = r.rank_reduction(zpred, np.full(HEADS, fraction))
                used = 0
            elif mode.startswith("g"):
                zpred = z0 + float(mode[1:]) * np.maximum(0., m0 - r.m)
                order = r.rank_at(zpred, weighted=True)
                used = 0
            elif mode in ("adaptive", "weighted"):
                order = r.rank(weighted=mode == "weighted")
                used = 0
            elif mode in ("learn", "learn-prior"):
                removed = np.maximum(0., m0 - r.m)
                actual = r.z
                rate = np.full(HEADS, .6875)
                if mode == "learn":
                    rate = np.divide(actual - z0, removed, out=rate, where=removed > 0.)
                    rate = np.clip(rate, 0., 1.)
                order = r.rank_reduction(actual, rate)
                used = 0
        target = data.p - data.p * (ticks - 1 - j) // ticks
        if target > opened:
            count = target - opened
            batch = order[used:used + count]
            r.expand(batch)
            trajectory.extend(map(int, batch))
            used += count
            opened = target
    raise ArithmeticError("precision fallback required")


def summarize(rows):
    buckets = {}
    for row in rows:
        name = row["id"][0]
        workload = name.split("-")[0]
        stride = "8k" if name.endswith("-8192") else "32k"
        buckets.setdefault((row["family"], row["ticks"], workload, stride), []).append(row)
    for key, cell in sorted(buckets.items()):
        fixed = [m for m in MODES if m not in ADAPTIVE]
        best = np.array([min(r["methods"][m]["bytes"] for m in fixed) for r in cell])
        normalized_best = best / [r["packed"] for r in cell]
        print(*key, len(cell), "envelope mean/p95",
              round(float(normalized_best.mean()), 7),
              round(float(np.sort(normalized_best)[ceil(.95*len(cell))-1]), 7))
        for m in cell[0]["methods"]:
            x = np.array([r["methods"][m]["bytes"] for r in cell])
            xx = x / [r["packed"] for r in cell]
            print(m, round(float(xx.mean()), 7), round(float(np.sort(xx)[ceil(.95*len(cell))-1]), 7),
                  "wins against fixed envelope", int(np.sum(x < best)), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fresh", type=Path)
    parser.add_argument("--heldout", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--early", action="store_true")
    parser.add_argument("--audit", action="store_true")
    parser.add_argument("--family", nargs="+", choices=("radius", "tv"), default=["radius", "tv"])
    parser.add_argument("--ticks", nargs="+", type=int, default=[32])
    args = parser.parse_args()
    options = SimpleNamespace(fresh=args.fresh, heldout=args.heldout, artifacts=Path("artifacts"),
                              early=args.early, audit=args.audit, panel="fresh", limit_streams=None)
    rows = []
    for identity, data in groups(options):
        for family in args.family:
            distortion = bounds_for_distortion(data, family)
            median = float(np.median(distortion / data.coeff[1]))
            for ticks in args.ticks:
                methods = {mode: run(data, distortion, mode, ticks) for mode in MODES}
                rows.append({**identity, "family": family, "ticks": ticks, "packed": data.packed,
                             "raw": data.bf16, "median_distortion_ratio": median, "methods": methods})
        if len(rows) % 16 == 0:
            print("processed", len(rows), identity["id"], flush=True)
    args.output.write_text(json.dumps(rows, allow_nan=False) + "\n")
    summarize(rows)


if __name__ == "__main__":
    main()
