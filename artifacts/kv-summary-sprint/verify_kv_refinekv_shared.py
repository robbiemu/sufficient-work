#!/usr/bin/env python3
"""Verify price and page-set witnesses for the fresh RefineKV panel.

Only the proposal step used an LP optimizer. Prices below are nonnegative
integers. BF16 endpoints use the repository's directed score, norm and exp
routines. The ideal Eq. 4 test gives the lower bound on necessary reads.
Positive witnesses retain Reader's additional finite-representation checks.
Counterfactual summaries and the choice of order are free. The fixed ledger
still charges one full initial ranking and one final candidate construction.
"""

import argparse
from fractions import Fraction
import gzip
from itertools import accumulate
import json
from pathlib import Path

import numpy as np

from kv_cert_intervals import (
    box_scores, down, exp_bounds, norm_bounds, positive_sum_bounds, scores,
    sum_bounds, up,
)
from kv_refinekv_rescore import (
    AHI, ALO, MT, RA, RA_HI, RB_HI, TLO, Group, Header, Reader, exact_sum,
)
from replay_kv_refinekv_rescore import expand_bf16, panel, verified_layer

UNIT = 1 << 60
MULTIPLIERS = ("9/8", "11/8", "7/4", "15/8", "2", "19/8", "3")


def fixed(x):
    """Convert a nonnegative binary64 array to integer units of 2^-1074."""
    assert np.isfinite(x).all() and (x >= 0).all()
    bits = x.view(np.uint64)
    exponent = (bits >> 52) & 2047
    mantissa = (bits & ((1 << 52) - 1)) | ((exponent != 0).astype(np.uint64) << 52)
    return mantissa.astype(object) << (np.maximum(exponent, 1) - 1).astype(object)


def low(x):
    return np.maximum(0., down(x))


def plane_bounds(data):
    """Enclose ideal margins, distortions, and gain with a common shift."""
    q, k, v = data.q, data.keys, data.values
    hdr = data.header
    counts = hdr.counts
    n = int(counts.sum())
    starts = np.arange(0, n, 32)

    def blocks(y):
        return np.pad(y[:, :n], ((0, 0), (0, -n % 32))).reshape(len(q), -1, 32)

    slo, shi = scores(q, k)
    cl = down(sum_bounds(blocks(slo))[0] / counts)
    ch = up(sum_bounds(blocks(shi))[1] / counts)
    # This pivot also keeps the wide box margins finite on the pinned panel.
    pivot = np.maximum(ch.max(axis=1), shi[:, n:].max(axis=1))[:, None] + 64.
    al, ah = exp_bounds(down(cl - pivot), up(ch - pivot))
    al, ah = low(counts * al), up(counts * ah)
    pl, ph = exp_bounds(down(slo - pivot), up(shi - pivot))
    zl, zh = positive_sum_bounds(blocks(pl))[0], positive_sum_bounds(blocks(ph))[1]
    suffix = fixed(ph[:, n:]).sum(axis=1)
    z0 = fixed(ah).sum(axis=1) + suffix
    zstar = fixed(zh).sum(axis=1) + suffix
    gl = np.maximum(0, fixed(zl) - fixed(ah))
    gh = fixed(zh) - fixed(al)
    assert np.all(gl <= gh)

    local = low(hdr.value_lo / data.vhi)
    box = box_scores(q, hdr.minimum, hdr.maximum)
    projected = tuple(tuple(f.reduceat(x[:, :n], starts, axis=1) for x in (slo, shi))
                      for f in (np.minimum, np.maximum))
    planes = {}
    for name, ((ll, lh), (hl, hh)) in (("box", box), ("true", projected)):
        dl = np.maximum(low(cl - lh), low(hl - ch))
        dh = np.maximum(up(ch - ll), up(hh - cl))
        neg_l, neg_h = exp_bounds(-dh, -dl)
        pos_l, pos_h = exp_bounds(down(down(cl - pivot) + dl), up(up(ch - pivot) + dh))
        tl, th = low(1. - neg_h), up(1. - neg_l)
        # cosh(d)-1 = exp(d) * (1-exp(-d))^2 / 2.
        margin_lo = fixed(low(low(.5 * counts * pos_l) * low(tl * tl)))
        margin_hi = fixed(up(up(.5 * counts * pos_h) * up(th * th)))
        distort_lo = fixed(low(low(local * al) * low(tl / up(1. + neg_h))))
        assert np.all(margin_lo <= margin_hi) and np.all(gl <= margin_hi)
        planes[name] = (margin_lo, margin_hi, distort_lo, dh)
    return planes, gl, gh, z0, zstar


def old_cap(ms, ds, z0s, gains):
    """Allow independent best removals for each of the three terms per head."""
    caps = []
    for m, d, z0, g in zip(ms, ds, z0s, gains):
        mm = [0, *accumulate(sorted(m))]
        dd = [0, *accumulate(sorted(d))]
        zz = [0, *accumulate(sorted(g, reverse=True))]
        left, right = 0, len(m) + 1
        while right - left > 1:
            h = (left + right) // 2
            z = z0 + zz[len(m) - h]
            if (39 * mm[h] + 40 * dd[h]) * z + 40 * mm[h] * dd[h] <= z * z:
                left = h
            else:
                right = h
        caps.append(left)
    return min(caps)


def price_cap(cost, budget, prices):
    """Bound how many shared full or short pages can stay closed."""
    assert np.all(cost >= 0) and np.all(budget > 0)
    assert len(prices) == len(budget) and all(type(p) is int and p >= 0 for p in prices)
    keep = (cost <= budget[:, None]).all(axis=0)
    # Nonnegative costs rule out an individually unaffordable page.
    eligible = cost[:, keep]
    separate = min(next((j for j, s in enumerate(accumulate(sorted(row))) if s > b),
                        len(row)) for row, b in zip(eligible, budget))
    lower = UNIT * eligible // budget[:, None]
    payments = np.asarray(prices, dtype=object) @ lower
    cap = (UNIT * sum(prices) + sum(max(0, UNIT**2 - w) for w in payments)) // UNIT**2
    return int(min(separate, cap)), separate, np.flatnonzero(keep)


def upper_terms(data, width):
    """Build counterfactual stop planes at the original Reader's pivot."""
    a = data.coeff
    gain = up(data.raw.mass[2] - a[ALO])
    box_d = a[RB_HI].copy()
    small = exp_bounds(-width, -width)[0]
    large = exp_bounds(width, width)[1]
    t = up(1. - small)
    m = up(up(up(.5 * a[AHI]) * large) * up(t * t))
    d = up(up(a[AHI] * data.header.value_hi) * np.minimum(1., up(t / down(1. + small))))
    yield "true/gain", up(data.vhi * m), d, down(a[ALO] + m)
    yield "exactM/boxD", up(data.vhi * gain), box_d, data.raw.mass[1]
    for key in MULTIPLIERS:
        m = up(gain * float(Fraction(key)))  # all the specified factors are dyadic
        yield key, up(data.vhi * m), box_d, down(a[ALO] + m)


def candidate(data, ledger, closed):
    """Verify one terminal set, independently of how its order was proposed."""
    reader = Reader(data, "fixed")
    reader.ledger = ledger.copy()
    reader.expand(np.flatnonzero(~closed))
    output, bound, error = reader.candidate()
    assert reader.can_stop() and np.all(bound <= down(.05))
    report = reader.report(output, bound, error)
    skips, rows = int(closed.sum()), int(data.header.counts[closed].sum())
    traffic = 512 * (len(data.keys) - rows) + 16 + 1980 * data.npages + 207 * skips
    assert report["traffic_bytes"] == traffic
    return {"skip": skips, "rows": rows, "traffic": traffic, "max_bound": float(bound.max())}


def verify(data, saved):
    P = data.npages
    grid = [j * P // 32 for j in range(33)]
    assert data.range_failure is None
    planes, gl, gh, z0, zstar = plane_bounds(data)
    systems = {}
    for tag, (m, mh, d, _) in planes.items():
        systems[tag + "/gain"] = (39 * m + 40 * d + gl, zstar, old_cap(m, d, z0, gh))
        systems[tag + "M/zeroD"] = (39 * m + gl, zstar, None)
        if tag == "box":
            systems["box/chord"] = (39 * m + 40 * d + mh, z0 + mh.sum(axis=1),
                                    old_cap(m, d, z0, mh))
    for tag in ("exactM/boxD", *MULTIPLIERS):
        f = Fraction(1 if tag == "exactM/boxD" else tag)
        a, b = f.numerator, f.denominator
        systems[tag] = ((39 * a + b) * gl + 40 * b * planes["box"][2], b * zstar, None)
    assert systems.keys() == saved["prices"].keys()
    regular = Reader(data, "fixed")
    regular.rank(initial=True)
    results = {}
    for name, (w, budget, old) in systems.items():
        cap, single, eligible = price_cap(w, budget, saved["prices"][name])
        on_grid = max(i for i in grid if i <= cap)
        results[name] = dict(old=old, single=single, cap=cap, grid=on_grid,
                             traffic_floor=512 * len(data.keys) + 16 + 1980 * P - 16177 * on_grid)
        if name == "box/gain" and cap:
            results[name]["singletons"] = {
                str(c): candidate(data, regular.ledger, np.arange(P) == c) for c in eligible}
    data.exponent.fill(0)
    data.coeff[MT] = data.coeff[RA] = 0.
    for name, m, d, t in upper_terms(data, planes["true"][3]):
        data.coeff[RA_HI], data.coeff[RB_HI], data.coeff[TLO] = m, d, t
        data.initial = exact_sum(data.coeff, data.exponent)
        mask = np.unpackbits(np.frombuffer(bytes.fromhex(saved["masks"][name]), dtype=np.uint8))
        assert len(mask) == 8 * ((P + 7) // 8) and not mask[P:].any()
        witness = candidate(data, regular.ledger, mask[:P].astype(bool))
        assert witness["skip"] in grid and witness["skip"] <= results[name]["grid"]
        assert witness["traffic"] >= results[name]["traffic_floor"]
        results[name]["witness"] = witness
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fresh", type=Path, required=True)
    parser.add_argument("--witnesses", type=Path, required=True)
    parser.add_argument("--artifacts", type=Path, default=Path("artifacts"))
    parser.set_defaults(panel="fresh", limit_streams=None)
    args = parser.parse_args()
    total = 0
    with gzip.open(args.witnesses, "rt") as stream:
        for _, _, _, folder, meta, layer, _, slots, _, digest in panel(args):
            n = meta["prefill_length"]
            fname = f"layer_{layer:02d}.npz"
            hashes = meta["layer_file_sha256"]
            with verified_layer(folder / fname, hashes) as a:
                qw, kw, vw, pos = (a[key] for key in ("q", "k", "v", "query_positions"))
            assert pos.tolist() == meta["query_positions"] and qw.shape == (len(pos), 12, 128)
            assert kw.shape == vw.shape == (meta["length"], 2, 128)
            assert all(x.dtype == np.uint16 for x in (qw, kw, vw))
            for g in range(2):
                keys, values = expand_bf16(kw[:, g]), expand_bf16(vw[:, g])
                hdr = Header.build(keys, values, n)
                for j in slots:
                    p = int(pos[j])
                    query = expand_bf16(qw[j, 6*g:6*g+6])
                    data = Group(hdr, query, keys[:p+1], values[:p+1], n)
                    saved = json.loads(next(stream))
                    assert saved["id"] == [meta["id"], layer, g, p]
                    stats = verify(data, saved)
                    row = dict(id=saved["id"], manifest=digest, layer=hashes[fname], prefill=n,
                               pages=data.npages, dense=512 * (p + 1), systems=stats)
                    print(json.dumps(row, allow_nan=False, separators=(",", ":")))
                    total += 1
        assert total == 96 and not stream.read()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("verification requires assertions enabled")
    main()
