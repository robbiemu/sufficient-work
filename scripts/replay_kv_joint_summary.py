#!/usr/bin/env python3
"""Certify exact-key scans with append-time key-conditioned value predictors.

The append state contains a value covariance, feature/value mixed moments and
value norm endpoints. A sealed prefix publishes an affine predictor, a bound
on the residual matrix's spectral norm, and a bound on its residual sum.
The query scans keys once, stores compact weights and page moments, and opens
whole value pages. The current pair is local. See the emitted byte ledgers for
feature accesses, compact-weight traffic and a full-record reread alternative.
"""

import argparse
from dataclasses import dataclass, replace
from functools import cache
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import sys

import numpy as np

from kv_cert_intervals import (
    distance_upper, down, exp_bounds, norm_bounds, positive_sum_bounds, scores, sqrt_upper, up,
)
from kv_cert_reference import adversarial_fixtures, dense_reference_bounds, reference_error_bounds
from replay_kv_compact_weight_scan import WeightCache, _rescale, dense_retry
from replay_kv_decoder_certificates import independent_dense, rounded_residual
from replay_kv_decoder_certificates import f32_endpoint, suffix_mass
from replay_kv_coded_value_scan import quantize
from replay_kv_decoder_headroom import load_layer, write_groups
from summarize_kv_certificate_rows import describe, percentile


WIDTH = 128
RECORD = 128
PAGE = 32
RANK = 8
CLASSES = 16
METHODS = ("mean", "classes16", "linear8")
EPS = np.finfo(np.float64).eps
FLOOR = 2.**-500
TOL = .05
SPAN = float(down(.64))


def uadd(a, b):
    return up(a + b)


def umul(a, b):
    return up(a * b)


def uabsnorm(a):
    return norm_bounds(a)[1]


def peak(a):
    return float(np.abs(a).max(initial=0.))


def fit_predictor(keys, values):
    """Greedy coordinate selection on the calibration feature/value covariance."""
    x = keys - keys.mean(axis=0)
    y = values - values.mean(axis=0)
    a = x.T @ x
    b = x.T @ y
    variance = a.diagonal().copy()
    chosen = []
    for _ in range(RANK):
        den = np.maximum(a.diagonal(), np.maximum(variance, 1.) * 1e-14)
        gain = (b * b).sum(axis=1) / den
        gain[chosen] = -np.inf
        j = int(gain.argmax())
        chosen.append(j)
        u = a[:, j] / np.sqrt(den[j])
        v = b[j] / np.sqrt(den[j])
        a -= np.outer(u, u)
        b -= np.outer(u, v)
    slope = np.linalg.lstsq(x[:, chosen], y, rcond=1e-8)[0].astype("<f4")
    threshold = np.median(keys[:, chosen[:4]], axis=0).astype("<f4")
    return np.asarray(chosen, dtype=np.uint8), slope, threshold


def calibration(args):
    prompts = [(path.parent, json.loads(path.read_text()))
               for path in sorted(args.traces.glob("*/prompt.json"))]
    prompts = [(p, meta) for p, meta in prompts
               if meta["split"] == "calibration" and meta["nominal_history_length"] == 16384]
    if len(prompts) != 8:
        raise ValueError("expected the eight original 16K calibration prompts")
    dims = np.empty((28, 2, RANK), np.uint8)
    slope = np.empty((28, 2, RANK, WIDTH), "<f4")
    threshold = np.empty((28, 2, 4), "<f4")
    for layer in range(28):
        xs = []
        ys = []
        for directory, meta in prompts:
            _, k, v, positions = load_layer(directory / f"layer_{layer:02d}.npz")
            # Only historical keys and values of calibration prompts enter the fit.
            inds = np.linspace(0, int(min(positions)) - 1, 512, dtype=np.int64)
            xs.append(k[inds])
            ys.append(v[inds])
        x = np.concatenate(xs)
        y = np.concatenate(ys)
        for group in range(2):
            dims[layer, group], slope[layer, group], threshold[layer, group] = (
                fit_predictor(x[:, group], y[:, group]))
    np.savez(args.output, dims=dims, slope=slope, threshold=threshold,
             prompts=np.asarray([m["id"] for _, m in prompts]))
    print(f"Fitted {len(dims) * 2} predictors from {len(prompts)} calibration prompts.")


def class_ids(keys, dims, threshold):
    cmp = keys[:, dims[:4]] >= threshold
    return (cmp @ np.array([1, 2, 4, 8], dtype=np.uint8)).astype(np.uint8)


def pack_labels(labels):
    if len(labels) % 2:
        labels = np.pad(labels, (0, 1))
    return labels[::2] | (labels[1::2] << 4)


def read_labels(packed, rows):
    return (packed[rows // 2] >> ((rows % 2) * 4)) & 15


def observed_features(name, keys, rows, dims, labels):
    count = len(rows)
    if name == "mean":
        return np.ones((count, 1))
    if name == "classes16":
        result = np.zeros((count, CLASSES))
        result[np.arange(count), read_labels(labels, rows)] = 1.
        return result
    return np.column_stack((np.ones(count), keys[np.ix_(rows, dims)]))


def spectral_upper(h, entry_error):
    """Enclose lambda_max(Htrue) given a symmetric H and a uniform entry error.

    A proposed shift and Cholesky factor need no accuracy assumption. The
    exact identity H = shift I - LL' - defect gives the one-sided bound.
    """
    d = len(h)
    scale = max(peak(h), FLOOR)
    proposal = float(up(max(0., np.linalg.eigvalsh(h)[-1]) + scale * 1e-8))
    shifted = np.eye(d) * proposal - h
    try:
        factor = np.linalg.cholesky(shifted)
    except np.linalg.LinAlgError:
        factor = np.zeros_like(h)
    defect = shifted - factor @ factor.T
    # Entry error in shift I - H - LL', including both subtractions.
    mag = uadd(uadd(proposal, peak(h)), umul(d, umul(peak(factor), peak(factor))))
    error = uadd(umul((d + 8) * 16 * EPS, mag), FLOOR)
    row_error = positive_sum_bounds(np.abs(defect), axis=1)[1].max()
    bound = uadd(proposal, uadd(row_error, umul(d, uadd(error, entry_error))))
    return float(sqrt_upper(bound))


@dataclass
class Summary:
    name: str
    beta: np.ndarray
    sigma: float
    rho: float
    prediction_cap: float
    mixed: np.ndarray | None = None
    mixed_error: float = 0.
    mixed_exponent: np.int16 = np.int16(0)


def publish(name, counts, feature_sum, value_sum, gram, z_peak, feature_peak, slope):
    f = len(feature_sum)
    n = int(counts.sum())
    if name == "linear8":
        offset = (value_sum - feature_sum[1:] @ slope.astype(np.float64)) / n
        beta = np.vstack((offset, slope)).astype("<f4")
    else:
        beta = (gram[:f, f:] / np.maximum(1, counts[:, None])).astype("<f4")
    if not np.isfinite(beta).all():
        # A finite predictor is always available, including at BF16 extremes.
        beta = np.zeros((f, WIDTH), dtype="<f4")
    b = beta.astype(np.float64)
    transform = np.vstack((-b, np.eye(WIDTH)))
    col = positive_sum_bounds(np.abs(transform), axis=0)[1].max()
    m = len(gram)
    err_m = uadd(umul(16 * (n + 4) * EPS * n, umul(z_peak, z_peak)), FLOOR)
    # Gamma for each dot/reduction and its inverse is bounded for n <= 2^25.
    # The two dense contractions and symmetrization add < 16(2m+8) eps times
    # max|Gram| times the squared maximum transform-column l1 norm.
    h = transform.T @ (gram @ transform)
    h = .5 * h + .5 * h.T
    err_h = uadd(umul(umul(col, col),
                      uadd(err_m, umul(16 * (2 * m + 8) * EPS, peak(gram)))), FLOOR)
    sigma = spectral_upper(h, err_h)
    residual_sum = value_sum - feature_sum @ b
    sum_error = uadd(umul(16 * (n + f + 12) * EPS * n, umul(z_peak, col)), FLOOR)
    rho = float(uadd(uabsnorm(residual_sum), umul(WIDTH, sum_error)))
    # Any row obeys ||sum_j |phi_j| |beta_j||| <= sum_j peak_j ||beta_j||.
    prediction_cap = float(positive_sum_bounds(umul(feature_peak, uabsnorm(b)), axis=0)[1])
    if name != "linear8":
        prediction_cap = float(uabsnorm(b).max())
    return Summary(name, beta, sigma, rho, prediction_cap)


def seal(keys, values, dims, slope, threshold, names=METHODS, full_moment=False):
    """Summarize a prefix at a 128-token boundary. No query is an argument.

    The grouped reductions batch the additive chronological append state.
    All error envelopes allow a sequential sum and any binary reduction tree.
    """
    n = len(values)
    if not 0 < n <= 2**25:
        raise ValueError("unsupported sealed prefix length")
    values = np.ascontiguousarray(values)
    vg = values.T @ values
    vs = values.sum(axis=0)
    vp = peak(values)
    vnorm = norm_bounds(values)
    cap = float(vnorm[1].max())
    labels = class_ids(keys, dims, threshold)
    packed = pack_labels(labels)
    kv = keys.T @ values if full_moment else None
    kp = peak(keys) if full_moment else None
    summaries = {}
    for name in names:
        if name == "linear8":
            x = np.column_stack((np.ones(n), keys[:, dims]))
            fs = x.sum(axis=0)
            counts = np.array([n])
            fpeak = np.abs(x).max(axis=0)
            zpeak = max(vp, max(fpeak))
            top, cross = x.T @ x, x.T @ values
        else:
            f = CLASSES if name == "classes16" else 1
            ids = labels if f > 1 else np.zeros(n, np.uint8)
            counts = np.bincount(ids, minlength=f)
            fs = counts.astype(np.float64)
            fpeak = np.ones(f)
            zpeak = max(1., vp)
            top = np.diag(fs)
            if f == 1:
                cross = vs[None, :]
            else:
                cross = np.zeros((f, WIDTH))
                for category in range(f):
                    cross[category] = values[ids == category].sum(axis=0)
        gram = np.block([[top, cross], [cross.T, vg]])
        summary = publish(name, counts, fs, vs, gram, zpeak, fpeak, slope)
        if full_moment:
            phi = observed_features(name, keys, np.arange(n), dims, packed)
            covariance = kv - (keys.T @ phi) @ summary.beta.astype(np.float64)
            # A single signed 16-bit power-of-two exponent normalizes the
            # matrix peak. Each binary16 payload entry decodes exactly.
            summary.mixed_exponent = np.int16(np.frexp(peak(covariance))[1])
            summary.mixed = np.ldexp(covariance, -int(summary.mixed_exponent)).astype("<f2")
            decoded = np.ldexp(summary.mixed.astype(np.float64), int(summary.mixed_exponent))
            # Each entry of K'V - (K'Phi) beta is accumulated with paths
            # of length at most n+f+4. Absolute products are bounded by
            # n*max|K| * (max|V| + max || |phi| |beta| ||).
            acc_error = uadd(umul(16*(n+len(fs)+8)*EPS*n,
                                  umul(kp, uadd(vp, summary.prediction_cap))), FLOOR)
            storage_error = uabsnorm(up(np.abs(covariance - decoded)).ravel())
            summary.mixed_error = float(uadd(storage_error, umul(WIDTH, acc_error)))
        summaries[name] = summary
    return summaries, packed, (float(vnorm[0].max()), cap)


@dataclass
class QueryCache:
    weights: WeightCache
    feature_headers: dict
    power_headers: dict
    span_diagnostic: dict
    logit_codes: bool
    score_error_norm: np.ndarray | None
    score_exponents: np.ndarray | None
    short_headers: bool = False


def half_cell(codes):
    """Dyadic nearest-half cell endpoints for nonnegative codes below 65504."""
    value = codes.astype(np.float64)
    before = np.nextafter(codes, np.float16(-np.inf)).astype(np.float64)
    after = np.nextafter(codes, np.float16(np.inf)).astype(np.float64)
    return np.maximum(0., .5*(before+value)), .5*(after+value)


@dataclass
class HalfPower:
    rank_square: np.ndarray
    codes: np.ndarray
    exponent: np.ndarray
    pages_per_record: int

    def interval(self, field):
        if field == 1:
            return self.rank_square, self.rank_square
        code = self.codes[(0, 0, 1, 2, 3)[field]]
        lo, hi = half_cell(code)
        if field == 0:
            return lo, hi
        power = self.exponent.astype(np.int16).repeat(self.pages_per_record, axis=1)
        if field == 3:
            power = 2*power
        return np.ldexp(lo, power), np.ldexp(hi, power)


def pack_headers(wide):
    """Physically pack record-local fields. The exact ranking field is copied."""
    tables = {}
    for block, power in wide.power_headers.items():
        ex = wide.score_exponents.astype(np.int16).repeat(RECORD//block, axis=1)
        fields = (power[0], np.ldexp(power[2], -ex), np.ldexp(power[3], -2*ex),
                  np.ldexp(power[4], -ex))
        codes = np.stack(fields).astype("<f2")
        if np.any(codes < 0) or np.any(codes > RECORD):
            raise ArithmeticError("invalid normalized half-power fields")
        tables[block] = HalfPower(power[1].copy(), codes, wide.score_exponents, RECORD//block)
    features = {name: header.astype("<f2") for name, header in wide.feature_headers.items()}
    if any(np.any((h < 0) | (h > RECORD)) for h in features.values()):
        raise ValueError("half feature headers require constant or indicator features")
    return replace(wide, feature_headers=features, power_headers=tables, short_headers=True)


def weight_points(codes, logit_codes):
    point = codes.astype(np.float64)
    return exp_bounds(point, point)[0] if logit_codes else point


def first_pass(query, keys, sealed, dims, labels, names, blocks, logit_codes=False):
    """One historical key pass, with 128-row local shifts and half weights."""
    n = len(keys) - 1
    heads = len(query)
    records = (n + RECORD - 1) // RECORD
    local = scores(query, keys[-1:])
    anchor = local[1][:, 0].copy()
    codes = np.empty((heads, n), np.float16)
    sh, masslo, masshi, err = (np.empty((heads, records)) for _ in range(4))
    fields = {"mean": 1, "classes16": CLASSES, "linear8": RANK + 1}
    feature_headers = {name: np.empty((sealed // RECORD, heads, fields[name]))
                       for name in names}
    powers = {block: np.empty((5 if logit_codes else 2, heads, sealed // block))
              for block in blocks}
    feature_error = np.zeros(heads) if logit_codes else None
    score_exponents = np.empty((heads, sealed//RECORD), np.int8) if logit_codes else None
    spans, span_lows = [], []
    for first in range(0, records, 8):
        last = min(first + 8, records)
        left, right = first * RECORD, min(last * RECORD, n)
        lo, hi = scores(query, keys[left:right])
        pad = last * RECORD - right
        if pad:
            lo, hi = (np.pad(x, ((0, 0), (0, pad)), constant_values=-np.inf)
                      for x in (lo, hi))
        shape = (heads, last - first, RECORD)
        lo, hi = lo.reshape(shape), hi.reshape(shape)
        a = hi.max(axis=2)
        anchor = np.maximum(anchor, a.max(axis=1))
        dlo, dhi = down(lo - a[:, :, None]), up(hi - a[:, :, None])
        low, high = exp_bounds(dlo, dhi)
        if pad:
            low[:, -1, -pad:] = high[:, -1, -pad:] = 0.
        if logit_codes:
            code = np.clip(.5 * dlo + .5 * dhi, -65504., 0.).astype(np.float16)
        else:
            code = ((low + high) * .5).astype(np.float16)
        point = weight_points(code, logit_codes)
        if pad:
            point[:, -1, -pad:] = 0.
        difference = np.maximum(up(point - low), up(high - point))
        difference = np.where((low == point) & (high == point), 0., difference)
        codes[:, left:right] = code.reshape(heads, -1)[:, :right-left]
        sh[:, first:last] = a
        masslo[:, first:last] = positive_sum_bounds(low, axis=2)[0]
        masshi[:, first:last] = positive_sum_bounds(high, axis=2)[1]
        err[:, first:last] = positive_sum_bounds(difference, axis=2)[1]
        end = min(last, sealed // RECORD)
        included = end - first
        if included <= 0:
            continue
        right = end * RECORD
        rows = np.arange(left, right)
        weights = point[:, :included].transpose(1, 0, 2)
        for name in names:
            phi = observed_features(name, keys, rows, dims, labels)
            feature_headers[name][first:end] = weights @ phi.reshape(included, RECORD, -1)
        for block, table in powers.items():
            pages = point[:, :included].reshape(heads, -1, block)
            sl = slice(left // block, right // block)
            table[0, :, sl] = pages.sum(axis=2)
            table[1, :, sl] = np.square(pages).sum(axis=2)
            if logit_codes:
                xp = -code[:, :included].astype(np.float64).reshape(heads, -1, block)
                table[2, :, sl] = xp.sum(axis=2)
                table[3, :, sl] = np.square(xp).sum(axis=2)
                table[4, :, sl] = (xp * pages).sum(axis=2)
        # The score-width comparison uses full pages and has no role in selection.
        spl = lo[:, :included].reshape(heads, -1, PAGE)
        sph = hi[:, :included].reshape(heads, -1, PAGE)
        spans.append(up(sph.max(axis=2) - spl.min(axis=2)))
        span_lows.append(np.maximum(0., down(spl.max(axis=2) - sph.min(axis=2))))
        if logit_codes:
            x = -code[:, :included].astype(np.float64)
            score_exponents[:, first:end] = np.frexp(x.max(axis=2))[1]
            # x is a binary16 value. This encloses the distance to the
            # true record-local score, including binary16 saturation.
            delta = np.maximum(up(-x - dlo[:, :included]), up(dhi[:, :included] + x))
            error = positive_sum_bounds(umul(delta, delta).reshape(heads, -1), axis=1)[1]
            feature_error = uadd(feature_error, error)
    spans = np.concatenate(spans, axis=1)
    span_lows = np.concatenate(span_lows, axis=1)
    span = {"full_page_heads": int(spans.size),
            "true_span_upper_at_most_0_64": int((spans <= SPAN).sum()),
            "true_span_lower_above_0_64": int((span_lows > .64).sum()),
            "min_true_span_lower": float(span_lows.min()),
            "true_span_upper_p50": float(np.median(spans)),
            "true_span_upper_p95": float(np.quantile(spans, .95)),
            "max_true_span_upper": float(spans.max())}
    return QueryCache(WeightCache(codes, sh, masslo, masshi, err, anchor, local),
                      feature_headers, powers, span, logit_codes,
                      sqrt_upper(feature_error) if logit_codes else None, score_exponents)


@dataclass
class Prefix:
    order: np.ndarray
    t: np.ndarray
    tail_norm_upper: np.ndarray
    first_upper: np.ndarray


def prefixes(cache, scale, zlo, block):
    header = cache.power_headers[block]
    if cache.short_headers:
        sumlo, sumhi = header.interval(0)
        page_square = header.rank_square
    else:
        sumlo, page_square = header[:2]
        sumhi = sumlo
    _, pages = page_square.shape
    per = RECORD // block
    multiplier = np.repeat(scale[:, :pages // per], per, axis=1)
    # Include the possible underflow in squaring a decoded weight.
    slo = np.maximum(0., down(sumlo * (1. - 8 * block * EPS)))
    first_hi = umul(up(sumhi * (1. + 8 * block * EPS)), multiplier)
    shi = uadd(up(page_square * (1. + 8 * block * EPS)), 2.**-900)
    slo = np.maximum(0., down(slo * multiplier))
    shi = umul(umul(shi, multiplier), multiplier)
    order = np.argsort(-(shi / zlo[:, None]**2).max(axis=0), kind="stable").astype("<i4")
    left = (len(order) - np.arange(len(order) + 1))[:, None] * block
    lower = suffix_mass(slo[:, order], WIDTH, upper=False)
    upper = suffix_mass(shi[:, order], WIDTH, upper=True)
    t = np.divide(lower, left, out=np.zeros_like(lower), where=left > 0)
    # t is the actual nonnegative binary64 point used in the output.
    square = uadd(up(upper - down(down(2. * t) * lower)),
                  umul(left, umul(t, t)))
    radius = sqrt_upper(np.maximum(0., square))
    radius[-1] = 0.
    return Prefix(order, t, radius, first_hi)


@dataclass
class ScoreFit:
    intercept: np.ndarray
    slope: np.ndarray
    tail_norm_upper: np.ndarray
    page_x_upper: np.ndarray
    page_x_lower: np.ndarray
    page_x_square_upper: np.ndarray
    x_max: np.ndarray


def score_fit(cache, scale, prefix, block):
    """Fit w to 1 and x, with x the distance below the final head shift.

    The fits may be arbitrary floating points. Every squared residual is
    checked using directed intervals for its five tail power sums.
    """
    power = cache.power_headers[block]
    records = (power.rank_square.shape[-1] if cache.short_headers else power.shape[2]) // (RECORD // block)
    sl = scale[:, :records].repeat(RECORD // block, axis=1)
    diff = cache.weights.overall_shift[:, None] - cache.weights.shift[:, :records]
    dl = np.maximum(0., down(diff)).repeat(RECORD // block, axis=1)
    dh = up(diff).repeat(RECORD // block, axis=1)

    def local_bounds(field):
        lo, hi = power.interval(field) if cache.short_headers else (power[field], power[field])
        lower = np.maximum(0., down(down(lo * (1. - 16*block*EPS)) - 2.**-900))
        upper = uadd(up(hi * (1. + 16*block*EPS)), 2.**-900)
        return lower, upper

    def lower(x):
        return np.maximum(0., down(x))

    (wlo, whi), (w2lo, w2hi), (xlo, xhi), (x2lo, x2hi), (wxlo, wxhi) = map(local_bounds, range(5))
    # Local x is minus the stored binary16 centered logit. Adding the
    # nonnegative shift difference moves it to the final query shift.
    w = lower(sl*wlo), umul(sl, whi)
    ww = lower(lower(sl*sl)*w2lo), umul(umul(sl, sl), w2hi)
    x = lower(xlo + lower(block*dl)), uadd(xhi, umul(block, dh))
    xx = (lower(lower(x2lo + lower(lower(2.*dl)*xlo)) + lower(block*lower(dl*dl))),
          uadd(uadd(x2hi, umul(umul(2., dh), xhi)), umul(block, umul(dh, dh))))
    wx = (lower(sl*lower(wxlo + lower(dl*wlo))),
          umul(sl, uadd(wxhi, umul(dh, whi))))

    def tails(interval):
        low, high = interval
        return (suffix_mass(low[:, prefix.order], WIDTH, upper=False),
                suffix_mass(high[:, prefix.order], WIDTH, upper=True))

    w_tail, ww_tail, x_tail, xx_tail, wx_tail = map(tails, (w, ww, x, xx, wx))
    count = ((len(prefix.order) - np.arange(len(prefix.order)+1)) * block)[:, None]
    divisor = np.maximum(1, count)
    def mid(pair):
        return .5 * pair[0] + .5 * pair[1]
    wbar, xbar = mid(w_tail) / divisor, mid(x_tail) / divisor
    second = mid(xx_tail)
    var = second - count*xbar*xbar
    cov = mid(wx_tail) - count*wbar*xbar
    b = np.divide(cov, var, where=var > 1e-12*np.maximum(second, 2.**-900),
                  out=np.zeros_like(cov))
    a = wbar - b*xbar
    finite = np.isfinite(a) & np.isfinite(b)
    a, b = np.where(finite, a, prefix.t), np.where(finite, b, 0.)
    a[-1] = b[-1] = 0.
    def signed_upper(coef_hi, interval):
        return umul(coef_hi, np.where(coef_hi >= 0., interval[1], interval[0]))
    # sum (w-a-bx)^2 = sum w^2 -2a sum w -2b sum wx
    #                   + n a^2 + 2ab sum x + b^2 sum x^2.
    sq = uadd(ww_tail[1], signed_upper(-2.*a, w_tail))
    sq = uadd(sq, signed_upper(-2.*b, wx_tail))
    sq = uadd(sq, umul(count, umul(a, a)))
    sq = uadd(sq, signed_upper(umul(2.*a, b), x_tail))
    sq = uadd(sq, umul(umul(b, b), xx_tail[1]))
    radius = sqrt_upper(np.maximum(0., sq))
    radius[-1] = 0.
    xmax = uadd(dh.max(axis=1), 65504.)
    return ScoreFit(a, b, radius, x[1], x[0], xx[1], xmax)


@dataclass
class ValueCode:
    codes: np.ndarray
    scales: np.ndarray
    headers: dict
    historical_norms: dict

    def read(self, rows):
        return np.multiply(self.codes[rows], self.scales[rows, None], dtype=np.float64)


@dataclass
class CodedRetryValues:
    """Supply chronological slices to the exact-shift retry without retaining raw V."""
    stream: ValueCode
    count: int
    current: np.ndarray

    @property
    def shape(self):
        return (self.count + 1, len(self.current))

    def __len__(self):
        return self.count + 1

    def __getitem__(self, rows):
        start, stop, step = rows.indices(len(self))
        if step != 1:
            raise ValueError("the coded fallback reads consecutive rows")
        historical = self.stream.read(slice(start, min(stop, self.count)))
        return np.vstack((historical, self.current)) if stop > self.count else historical


def encode_values(values, positions, blocks):
    """Same signed INT8 rows and upward binary32 scales as the fixed control."""
    codes, scales = quantize(values, np.abs(values).max(axis=1), 8)
    decoded = np.multiply(codes, scales[:, None], dtype=np.float64)
    errors = f32_endpoint(distance_upper(values, decoded), upper=True).astype("<f4")
    # Each online append updates one partial-block maximum. Keep snapshots
    # only to replay the four different historical prefix lengths.
    headers = {(int(n), block): np.maximum.reduceat(errors[:n], np.arange(0, n, block))
               for n in positions for block in blocks}
    lo, hi = norm_bounds(values)
    norms = {int(n): (float(lo[:n].max()), float(hi[:n].max())) for n in positions}
    return ValueCode(codes, scales, headers, norms)


def coded_error_prefix(code, n, sealed, block, prefix, tail_weights, fit):
    errors = code.headers[n, block].astype(np.float64)
    ep = errors[:len(prefix.order)][prefix.order]
    raw = umul(prefix.first_upper[:, prefix.order], ep)
    # Reversing the suffix helper yields a directed upper bound on each
    # prefix of the increasing selected set. Put the zero-length prefix first.
    mass = suffix_mass(raw[:, ::-1], WIDTH, upper=True)[::-1]
    units = suffix_mass(umul(block, ep[None, ::-1]), WIDTH, upper=True)[::-1]
    if sealed < n:
        rows = np.arange(sealed, n)
        # Online this valid tail is already a mandatory read. A per-block
        # error maximum is maintained as its rows arrive.
        tail = positive_sum_bounds(umul(up(tail_weights), errors[rows // block]), axis=1)[1]
        mass = uadd(mass, tail)
    xsum = xlower = xsquare = 0.
    if fit is not None:
        raw_x = umul(fit.page_x_upper[:, prefix.order], ep)
        xsum = suffix_mass(raw_x[:, ::-1], WIDTH, upper=True)[::-1]
        raw_lower = np.maximum(0., down(fit.page_x_lower[:, prefix.order] * ep))
        xlower = suffix_mass(raw_lower[:, ::-1], WIDTH, upper=False)[::-1]
        raw_xx = umul(fit.page_x_square_upper[:, prefix.order], ep)
        xsquare = suffix_mass(raw_xx[:, ::-1], WIDTH, upper=True)[::-1]
    return mass, units, xsum, xlower, xsquare, float(errors.max(initial=0.))


def compact_coefficient(cache, scale, rows):
    return weight_points(cache.weights.codes[:, rows], cache.logit_codes) * scale[:, rows // RECORD]


def predict(query_cache, summary, prefix, rescale, keys, values, sealed, dims, labels,
            caplo, caphi, block, value_code=None, query=None, fit=None):
    scale, _, _, local, zlo, zhi, weight_error = rescale
    n = len(values) - 1
    f = len(summary.beta)
    if np.any(zlo <= 0.) or caplo <= 0:
        return None, 0, 0, None
    den = .5 * zlo + .5 * zhi
    den_error = np.maximum(up(den - zlo), up(zhi - den))
    headers = query_cache.feature_headers[summary.name]
    feat = (headers * scale[:, :len(headers)].T[:, :, None]).sum(axis=0)
    beta = summary.beta.astype(np.float64)
    header_error = 0.
    if query_cache.short_headers:
        low_cell, high_cell = half_cell(headers)
        stored = headers.astype(np.float64)
        per_field = np.maximum(up(stored-low_cell), up(high_cell-stored))
        per_record = positive_sum_bounds(umul(per_field, uabsnorm(beta)), axis=2)[1]
        header_error = positive_sum_bounds(
            umul(per_record, scale[:, :len(headers)].T), axis=0)[1]
    base = feat @ beta
    boundary = np.arange(sealed, n)
    fetch = values.__getitem__ if value_code is None else value_code.read
    tail_weights = compact_coefficient(query_cache, scale, boundary)
    base += tail_weights @ fetch(boundary)
    base += local[:, None] * values[-1]
    # Every term in a baseline, opened residual or tail reduction has fewer
    # than n+records+f+32 rounded operations on its path. The forward error
    # uses sums of absolute row norms, including n*t when centering opened
    # rows. A separate absolute allowance covers subnormal arithmetic.
    slack = 32. * (n + len(query_cache.weights.shift.T) + f + 32) * EPS
    ep_mass, ep_count, ep_x, ep_xlo, ep_xx, max_error = (0.,)*6 if value_code is None else (
        coded_error_prefix(value_code, n, sealed, block, prefix, tail_weights, fit))
    magnitude = uadd(uadd(caphi, max_error), summary.prediction_cap)
    intercept = prefix.t
    slope = np.zeros_like(intercept)
    anchor = query_cache.weights.overall_shift
    mixed_point = np.zeros_like(base)
    mixed_error = mixed_norm = xmax = score_error = 0.
    if fit is not None:
        mixed = np.ldexp(summary.mixed.astype(np.float64), int(summary.mixed_exponent))
        mixed_lo, mixed_hi = scores(query, mixed.T)
        mixed_point = .5*mixed_lo + .5*mixed_hi
        mixed_error = uabsnorm(np.maximum(up(mixed_point-mixed_lo), up(mixed_hi-mixed_point)))
        q_scale = umul(uabsnorm(query), sqrt_upper(1./WIDTH))
        mixed_error = uadd(mixed_error, umul(q_scale, summary.mixed_error))
        mixed_norm, xmax = uabsnorm(mixed_point), fit.x_max
        score_error = query_cache.score_error_norm

    def bounds(a, b, tail_radius):
        aa, bb = np.abs(a), np.abs(b)
        mass = uadd(umul(2., uadd(zhi, weight_error)), umul(n, uadd(aa, umul(bb, xmax))))
        forward = uadd(umul(magnitude, mass), umul(bb, mixed_norm))
        if query_cache.short_headers:
            forward = uadd(forward, header_error)
        numerical = uadd(umul(slack, forward), FLOOR)
        if query_cache.short_headers:
            numerical = uadd(numerical, header_error)
        extra = uadd(umul(summary.sigma, umul(bb, score_error)), umul(bb, mixed_error))
        structural = uadd(umul(summary.sigma, tail_radius), extra)
        structural = uadd(structural, umul(summary.rho, uadd(aa, umul(bb, np.abs(anchor)))))
        poly_l1 = uadd(umul(ep_count, aa), umul(ep_x, bb))
        if fit is not None and value_code is not None:
            # On opened records also use Cauchy with weights equal to their
            # per-record code-error caps. This retains the cancellation in
            # a+b*x around the large shared shift.
            twice_ab = umul(2.*a, b)
            cross = umul(twice_ab, np.where(twice_ab >= 0., ep_x, ep_xlo))
            square = uadd(uadd(umul(umul(a, a), ep_count), cross), umul(umul(b, b), ep_xx))
            poly_l1 = np.minimum(poly_l1, sqrt_upper(umul(ep_count, np.maximum(0., square))))
        coded = uadd(ep_mass, poly_l1)
        numerator = uadd(uadd(umul(caphi, weight_error), structural), uadd(numerical, coded))
        return numerical, structural, coded, numerator

    numeric, structural, code_error, numerator_error = bounds(intercept, slope, prefix.tail_norm_upper)
    if fit is not None:
        alt = bounds(fit.intercept, fit.slope, fit.tail_norm_upper)
        better = alt[3] < numerator_error
        intercept = np.where(better, fit.intercept, intercept)
        slope = np.where(better, fit.slope, slope)
        numeric, structural, code_error, numerator_error = (
            np.where(better, x, y) for x, y in zip(alt, (numeric, structural, code_error, numerator_error)))
    target = down(down(down(TOL) * caplo) * zlo)
    candidates = np.flatnonzero(np.all(numerator_error <= target, axis=1))
    if not len(candidates):
        return None, 0, 0, None
    chosen = int(candidates[0])
    previous = 0
    weighted = np.zeros_like(base)
    unweighted = np.zeros(WIDTH)
    xweighted = np.zeros_like(base)
    # Keep the opened aggregates, so changing coefficients does not reread V.
    while True:
        pages = prefix.order[previous:chosen]
        rows = (pages[:, None] * block + np.arange(block)).ravel()
        phi = observed_features(summary.name, keys, rows, dims, labels)
        residual = fetch(rows) - phi @ beta
        compact = query_cache.weights.codes[:, rows]
        opened_weights = weight_points(compact, query_cache.logit_codes) * scale[:, rows // RECORD]
        weighted += opened_weights @ residual
        unweighted += residual.sum(axis=0)
        if fit is not None:
            # Mathematical x = final shift - record shift - centered logit.
            # All terms after the shift difference are nonnegative. The
            # forward allowance covers its two rounded operations.
            xhat = ((anchor[:, None] - query_cache.weights.shift[:, rows // RECORD])
                    - compact.astype(np.float64))
            xweighted += xhat @ residual
        num = base + weighted - intercept[chosen, :, None] * unweighted
        num -= slope[chosen, :, None] * (xweighted + mixed_point)
        candidate = num / den[:, None]
        residual_error = uadd(rounded_residual(num, den, candidate),
                              umul(den_error, uabsnorm(candidate)))
        total = uadd(numerator_error[chosen], residual_error)
        if np.all(np.isfinite(candidate)) and np.all(total <= target):
            radii = {"certified_upper": float(up(up(total / zlo) / caplo).max()),
                     "spectral_upper": float(up(up(structural[chosen] / zlo) / caplo).max()),
                     "weight_upper": float(up(up(umul(caphi, weight_error) / zlo) / caplo).max()),
                     "value_code_upper": float(up(up(code_error[chosen] / zlo) / caplo).max()),
                     "nonzero_slope_heads": int(np.count_nonzero(slope[chosen])),
                     "feature_header_upper": float(up(up(header_error / zlo) / caplo).max()),
                     "arithmetic_upper": float(up(up(uadd(numeric[chosen], residual_error) /
                                                    zlo) / caplo).max())}
            return candidate, chosen, chosen - int(candidates[0]), radii
        if chosen == len(prefix.order):
            return None, chosen, chosen - int(candidates[0]), None
        previous, chosen = chosen, chosen + 1


def traffic(n, sealed, summary, order, chosen, block, retry, coded, projected=False, short_headers=False):
    records = (n + RECORD - 1) // RECORD
    selected = chosen * block
    tail = n - sealed
    value_rows = tail + selected
    hit = len(np.unique((order[:chosen] * block) // RECORD))
    raw_key = n * 2 * WIDTH
    row_bytes = WIDTH + 4 if coded else 2 * WIDTH
    value_bytes = value_rows * row_bytes
    feat = selected * (2 * RANK if summary.name == "linear8" else 0)
    labels = (sealed + selected) // 2 if summary.name == "classes16" else 0
    dims = RANK if summary.name == "linear8" else 0
    # beta is actually binary32. Five binary64 scalars hold sigma, rho,
    # the prediction cap and two value-norm endpoints.
    error_headers = 4 * ((n + block - 1) // block) if coded else 0
    mixed_bytes = summary.mixed.nbytes + 10 if projected else 0
    metadata = summary.beta.nbytes + 40 + dims + error_headers + mixed_bytes
    # The exact-shift retry makes two more K passes and reads all V in
    # the already-stored format. The current pair remains local.
    retry_bytes = n * (4 * WIDTH + row_bytes) if retry else 0
    backing = raw_key + value_bytes + feat + labels + metadata + retry_bytes
    page_count = sealed // block
    # Each field is transferred once in each direction; code reads occur
    # only for opened data. The order is a 32-bit physical-page index.
    compact = 6 * 2 * (n + value_rows)
    weight_header = 2 * records * 6 * 4 * 8
    feature_header = 2 * (sealed // RECORD) * 6 * len(summary.beta) * (2 if short_headers else 8)
    power_bytes = ((16 if projected else 10) if short_headers else (40 if projected else 16))
    page_header = 2 * page_count * 6 * power_bytes
    if projected:
        page_header += 2 * 6 * 8  # Full-prefix score error norms.
        if short_headers:
            page_header += 2 * (sealed // RECORD) * 6  # One signed scale byte per head/record.
    index = 2 * page_count * 4
    temporary = compact + weight_header + feature_header + page_header + index
    physical = (hit * RECORD + tail) * row_bytes
    # If feature gathering transfers a whole raw key record, it pays for
    # each touched 128-token record in addition to the initial full key scan.
    physical_key = hit * RECORD * 2 * WIDTH if feat else 0
    physical_labels = (hit * RECORD - selected) // 2 if summary.name == "classes16" else 0
    physical_backing = backing - value_bytes - feat + physical + physical_key + physical_labels
    # If the derived Prefix and ScoreFit arrays spill, charge these arrays
    # one write and one read on top of the precomputed compact-header ledger.
    derived = 6 * 8 * (3*page_count + 2 + (6*page_count + 4 if projected else 0))
    return {"selected_pages": chosen, "sealed_pages": page_count, "selected_rows": selected,
            "tail_rows": tail, "value_rows": value_rows, "touched_128_records": hit + int(tail > 0),
            "key_bytes": raw_key, "value_bytes": value_bytes, "raw_value_bytes": 0 if coded else value_bytes,
            "coded_value_bytes": value_bytes if coded else 0, "value_error_header_bytes": error_headers,
            "feature_key_reread_bytes": feat,
            "label_bytes": labels, "published_metadata_bytes": metadata, "mixed_moment_bytes": mixed_bytes,
            "dense_retry_bytes": retry_bytes, "backing_bytes": backing,
            "weight_code_traffic": compact, "weight_header_traffic": weight_header,
            "feature_header_traffic": feature_header, "page_header_traffic": page_header,
            "index_traffic": index, "temporary_traffic": temporary,
            "modeled_total_bytes": backing + temporary,
            "derived_prefix_field_bytes": derived,
            "modeled_with_prefix_field_spill_bytes": backing + temporary + 2*derived,
            "induced_128_value_bytes": backing - value_bytes + physical,
            "induced_128_full_key_value_bytes": physical_backing,
            "induced_128_full_key_value_modeled_bytes": physical_backing + temporary}


def run_group(query, keys, values, summaries, labels, historical_cap, dims, blocks,
              directed=False, value_code=None, projected=False, short_headers=False):
    n = len(values) - 1
    sealed = n // RECORD * RECORD
    if value_code is None:
        tail_lo, tail_hi = norm_bounds(values[sealed:])
    else:
        # The original tail values have been encoded. Their true norm cap
        # was maintained at append, covering all rows through n-1.
        historical_cap = value_code.historical_norms[n]
        tail_lo, tail_hi = norm_bounds(values[-1:])
    caplo = max(historical_cap[0], tail_lo.max())
    caphi = max(historical_cap[1], tail_hi.max())
    wide = first_pass(query, keys, sealed, dims, labels, summaries, blocks, projected)
    cache_ = pack_headers(wide) if short_headers else wide
    rescale = _rescale(cache_.weights)
    dense = independent_dense(query, keys, values)

    @cache
    def exact_reference():
        return dense_reference_bounds(query, keys, values)

    @cache
    def dense_completion():
        if value_code is None:
            out, passed = dense_retry(query, keys, values, caplo, caphi)
        else:
            source = CodedRetryValues(value_code, n, values[-1])
            # The fixed codec contributes at most .045 times the original
            # Vmax. The existing exact-shift routine checks .05 times its
            # lower endpoint, hence this call reserves at most .0045 Vmax
            # for numerical error. Every decoded row norm is <= 1.045 Vmax.
            numerical_scale = down(down(.09) * caplo)
            decoded_cap = umul(up(1.045), caphi)
            out, passed = dense_retry(query, keys, source, numerical_scale, decoded_cap)
        if not passed:
            raise ArithmeticError("dense retry did not certify its returned vector")
        return out

    out = {"history": n, "sealed": sealed, "dense_bytes": 2 * n * (2 * WIDTH),
           "fixed_int8_bytes": (3 * WIDTH + 4) * n + 16,
           "geometry": cache_.span_diagnostic, "methods": {}}
    if short_headers:
        out["wide_order_checked_for_page_sizes"] = []
    for block in blocks:
        prefix = prefixes(cache_, rescale[0], np.maximum(rescale[4], 2.**-400), block)
        if short_headers:
            control = prefixes(wide, rescale[0], np.maximum(rescale[4], 2.**-400), block)
            if not np.array_equal(prefix.order, control.order):
                raise ArithmeticError("changing header precision changed the shared page order")
            out["wide_order_checked_for_page_sizes"].append(block)
        score = score_fit(cache_, rescale[0], prefix, block) if projected else None
        pairs = [(name, summary, fit) for name, summary in summaries.items()
                 for fit in ((None, score) if projected else (None,))]
        for name, summary, fit in pairs:
            if caphi:
                x, chosen, extra, radii = predict(
                    cache_, summary, prefix, rescale, keys, values, sealed, dims, labels,
                    caplo, caphi, block, value_code, query, fit)
            else:
                x = np.zeros((len(query), WIDTH))
                chosen = extra = 0
                radii = {key: 0. for key in ("certified_upper", "spectral_upper",
                                              "weight_upper", "value_code_upper", "arithmetic_upper",
                                              "nonzero_slope_heads", "feature_header_upper")}
            retry = x is None
            if retry:
                x = dense_completion()
                radii = {"certified_upper": TOL, "spectral_upper": None,
                         "weight_upper": None, "value_code_upper": None, "arithmetic_upper": None,
                         "nonzero_slope_heads": 0, "feature_header_upper": None}
            observed = float((np.linalg.norm(x - dense, axis=1) / caplo).max()) if caphi else 0.
            exact = None
            if directed or observed > radii["certified_upper"] + 1e-12 or retry:
                exact = float(reference_error_bounds(x, exact_reference())[1].max())
                if exact > radii["certified_upper"] or exact > TOL:
                    raise ArithmeticError(f"independent reference failed for {name}/{block}: {exact}")
            result = traffic(n, sealed, summary, prefix.order, chosen, block, retry,
                             value_code is not None, fit is not None, short_headers)
            if not short_headers:
                radii.pop("feature_header_upper", None)
            result.update(radii)
            result.update({"observed_error": observed, "directed_error_upper": exact,
                           "dense_retry": retry, "prefix_extensions": extra,
                           "sigma_over_vmax": summary.sigma / caplo if caphi else 0.,
                           "residual_sum_over_vmax": summary.rho / caplo if caphi else 0.,
                           "prediction_cap_over_vmax": summary.prediction_cap / caplo if caphi else 0.})
            suffix = "_int8" if value_code is not None else ""
            if projected:
                suffix += "_score1" if fit is not None else "_score0"
            if short_headers:
                suffix += "_half_headers"
            out["methods"][f"{name}_{block}{suffix}"] = result
    return out


def evaluate(args):
    with np.load(args.codebook, allow_pickle=False) as f:
        dims, beta, threshold = (f[x] for x in ("dims", "slope", "threshold"))
    prompts = sorted(args.traces.glob("*/prompt.json"))
    rows = []
    for metadata in prompts:
        meta = json.loads(metadata.read_text())
        if (meta["split"] != args.split or meta["nominal_history_length"] != 16384
                or (args.prompt and meta["id"] not in args.prompt)):
            continue
        files = sorted(metadata.parent.glob("layer_*.npz"))
        files = [p for p in files if not args.layer or int(p.stem[6:]) in args.layer]
        group_ids = [(int(p.stem[6:]), g, qi) for p in files for g in range(2) for qi in range(4)]
        sample = set(sorted(group_ids, key=lambda x: sha256(
            f"{meta['id']}:{x[0]}:{x[1]}:{x[2]}".encode()).digest())[:args.audit_per_prompt])
        for path in files:
            layer = int(path.stem[6:])
            q, k, v, positions = load_layer(path)
            if q.shape != (4, 12, WIDTH) or k.shape != v.shape or k.shape[1:] != (2, WIDTH):
                raise ValueError(f"expected a frozen Qwen six-head grouped trace at {path}")
            if list(positions) != meta["query_positions"] or len(k) != meta["length"]:
                raise ValueError(f"capture positions disagree with manifest at {path}")
            for g in range(2):
                column = dims[layer, g]
                states = {}
                code = (encode_values(v[:max(positions), g], positions, args.blocks)
                        if args.values == "int8" else None)
                for qi, p in enumerate(map(int, positions)):
                    n = p // RECORD * RECORD
                    if n not in states:
                        states[n] = seal(k[:n, g], v[:n, g], column, beta[layer, g],
                                         threshold[layer, g], args.methods, args.score_moment)
                    row = run_group(q[qi, 6*g:6*g+6], k[:p+1, g], v[:p+1, g],
                                    *states[n], column, args.blocks,
                                    directed=(layer, g, qi) in sample, value_code=code,
                                    projected=args.score_moment, short_headers=args.compact_headers)
                    row.update({"prompt": meta["id"], "workload": meta["workload"],
                                "split": meta["split"], "layer": layer, "group": g, "slot": qi})
                    rows.append(row)
        print(f"{meta['id']}  {len(files)} layers  {len(rows)} cumulative groups",
              file=sys.stderr, flush=True)
    if not rows:
        raise ValueError("no matching trace groups")
    write_groups(args.output, rows)
    return rows


def report(rows):
    strata = {}
    for workload in sorted({r["workload"] for r in rows}):
        panel = [r for r in rows if r["workload"] == workload]
        small = sum(r["geometry"]["true_span_upper_at_most_0_64"] for r in panel)
        page_heads = sum(r["geometry"]["full_page_heads"] for r in panel)
        info = {"groups": len(panel), "prompts": len({r["prompt"] for r in panel}),
                "true_span_certified_at_most_0_64": small, "sealed_page_heads": page_heads,
                "true_span_lower_above_0_64": sum(r["geometry"]["true_span_lower_above_0_64"] for r in panel),
                "min_true_span_lower": min(r["geometry"]["min_true_span_lower"] for r in panel),
                "group_median_true_span": describe([r["geometry"]["true_span_upper_p50"] for r in panel]),
                "methods": {}}
        if any(r.get("wide_order_checked_for_page_sizes") for r in panel):
            info["groups_with_matched_wide_order"] = {
                str(block): sum(block in r.get("wide_order_checked_for_page_sizes", []) for r in panel)
                for block in (PAGE, RECORD)}
        for method in panel[0]["methods"]:
            entries = [r["methods"][method] for r in panel]
            record = {}
            for field in ("backing_bytes", "modeled_total_bytes", "induced_128_value_bytes",
                          "induced_128_full_key_value_bytes", "feature_key_reread_bytes", "label_bytes",
                          "published_metadata_bytes", "temporary_traffic", "index_traffic",
                          "weight_header_traffic", "page_header_traffic", "feature_header_traffic",
                          "weight_code_traffic", "mixed_moment_bytes",
                          "induced_128_full_key_value_modeled_bytes",
                          "modeled_with_prefix_field_spill_bytes"):
                record[field + "_over_dense"] = describe(
                    [m[field] / r["dense_bytes"] for m, r in zip(entries, panel)])
            for field in ("value_rows", "touched_128_records", "sigma_over_vmax",
                          "residual_sum_over_vmax", "prediction_cap_over_vmax", "observed_error",
                          "certified_upper"):
                record[field] = describe([m[field] for m in entries])
            record.update({
                "groups_backing_below_fixed_int8": sum(m["backing_bytes"] < r["fixed_int8_bytes"]
                                                      for m, r in zip(entries, panel)),
                "groups_modeled_total_below_fixed_int8": sum(
                    m["modeled_total_bytes"] < r["fixed_int8_bytes"] for m, r in zip(entries, panel)),
                "groups_backing_below_dense": sum(m["backing_bytes"] < r["dense_bytes"]
                                                  for m, r in zip(entries, panel)),
                "max_spectral_part": max((m["spectral_upper"] for m in entries
                                         if m["spectral_upper"] is not None), default=None),
                "max_weight_part": max((m["weight_upper"] for m in entries
                                       if m["weight_upper"] is not None), default=None),
                "max_arithmetic_part": max((m["arithmetic_upper"] for m in entries
                                            if m["arithmetic_upper"] is not None), default=None),
                "max_value_code_part": max((m["value_code_upper"] for m in entries
                                            if m["value_code_upper"] is not None), default=None),
                "dense_retries": sum(m["dense_retry"] for m in entries),
                "nonzero_slope_heads": sum(m["nonzero_slope_heads"] for m in entries),
                "max_observed_error": max(m["observed_error"] for m in entries),
                "prefix_extensions": sum(m["prefix_extensions"] for m in entries),
                "directed_groups": sum(m["directed_error_upper"] is not None for m in entries),
                "max_directed_error_upper": max((m["directed_error_upper"] for m in entries
                                               if m["directed_error_upper"] is not None), default=None),
            })
            info["methods"][method] = record
            if any("feature_header_upper" in m for m in entries):
                record["max_feature_header_part"] = max(
                    (m["feature_header_upper"] for m in entries
                     if m.get("feature_header_upper") is not None), default=None)
        strata[workload] = info
    return strata


def audit_summary(keys, values, dims, labels, summary):
    """Independent direct residual check, using fixed 128-row Gram reductions.

    Orthogonality and Gershgorin in an approximate eigenbasis bound the
    direct Gram. No accuracy assumption about the proposed basis is needed.
    """
    n, d = values.shape
    f = len(summary.beta)
    phi = observed_features(summary.name, keys, np.arange(n), dims, labels)
    r = values - phi @ summary.beta.astype(np.float64)
    ru = float(uabsnorm(values).max())
    row_error = uadd(umul(16*(f+8)*EPS, uadd(ru, summary.prediction_cap)), FLOOR)
    blocks = n // RECORD
    rb = r.reshape(blocks, RECORD, d)
    g = (rb.transpose(0, 2, 1) @ rb).sum(axis=0)
    g = .5*g + .5*g.T
    glost = uadd(umul(16*(RECORD+blocks+8)*EPS*n, umul(peak(r), peak(r))), FLOOR)
    _, q = np.linalg.eigh(g)
    qcol = positive_sum_bounds(np.abs(q), axis=0)[1].max()
    qscale = umul(qcol, qcol)
    orth = q.T @ q - np.eye(d)
    orth_err = uadd(positive_sum_bounds(np.abs(orth), axis=1)[1].max(),
                    umul(d, uadd(umul(16*(d+8)*EPS, qscale), FLOOR)))
    if orth_err >= 1.:
        raise ArithmeticError("independent eigenbasis did not enclose its conditioning")
    quad = q.T @ g @ q
    quad_err = uadd(umul(16*(2*d+8)*EPS, umul(qscale, peak(g))), FLOOR)
    bound = uadd(positive_sum_bounds(np.abs(quad), axis=1)[1].max(), umul(d, quad_err))
    eigen = uadd(up(bound / down(1.-orth_err)), umul(d, glost))
    sigma = float(uadd(sqrt_upper(eigen), umul(sqrt_upper(n), row_error)))
    rsum = rb.sum(axis=1).sum(axis=0)
    sum_err = uadd(umul(16*(RECORD+blocks+8)*EPS*n, peak(r)), FLOOR)
    rho = float(uadd(uabsnorm(rsum), uadd(umul(d, sum_err), umul(n, row_error))))
    result = {"direct_sigma_upper": sigma, "published_sigma_upper": summary.sigma,
              "direct_rho_upper": rho, "published_rho_upper": summary.rho}
    if summary.mixed is not None:
        kb = keys.reshape(blocks, RECORD, d)
        cc = (kb.transpose(0, 2, 1) @ rb).sum(axis=0)
        decoded = np.ldexp(summary.mixed.astype(np.float64), int(summary.mixed_exponent))
        direct = uabsnorm(up(np.abs(cc - decoded)).ravel())
        cross_err = uadd(umul(16*(RECORD+blocks+8)*EPS*n, umul(peak(keys), peak(r))), FLOOR)
        cross_err = uadd(umul(d, cross_err), umul(umul(n, uabsnorm(keys).max()), row_error))
        result.update({"direct_mixed_error_upper": float(uadd(direct, cross_err)),
                       "published_mixed_error_upper": summary.mixed_error})
    return result


def read_rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as f:
        return [json.loads(line) for line in f]


def compare(args):
    merged = {}
    expected = None
    for path in args.rows:
        seen = set()
        for row in read_rows(path):
            key = (row["prompt"], row["layer"], row["group"], row["slot"])
            if key in seen:
                raise ValueError(f"duplicate group in {path}")
            seen.add(key)
            if key in merged:
                old = merged[key]
                if any(row[field] != old[field] for field in
                       ("history", "workload", "sealed", "dense_bytes", "fixed_int8_bytes", "geometry")):
                    raise ValueError(f"mismatched paired observation {key}")
                if set(row["methods"]) & set(old["methods"]):
                    raise ValueError(f"duplicate method at {key}")
                old["methods"].update(row["methods"])
                if "wide_order_checked_for_page_sizes" in row:
                    old["wide_order_checked_for_page_sizes"] = row["wide_order_checked_for_page_sizes"]
            else:
                merged[key] = row
        if expected is not None and seen != expected:
            raise ValueError(f"group IDs differ in {path}")
        expected = seen
    rows = list(merged.values())
    if args.value_control_rows:
        control = {}
        for r in read_rows(args.value_control_rows):
            key = (r["prompt"], r["layer"], r["group"], r["position"])
            if key in control or r["history"] != r["position"]:
                raise ValueError(f"duplicate or mismatched coded-value control group {key}")
            control[key] = r
        for r in rows:
            key = (r["prompt"], r["layer"], r["group"], r["history"])
            v = control.pop(key)
            if (v["workload"] != r["workload"] or v["dense_bytes"] != r["dense_bytes"]
                    or v["methods"]["fixed_int8"]["logical_bytes"] != r["fixed_int8_bytes"]):
                raise ValueError(f"coded-value control disagrees with joint layout at {key}")
            r["adaptive_value_bytes"] = v["methods"]["adaptive_4_6_8"]["logical_bytes"]
        if control:
            raise ValueError("extra groups in coded-value control")
    strata = report(rows)
    for w, info in strata.items():
        panel = [r for r in rows if r["workload"] == w]
        by_prompt = {p: [i for i, r in enumerate(panel) if r["prompt"] == p]
                     for p in sorted({r["prompt"] for r in panel})}
        blocks = list(by_prompt.values())
        if len({len(b) for b in blocks}) != 1:
            raise ValueError("this paired bootstrap expects equal prompt sizes")
        rng = np.random.default_rng(20261130)
        draws = rng.integers(len(blocks), size=(args.bootstrap, len(blocks)))
        samples = np.asarray(blocks)[draws].reshape(args.bootstrap, len(panel))
        dense = np.asarray([r["dense_bytes"] for r in panel])
        fixed = np.asarray([r["fixed_int8_bytes"] for r in panel]) / dense
        def resample_p95(x):
            k = int(np.ceil(.95*len(x))) - 1
            return np.concatenate([np.partition(x[ix], k, axis=1)[:,k]
                                   for ix in np.array_split(samples, max(1,len(samples)//100))])
        def interval(x):
            return [percentile(x, .025), percentile(x, .975)]
        fixed95 = resample_p95(fixed)
        info["fixed_int8_over_dense"] = describe(fixed)
        if args.value_control_rows:
            adaptive = np.asarray([r["adaptive_value_bytes"] for r in panel]) / dense
            adaptive95 = resample_p95(adaptive)
            info["adaptive_value_over_dense"] = describe(adaptive)
        info["paired"] = {}
        distributions = {}
        for m, stats in info["methods"].items():
            for field in ("backing_bytes", "modeled_total_bytes"):
                x = np.asarray([r["methods"][m][field] for r in panel])/dense
                p95 = resample_p95(x)
                distributions[m,field] = x, p95
                stats[field + "_p95_prompt_bootstrap_95"] = interval(p95)
                stats[field + "_p95_minus_fixed_bootstrap_95"] = interval(p95-fixed95)
                if args.value_control_rows:
                    stats[field + "_vs_adaptive_value_control"] = {
                        "wins": int((x < adaptive).sum()), "ties": int((x == adaptive).sum()),
                        "p95_delta": percentile(x, .95)-percentile(adaptive, .95),
                        "p95_delta_prompt_bootstrap_95": interval(p95-adaptive95)}
        comparisons = []
        for m in info["methods"]:
            baseline = None
            if m.endswith("_half_headers"):
                baseline = m.removesuffix("_half_headers")
                if baseline.endswith("_score1"):
                    comparisons.append((m, baseline[:-1] + "0_half_headers"))
            elif m.endswith("_score1"):
                baseline = m[:-1] + "0"
            elif m.startswith(("classes16_", "linear8_")):
                baseline = "mean_" + m.split("_", 1)[1]
            comparisons.append((m, baseline))
        for m, baseline in comparisons:
            if baseline not in info["methods"]:
                continue
            comp = {}
            for field in ("backing_bytes", "modeled_total_bytes"):
                x, xp = distributions[m,field]
                y, yp = distributions[baseline,field]
                comp[field] = {"wins": int((x<y).sum()), "ties": int((x==y).sum()),
                               "losses": int((x>y).sum()),
                               "paired_fraction_delta": describe(x-y),
                               "p95_delta": percentile(x,.95)-percentile(y,.95),
                               "p95_delta_prompt_bootstrap_95": interval(xp-yp)}
            counts = np.asarray([r["methods"][baseline]["selected_rows"] -
                                 r["methods"][m]["selected_rows"] for r in panel])
            comp["saved_rows"] = {"sum": int(counts.sum()), "positive_groups": int((counts>0).sum()),
                                  "negative_groups": int((counts<0).sum()), **describe(counts)}
            info["paired"][m + "_vs_" + baseline] = comp
    report_ = {"numpy": np.__version__, "tolerance": TOL, "group_count": len(rows),
               "split": sorted({r["split"] for r in rows}), "prompt_bootstrap": args.bootstrap,
               "bootstrap_seed": 20261130, "trace_manifest_sha256": sha256(
                   (args.traces / "manifest.json").read_bytes()).hexdigest(),
               "calibration_sha256": sha256(args.codebook.read_bytes()).hexdigest(),
               "inputs": {path.name: sha256(path.read_bytes()).hexdigest() for path in args.rows},
               "strata": strata}
    if args.value_control_rows:
        report_["value_control_sha256"] = sha256(args.value_control_rows.read_bytes()).hexdigest()
    args.output.write_text(json.dumps(report_, allow_nan=False, indent=2) + "\n")


def audit_maxima(args):
    rows = read_rows(args.rows)
    selected = {}
    for workload in sorted({r["workload"] for r in rows}):
        panel = [r for r in rows if r["workload"] == workload]
        for name in panel[0]["methods"]:
            row = max(panel, key=lambda r: r["methods"][name]["observed_error"])
            key = row["prompt"], row["layer"], row["group"], row["slot"]
            selected.setdefault(key, (row, []))[1].append(name)
    with np.load(args.codebook, allow_pickle=False) as book:
        dims, slopes, tau = (book[x] for x in ("dims", "slope", "threshold"))
    results = []
    for (prompt, layer, group, qi), (original, names) in sorted(selected.items()):
        q, k, v, positions = load_layer(args.traces / prompt / f"layer_{layer:02d}.npz")
        n = int(positions[qi])
        s = n // RECORD * RECORD
        column = dims[layer, group]
        modes = sorted({name.split("_")[0] for name in names})
        blocks = sorted({int(name.split("_")[1]) for name in names})
        projected = any("_score" in name for name in names)
        coded = any("_int8" in name for name in names)
        short = any("_half_headers" in name for name in names)
        keys, values = k[:n+1, group], v[:n+1, group]
        summaries, labels, cap = seal(keys[:s], values[:s], column, slopes[layer, group],
                                       tau[layer, group], modes, projected)
        code = encode_values(values[:n], [n], blocks) if coded else None
        row = run_group(q[qi, 6*group:6*group+6], keys, values, summaries, labels, cap,
                        column, blocks, directed=True, value_code=code, projected=projected,
                        short_headers=short)
        checks = {}
        for name in names:
            new, old = row["methods"][name], original["methods"][name]
            for key in ("selected_pages", "backing_bytes", "modeled_total_bytes"):
                if new[key] != old[key]:
                    raise ArithmeticError(f"stored {key} changed for {name}")
            checks[name] = {"directed_error_upper": new["directed_error_upper"],
                            "original_observed_error": old["observed_error"],
                            "certified_upper": new["certified_upper"]}
        sums = {name: audit_summary(keys[:s], values[:s], column, labels, summary)
                for name, summary in summaries.items()}
        results.append({"prompt": prompt, "layer": layer, "group": group, "slot": qi,
                        "workload": original["workload"], "methods": checks,
                        "summary_checks": sums})
    args.output.write_text(json.dumps(results, allow_nan=False, indent=2) + "\n")


def bundle_audits(args):
    """Collect directed maxima and check all independently recomputed summary caps."""
    edge = json.loads(args.fixtures.read_text())
    result = {"fixtures": edge, "inputs": {}, "maxima": {}}
    counts = {"group_runs": 0, "method_maxima": 0, "summary_checks": 0, "mixed_checks": 0}
    ratios = {"sigma": 0., "rho": 0., "mixed_error": 0.}
    methods_max = all_max = 0.
    group_ids = set()
    for path in args.maxima:
        tests = json.loads(path.read_text())
        if path.name in result["maxima"]:
            raise ValueError(f"duplicate maxima file {path.name}")
        result["inputs"][path.name] = sha256(path.read_bytes()).hexdigest()
        result["maxima"][path.name] = tests
        for group in tests:
            group_ids.add((group["prompt"], group["layer"], group["group"], group["slot"]))
            counts["group_runs"] += 1
            for name, test in group["methods"].items():
                if not 0. <= test["directed_error_upper"] <= test["certified_upper"] <= TOL:
                    raise ArithmeticError(f"output maximum failed independent check for {name}")
                counts["method_maxima"] += 1
                all_max = max(all_max, test["directed_error_upper"])
                if name.removesuffix("_half_headers").endswith("int8_score1"):
                    methods_max = max(methods_max, test["directed_error_upper"])
            for name, check in group["summary_checks"].items():
                counts["summary_checks"] += 1
                counts["mixed_checks"] += "direct_mixed_error_upper" in check
                for item in ratios:
                    if f"direct_{item}_upper" in check:
                        num, den = (check[f"{kind}_{item}_upper"] for kind in ("direct", "published"))
                        if not 0. <= num <= den:
                            raise ArithmeticError(f"independent {item} cap exceeded stored cap for {name}")
                        ratios[item] = max(ratios[item], num / den if den else 0.)
    counts["distinct_capture_groups"] = len(group_ids)
    result.update({"counts": counts, "maximum_direct_over_published": ratios,
                   "largest_directed_error_upper": all_max, "largest_int8_score1_upper": methods_max,
                   "fixtures_sha256": sha256(args.fixtures.read_bytes()).hexdigest()})
    args.output.write_text(json.dumps(result, allow_nan=False, indent=2) + "\n")


def span_check():
    """Rational bounds for the proof's constants, byte crossover and fixture."""
    def expo(x):
        if not 0 <= x <= 1:
            raise ValueError("this scalar check expects an argument in [0,1]")
        term = low = Fraction(1)
        for i in range(1, 37):
            term = term*x/i
            low += term
        return low, low + (term*x/37)/(1-x/38)
    w = Fraction(16,25)
    d0, d1 = ((e-1)/w for e in expo(w))
    m0 = d0 / expo(1-1/d0)[1]
    m1 = d1 / expo(1-1/d1)[0]
    low, high = 1-1/m0, 1-1/m1
    assert Fraction("0.04963708") < low <= high < Fraction("0.04963710")
    assert high + Fraction(1, 2**14) < Fraction(1,20)
    dim = 128
    a = 2**137
    def width(limit):
        return (2*limit).bit_length()
    def size(b):
        fields = 2*dim*width(b*a) + dim**2*width(b*a*a)
        return (fields+7)//8
    crossover = next(b for b in range(1, 4097) if size(b)+35 < 512*b)
    assert crossover == 1154 and size(2048) == 592576
    # Half the rows have key +e0/2 and value +e1, the others both signs
    # reversed. With query 4e0 the mean logit is zero and t = (2/sqrt(128))e1.
    q = 2**120
    floor_root = isqrt(128*q*q)
    t0, t1 = Fraction(2*q, floor_root+1), Fraction(2*q, floor_root)
    e0, e1 = expo(2*t0)[0], expo(2*t1)[1]
    ref_lo, ref_hi = (e0-1)/(e0+1), (e1-1)/(e1+1)
    candidate = Fraction.from_float(float((t0/m1+t1/m0)/2))
    error = max(abs(candidate-ref_lo), abs(candidate-ref_hi))
    assert error < Fraction(1,20)
    return {"radius_lower": float(down(float(low))), "radius_upper": float(up(float(high))),
            "one_page_first_crossover": crossover, "page_bytes_2048": size(2048),
            "rounded_fixture_output": float(candidate), "fixture_error_upper": float(up(float(error)))}


def half_header_check():
    """Exhaust finite nonnegative header code cells through the 128-row maximum."""
    last = np.float16(RECORD).view(np.uint16).item()
    codes = np.arange(last + 1, dtype=np.uint16).view(np.float16)
    lo, hi = half_cell(codes)
    point = codes.astype(np.float64)
    if not np.all((lo <= point) & (point <= hi)) or not np.array_equal(lo[1:], hi[:-1]):
        raise ArithmeticError("half-header cells did not cover the supported range")
    low_interiors = np.nextafter(lo, hi).astype(np.float16)
    high_interiors = np.nextafter(hi, lo).astype(np.float16)
    if not np.array_equal(low_interiors, codes) or not np.array_equal(high_interiors, codes):
        raise ArithmeticError("half-header cell failed a round-trip interior probe")
    return {"nonnegative_codes_checked": len(codes), "first_cell": [lo[0], hi[0]],
            "last_cell": [lo[-1], hi[-1]], "max_supported_record": RECORD}


def self_check(short_headers=False):
    out = {"span": span_check(), "fixtures": {}}
    if short_headers:
        out["half_header_cells"] = half_header_check()
    for name, q, k, v in adversarial_fixtures():
        # Preserve each fixture's BF16 values and promote to the frozen
        # width. Repeat its chronological rows to exercise a real seal.
        query = np.pad(q, ((0, 0), (0, WIDTH-q.shape[1])))
        rows = np.arange(131) % len(k)
        keys = np.pad(k[rows], ((0, 0), (0, WIDTH-k.shape[1])))
        values = np.pad(v[rows], ((0, 0), (0, WIDTH-v.shape[1])))
        dims = np.arange(RANK)
        state = seal(keys[:128], values[:128], dims, np.zeros((RANK,WIDTH), "<f4"),
                     np.zeros(4), ("mean", "classes16"), True)
        code = encode_values(values[:-1], [130], [32])
        group = run_group(query, keys, values, *state, dims, (32,), directed=True,
                          value_code=code, projected=True, short_headers=short_headers)
        checks = {}
        for method, row in group["methods"].items():
            check = {"retry": row["dense_retry"], "certified_upper": row["certified_upper"],
                     "directed_upper": row["directed_error_upper"]}
            if row["dense_retry"]:
                key_bytes = 4*WIDTH*group["history"]
                coded_bytes = (WIDTH+4)*group["history"]
                if row["dense_retry_bytes"] != key_bytes + coded_bytes:
                    raise ArithmeticError("coded retry byte components disagree")
                check.update({"extra_key_bytes": key_bytes, "extra_coded_value_bytes": coded_bytes,
                              "extra_raw_value_bytes": 0, "total_retry_bytes": row["dense_retry_bytes"]})
            checks[method] = check
        out["fixtures"][name] = checks
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    fit = commands.add_parser("fit", help="learn predictors using the original calibration split")
    fit.add_argument("traces", type=Path)
    fit.add_argument("output", type=Path)
    audit = commands.add_parser("audit-maxima", help="independently enclose observed error maxima")
    for name in ("traces", "codebook", "rows", "output"):
        audit.add_argument(name, type=Path)
    bundle = commands.add_parser("bundle-audits", help="join and verify directed maximum audits")
    for name in ("output", "fixtures"):
        bundle.add_argument(name, type=Path)
    bundle.add_argument("maxima", nargs="+", type=Path)
    check = commands.add_parser("self-check")
    check.add_argument("output", type=Path)
    check.add_argument("--compact-headers", action="store_true")
    combine = commands.add_parser("compare", help="join matching sweeps and compare paired costs")
    for name in ("traces", "codebook", "output"):
        combine.add_argument(name, type=Path)
    combine.add_argument("rows", nargs="+", type=Path)
    combine.add_argument("--bootstrap", type=int, default=2000)
    combine.add_argument("--value-control-rows", type=Path,
                         help="match full fixed/adaptive value scans by prompt, layer, KV group and position")
    run = commands.add_parser("run")
    run.add_argument("traces", type=Path)
    run.add_argument("codebook", type=Path)
    run.add_argument("output", type=Path, help="paired group rows as JSONL or JSONL.GZ")
    run.add_argument("--summary", type=Path)
    run.add_argument("--split", default="evaluation", choices=("evaluation", "calibration"))
    run.add_argument("--layer", type=int, action="append")
    run.add_argument("--prompt", action="append")
    run.add_argument("--audit-per-prompt", type=int, default=1)
    run.add_argument("--methods", nargs="+", choices=METHODS, default=METHODS)
    run.add_argument("--blocks", nargs="+", type=int, choices=(PAGE, RECORD), default=(PAGE, RECORD))
    run.add_argument("--values", choices=("bf16", "int8"), default="bf16")
    run.add_argument("--score-moment", action="store_true",
                     help="compare zero and affine score fits using identical binary16 logit scratch")
    run.add_argument("--compact-headers", action="store_true",
                     help="pack scratch headers while preserving the exact ranking field")
    args = parser.parse_args()
    if args.command == "fit":
        calibration(args)
        return
    if args.command == "audit-maxima":
        audit_maxima(args)
        return
    if args.command == "bundle-audits":
        bundle_audits(args)
        return
    if args.command == "self-check":
        args.output.write_text(json.dumps(self_check(args.compact_headers), allow_nan=False, indent=2) + "\n")
        return
    if args.command == "compare":
        if args.bootstrap <= 0:
            parser.error("--bootstrap must be positive")
        compare(args)
        return
    if args.audit_per_prompt < 0:
        parser.error("--audit-per-prompt must be nonnegative")
    if args.compact_headers and (not args.score_moment or "linear8" in args.methods):
        parser.error("--compact-headers uses --score-moment and mean or classes16 features")
    rows = evaluate(args)
    if args.summary:
        result = {"numpy": np.__version__, "split": args.split, "tolerance": TOL,
                  "trace_manifest_sha256": sha256((args.traces / "manifest.json").read_bytes()).hexdigest(),
                  "codebook_sha256": sha256(args.codebook.read_bytes()).hexdigest(),
                  "strata": report(rows)}
        args.summary.write_text(json.dumps(result, allow_nan=False, indent=2) + "\n")


if __name__ == "__main__":
    main()
