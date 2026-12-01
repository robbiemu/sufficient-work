#!/usr/bin/env python3
"""Replay bounded-workspace, selective-rank serving on serialized 79-byte lattice rows."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import dataclass, replace
from fractions import Fraction
import gzip
import json
from pathlib import Path
from time import process_time

import numpy as np

from kv_cert_intervals import (
    box_scores, distance_upper, down, norm_bounds, positive_sum_bounds, scores,
    sqrt_upper, up,
)
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_trace_provenance import cohort_manifest
from replay_kv_adaptive_rank_values import eligible
from replay_kv_channel_bins import bin_endpoints
from replay_kv_channel_rank_suffix import ALIGNMENT, append_stream, base_lengths
from replay_kv_decoder_certificates import reduction_slack, shifted_weights, widen_positive
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_lattice_finite_groups import load_trace
from replay_kv_lossless_exponents import NORM_BYTES, RECORD, WIDTH
from replay_kv_refined_key_scan import Certificate, TARGET, Values, line_bytes
from replay_kv_selective_lattice import (
    ARTIFACTS, IDENTITY, LATTICE_FACTOR, digest, identity, index, lattice_scales, precision_output,
)

ROW_BYTES = 79
LEVELS = (("q25", 1, 4), ("q75", 3, 4), ("maximum", 1, 1))
METHODS = ("replace", "key_first")
ALL_METHODS = (*METHODS, "budget44", "packed_cache")


def select_panel(artifacts):
    """Nearest-rank quartiles and maximum of each original 44%-miss stratum, ties by ID."""
    groups = {}
    with gzip.open(artifacts / "kv_lattice_target_groups_16k.csv.gz", "rt") as source:
        for raw in csv.DictReader(source):
            if raw["uncovered_44"] == "1":
                row = {k: raw[k] if k in IDENTITY[:3] else int(raw[k]) for k in IDENTITY}
                for k in ("dense_bytes", "selective_fixed79_bytes", "best_archived_backing",
                          "uncovered_44", "uncovered_46", "uncovered_48"):
                    row[k] = int(raw[k])
                groups.setdefault((row["cohort"], row["workload"]), []).append(row)
    if sum(map(len, groups.values())) != 962 or len(groups) != 4:
        raise ValueError("expected four frozen strata of old misses at 44%")
    panel = []
    for group in sorted(groups):
        ordered = sorted(groups[group], key=lambda r: (
            Fraction(r["selective_fixed79_bytes"], r["dense_bytes"]), identity(r)))
        for label, a, b in LEVELS:
            k = (len(ordered) * a + b - 1) // b
            panel.append(dict(ordered[k - 1], stratum=label, rank=k, population=len(ordered)))
    if len(set(map(identity, panel))) != 12:
        raise ArithmeticError("panel identities overlap")
    return panel


def prefix(row):
    return f"{row['cohort']}__{row['prompt']}__{row['layer']}__{row['group']}__{row['position']}"


def source(args, row):
    pinned = cohort_manifest(args.artifacts, row["cohort"])
    folder = args.traces if row["cohort"] == "original" else args.follow_up
    return load_trace(folder, pinned, row)


def pack_group(task):
    args, row = task
    keys, raw, _, source_sha = source(args, row)
    del keys
    base = args.scratch / prefix(row)
    begin = process_time()
    payload = b"".join(index().encode(v.tolist()) for v in raw[:-1])
    if len(payload) != row["position"] * ROW_BYTES:
        raise ArithmeticError("invalid lattice payload length")
    sha = digest(payload)
    base.with_suffix(".bin").write_bytes(payload)
    stats = dict(source_sha256=source_sha, payload_sha256=sha, pack_cpu_s=process_time() - begin)
    base.with_suffix(".json").write_text(json.dumps(stats) + "\n")
    return prefix(row), stats["pack_cpu_s"]


class ExactCompletionNeeded(Exception):
    """Switch to the full-range integer path if fixed-shift fast arithmetic cannot certify."""


# z is a lower sum, m is enclosed, and all other columns are upper endpoints.
Z, ML, MU, R, RV, VE, E2, S2, MC = range(9)
NUMERIC_RESERVE = 2.**-30


def pos(x, y):
    return up(x * y)


def sum_hi(x, axis=-1):
    return positive_sum_bounds(x, axis=axis)[1]


def weights(interval, shift):
    lo, hi = interval
    # exp(256) times even the square of the largest finite BF16 row norm fits.
    # The local key sets the shift before any historical fetch or score scan.
    if np.any(up(hi - shift[:, None]) > 256.) or not np.all(np.isfinite(lo) & np.isfinite(hi)):
        raise ExactCompletionNeeded("fixed-shift range")
    return mass_interval(*shifted_weights((lo, hi), shift))


def mass_interval(low, high):
    middle = np.clip((low + high) * .5, low, high)
    radius = np.where(low == high, 0., up(np.maximum(middle - low, high - middle)))
    return low, middle, high, radius


def scale_bounds(codes, cap_hi):
    scales = lattice_scales(codes)
    octave, mant = np.divmod(codes.astype(np.int32) - 1, 128)
    # The scale is rounded down on a binary grid. Its next grid point
    # encloses the original norm, including the step to a new octave.
    raw_cap = np.where(codes == 0, 0., np.ldexp((129 + mant).astype(np.float64), octave - 140))
    radius = np.where(codes == 0, 0., np.minimum(pos(LATTICE_FACTOR, scales), pos(LATTICE_FACTOR, cap_hi)))
    norm_cap = np.where(codes == 0, 0., up(np.minimum(raw_cap, cap_hi) + radius))
    return radius, norm_cap


@dataclass
class ValueBacking:
    """Real byte layouts. A split layout permits a single scan of 2-byte headers."""
    rows: np.ndarray
    headers: np.ndarray
    ranks: np.ndarray
    local: np.ndarray

    @classmethod
    def from_bytes(cls, blob, local):
        words = np.frombuffer(blob, dtype=np.uint8).reshape(-1, ROW_BYTES)
        return cls(words, np.ascontiguousarray(words[:, :2]).view("<u2").ravel(),
                   np.ascontiguousarray(words[:, 2:]), local)


class ValueReader:
    def __init__(self, backing, mode):
        self.backing = backing
        self.mode = mode
        self.codes = None
        self.cached_rows = None
        self.local_reads = 0
        self.split = mode in ("key_first", "budget44")
        self.headers = self.ranks = self.full = 0
        self.evaluated = 0

    def prime(self):
        if self.split:
            self.codes = self.backing.headers.copy()
            self.headers += self.codes.nbytes
        elif self.mode == "packed_cache":
            self.cached_rows = self.backing.rows.copy()
            self.full += self.cached_rows.nbytes

    def read(self, block, decode):
        start = int(block) * RECORD
        stop = min(start + RECORD, len(self.backing.rows))
        size = stop - start
        if self.split:
            codes = self.codes[start:stop]
            if decode:
                payload = self.backing.ranks[start:stop]
                self.ranks += size * (ROW_BYTES - 2)
                rows = (int(c).to_bytes(2, "little") + r.tobytes() for c, r in zip(codes, payload, strict=True))
        else:
            if not decode:
                raise ArithmeticError("the interleaved policy reads complete value rows")
            if self.cached_rows is not None:
                payload = self.cached_rows[start:stop]
                self.local_reads += size * ROW_BYTES
            else:
                payload = self.backing.rows[start:stop]
                self.full += size * ROW_BYTES
            codes = np.ascontiguousarray(payload[:, :2]).view("<u2").ravel()
            rows = (r.tobytes() for r in payload)
        point = None
        if decode:
            self.evaluated += size
            local = block == len(self.backing.rows) // RECORD
            point = np.empty((size + int(local), WIDTH))
            for i, payload in enumerate(rows):
                point[i] = index().decode(payload)
            if local:
                point[-1] = self.backing.local
        return codes, point

    @property
    def total(self):
        return self.headers + self.ranks + self.full


class KeyReader:
    def __init__(self, packed, tail_and_local, count):
        self.packed = packed
        self.tail = tail_and_local
        self.count = count
        self.complete = count // RECORD
        self.tags = packed.raw_tag[:self.complete].copy()
        self.valid = np.flatnonzero(~self.tags)
        self.coded = np.cumsum(~self.tags) - 1
        self.raw = np.cumsum(self.tags) - 1
        # Retain the packed base bytes until the query ends. The cold version
        # pays for exactly these bytes again for each selected full record.
        fields = packed.fields
        self.ends = fields.endpoints[:, :len(self.valid)].copy()
        self.codes = fields.low_byte[:len(self.valid)].copy()
        if fields.bits != 8:
            raise ValueError("this policy uses packed 8-bit bins")
        self.streams = base_lengths(count, self.complete, len(self.valid), 8)
        self.base = sum(self.streams)
        self.aligned_base = sum(line_bytes(x, ALIGNMENT) for x in self.streams)
        self.openings = []
        self.directory = self.rank = self.aligned_directory = self.padded_rank = 0
        self.full_key = self.aligned_full = 0
        self.suffix = packed.suffix
        self.cached_offsets = None

    def prime_directory(self):
        self.cached_offsets = self.suffix.offsets[:self.complete + 1].copy()
        self.suffix = replace(self.suffix, offsets=self.cached_offsets)
        self.directory = self.cached_offsets.nbytes
        self.aligned_directory = line_bytes(self.directory, ALIGNMENT)

    def bin_box(self, b):
        k = self.coded[b]
        lo, hi = expand_bf16(self.ends[:, k])
        return bin_endpoints(lo, hi, self.codes[k].astype(np.uint16), 8)

    def initial(self, q, b):
        if b == self.complete:
            return scores(q, expand_bf16(self.tail))
        if self.tags[b]:
            return scores(q, expand_bf16(self.packed.raw_exceptions[self.raw[b]]))
        lo, hi = self.bin_box(b)
        lower, upper = box_scores(q, lo, hi)
        return lower[0], upper[1]

    def order(self, records):
        records = [int(x) for x in records]
        if not records or any(x in earlier for x in records for earlier in self.openings):
            raise ArithmeticError("empty or repeated rank opening")
        self.openings.append(records)
        directory, rank = self.suffix.read_cost(records)
        aligned, padded = self.suffix.read_cost(records, line=ALIGNMENT, pad_records=True)
        if self.cached_offsets is None:
            self.directory += directory
            self.aligned_directory += aligned
        self.rank += rank
        self.padded_rank += padded

    def changed(self, q, b, old):
        lo, hi = self.bin_box(b)
        previous = None
        if old:
            low_box, high_box = box_scores(q, lo, hi)
            previous = low_box[0], high_box[1]
        exact = self.suffix.read(b, lo, hi)
        return previous, scores(q, expand_bf16(exact))

    def charge_completion(self):
        a, b = self.packed.suffix.storage_cost(self.complete)
        self.full_key = self.base + a + b
        a, b = self.packed.suffix.storage_cost(self.complete, line=ALIGNMENT, pad_records=True)
        self.aligned_full = self.aligned_base + a + b


def vector_bounds(m, r, point, norm_cap, knot):
    # Each numerator coordinate can use the same absolute dot roundoff
    # bound. r-weighted absolute deviations are enclosed at three knots.
    slack, floor = reduction_slack(point.shape[0], 0, WIDTH)
    n = np.einsum("ht,td->hd", m, point, optimize=False)
    m_hi = sum_hi(m)
    err = up(pos(pos(slack, m_hi), norm_cap.max()) + floor)
    nlo, nhi = down(n - err[:, None]), up(n + err[:, None])
    if r is None:
        return nlo, nhi, None, None
    al, au = [], []
    for t in (-knot, 0., knot):
        magnitude = np.abs(point - t)
        lo = np.maximum(0., down(magnitude))
        hi = up(magnitude)
        al.append(widen_positive(np.einsum("ht,td->hd", r, lo, optimize=False), slack, floor)[0])
        au.append(widen_positive(np.einsum("ht,td->hd", r, hi, optimize=False), slack, floor)[1])
    return nlo, nhi, np.stack(al), np.stack(au)


class VectorSum:
    """Five head-by-width arrays. Only changed records' old and new terms are touched."""
    def __init__(self, heads, knots):
        self.nlo = np.zeros((heads, WIDTH))
        self.nhi = np.zeros_like(self.nlo)
        self.au = np.zeros((3, heads, WIDTH)) if knots else None

    def add(self, bounds, remove=False):
        nlo, nhi, alo, ahi = bounds
        if remove:
            self.nlo = down(self.nlo - nhi)
            self.nhi = up(self.nhi - nlo)
            if self.au is not None:
                self.au = up(self.au - alo)
        else:
            self.nlo = down(self.nlo + nlo)
            self.nhi = up(self.nhi + nhi)
            if self.au is not None:
                self.au = up(self.au + ahi)

    def output(self, ml, mu):
        if np.any(ml <= 0.) or not np.all(np.isfinite(mu)):
            raise ExactCompletionNeeded("vanishing anchor mass")
        out = (self.nlo * .5 + self.nhi * .5) / (ml * .5 + mu * .5)[:, None]
        if not np.all(np.isfinite(out)):
            raise ExactCompletionNeeded("nonfinite anchor output")
        a, b = np.where(out >= 0., ml[:, None], mu[:, None]), np.where(out >= 0., mu[:, None], ml[:, None])
        dlow = down(self.nlo - up(b * out))
        dhi = up(self.nhi - down(a * out))
        return out, norm_bounds(np.maximum(np.abs(dlow), np.abs(dhi)))[1]


def local_stats(w, bounds, value_radius):
    lo, m, hi, r = w
    out = np.zeros((len(lo), 9), dtype=np.float64)
    out[:, Z] = positive_sum_bounds(lo)[0]
    out[:, ML], out[:, MU] = positive_sum_bounds(m)
    out[:, R] = sum_hi(r)
    out[:, RV] = sum_hi(pos(r, bounds))
    out[:, VE] = sum_hi(pos(hi, value_radius))
    # If rounding makes a midpoint zero with positive radius, the
    # variance bound is unavailable, but the triangle bound still applies.
    with np.errstate(under="ignore", invalid="ignore", divide="ignore"):
        ratio = np.divide(r, m, out=np.zeros_like(m), where=m > 0.)
    ratio = np.where((m == 0.) & (r > 0.), np.inf, up(ratio))
    out[:, E2] = sum_hi(np.where(r == 0., 0., pos(r, ratio)))
    out[:, S2] = sum_hi(pos(m, pos(bounds, bounds)))
    out[:, MC] = sum_hi(pos(m, bounds))
    return out


def total_stats(blocks):
    lo, hi = positive_sum_bounds(blocks, axis=0)
    hi[:, ML] = lo[:, ML]
    hi[:, Z] = lo[:, Z]
    return hi


def criterion(stats, vectors, cap, knot, widest, key_first):
    g = total_stats(stats)
    z, ml, mu = g[:, Z], g[:, ML], g[:, MU]
    cap_lo, _ = cap
    if np.any(z <= 0.) or np.any(ml <= 0.) or not np.all(np.isfinite(mu)):
        raise ExactCompletionNeeded("vanishing fixed-shift denominator")
    def normalized(x):
        return up(x / cap_lo)
    value = normalized(np.minimum(widest, up(g[:, VE] / z)))
    norm_upper = up(g[:, MC] / ml)
    mean_lower = np.zeros_like(z)
    numeric = np.full_like(z, NUMERIC_RESERVE)
    out = None
    if vectors is not None:
        out, err = vectors.output(ml, mu)
        xlo, xhi = norm_bounds(out)
        numeric = normalized(up(err / np.minimum(z, ml)))
        if not key_first:
            norm_upper = xhi
        mean_lower = np.maximum(0., down(xlo - up(err / ml)))
    triangle = up(g[:, RV] + pos(g[:, R], norm_upper))
    if vectors is not None and vectors.au is not None:
        # For each coordinate, the sum of absolute deviations is convex.
        # Interpolate between neighboring knots inside [-k,k]. Use its
        # radius-mass Lipschitz constant outside the interval.
        x = np.abs(out)
        center = vectors.au[1]
        other = np.where(out < 0., vectors.au[0], vectors.au[2])
        outside = up(other + pos(g[:, R, None], np.maximum(0., up(x - knot))))
        t = np.minimum(1., up(x / knot))
        t0 = np.minimum(1., up(np.maximum(0., up(knot - x)) / knot))
        inside = up(pos(center, t0) + pos(other, t))
        chord = norm_bounds(np.where(x <= knot, inside, outside))[1]
        triangle = np.minimum(triangle, chord)
    key = normalized(up(triangle / z))
    # For p_i=m_i/M, e_i=(w_i-m_i)/m_i, a=E_p[e], and
    # s=sum r_i^2/m_i, the covariance term is bounded by
    # sd_p(vhat)*sqrt(s/M-a^2)/(1+a) <= sd_p(vhat)*sqrt(s/(M-s)).
    s = g[:, E2]
    valid = ml > s
    if np.any(valid):
        den = down(ml[valid] - s[valid])
        valid[valid] = den > 0.
    if np.any(valid):
        var = np.maximum(0., up(up(g[valid, S2] / ml[valid]) - down(mean_lower[valid] ** 2)))
        factor = sqrt_upper(up(s[valid] / down(ml[valid] - s[valid])))
        key[valid] = np.minimum(key[valid], normalized(pos(sqrt_upper(var), factor)))
    total = up(up(key + value) + numeric)
    return Certificate(out, total, key, value, numeric, None, None, None), norm_upper


def pick(stats, state, norm_upper, opened):
    candidates = np.flatnonzero(~opened)
    gap = stats[:, :, RV] + stats[:, :, R] * norm_upper
    den = total_stats(stats)[:, MU]
    failed = state.upper > TARGET
    scores_ = np.max(np.where(failed, gap / den, 0.), axis=1)
    order = candidates[np.argsort(-scores_[candidates], kind="stable")]
    cumulative = np.cumsum(gap[order], axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        ratio = np.clip((state.upper - .85 * .05) / state.key_upper, .01, .95)
    fraction = np.where(failed, np.where(np.isfinite(ratio), ratio, .5), 0.)
    goal = cumulative[-1] * fraction
    predicted = max(np.searchsorted(col, target) + 1 for col, target in zip(cumulative.T, goal, strict=True))
    floor = max(1, (len(opened) - 1) // 256)
    ceiling = max(1, (len(opened) - 1 + 3) // 4)
    return order[:min(max(predicted, floor), ceiling)]


def affordable_batch(stats, state, norms, opened, offsets, allowance):
    candidates = np.flatnonzero(~opened)
    sizes = np.diff(offsets.astype(np.int64))
    cost = line_bytes(sizes[candidates], ALIGNMENT)
    gap = stats[candidates, :, RV] + stats[candidates, :, R] * norms
    scale = total_stats(stats)[:, MU]
    priority = np.max(np.where(state.upper > TARGET, gap / scale, 0.), axis=1) / np.maximum(cost, 1)
    ordered = np.argsort(-priority, kind="stable")
    selected = []
    for i in ordered:
        if cost[i] <= allowance:
            selected.append(int(candidates[i]))
            allowance -= int(cost[i])
            if len(selected) == 8:
                break
    return np.array(selected, dtype=np.intp)


def stream(query, packed, tail, backing, cap, mode):
    n, heads = len(backing.rows), len(query)
    cap_lo, cap_hi = cap
    if not 0. <= cap_lo <= cap_hi < np.inf or (cap_hi > 0. and cap_lo == 0.):
        raise ValueError("invalid enclosure of the true value norm maximum")
    if cap_hi == 0.:
        return Certificate.zero(heads, WIDTH), dict(
            logical_bytes=NORM_BYTES, aligned_bytes=ALIGNMENT, cold_bin_bytes=NORM_BYTES,
            cold_bin_aligned_bytes=ALIGNMENT, base_key_bytes=0, rank_directory_bytes=0, rank_payload_bytes=0,
            value_bytes=0, decoded_rows=0, batches=[], completion=None, base_cache_bytes=0, arrays={})
    keys, values = KeyReader(packed, tail, n), ValueReader(backing, mode)
    values.prime()
    bins = len(keys.valid) * (WIDTH * RECORD + 4 * WIDTH)
    bcount = keys.complete + 1
    budget = mode == "budget44"
    key_first = mode in ("key_first", "budget44")
    if budget:
        keys.prime_directory()
    opened = np.r_[keys.tags, True]
    stats = np.zeros((bcount, heads, 9))
    vectors = None if key_first else VectorSum(heads, True)
    anchors = np.empty((heads, n + 1)) if mode == "key_first" else None
    pending = np.empty((2, heads, n + 1)) if budget else None
    pending_bytes = pending.nbytes if budget else 0
    initial_cost = (keys.aligned_base + keys.aligned_directory + line_bytes(n * 2, ALIGNMENT)
                    + line_bytes(n * (ROW_BYTES - 2), ALIGNMENT) + ALIGNMENT)
    initial_allowance = max(0, 44 * (512 * n) // 100 - initial_cost)
    pivot = None
    knot = cap_hi / 16.
    widest = 0.
    local_norm = norm_bounds(backing.local)[1]
    shift = scores(query, expand_bf16(tail[-1:]))[1][:, 0]
    masks, failure = [], None
    vector_bytes = heads * WIDTH * (2 if mode == "key_first" else 5) * 8

    def values_for(b):
        codes, point = values.read(b, decode=not key_first)
        radii, caps = scale_bounds(codes, cap_hi)
        if b == keys.complete:
            radii, caps = np.r_[radii, 0.], np.r_[caps, local_norm]
        if point is not None:
            caps = norm_bounds(point)[1]
        return point, caps, radii

    def install(b, w, point, bounds, radii):
        stats[b] = local_stats(w, bounds, radii)
        if key_first:
            start = b * RECORD
            sl = slice(start, start + len(radii))
            if budget:
                pending[0, :, sl], pending[1, :, sl] = w[0], w[2]
            else:
                anchors[:, sl] = w[1]
        else:
            vectors.add(vector_bounds(w[1], w[3], point, bounds, knot))

    try:
        for b in range(bcount):
            w = weights(keys.initial(query, b), shift)
            point, bounds, radii = values_for(b)
            widest = max(widest, radii.max())
            install(b, w, point, bounds, radii)
        while True:
            result, norm = criterion(stats, vectors, cap, knot, widest, key_first)
            masks.append({"bound": result.upper.tolist(), "key": result.key_upper.tolist(),
                          "value": result.value_upper.tolist(), "numeric": result.numeric_upper.tolist()})
            certified = np.all(result.upper <= TARGET) and np.all(result.numeric_upper <= down(.005))
            if budget and key_first:
                remaining = initial_allowance - keys.padded_rank
                records = (np.empty(0, dtype=np.intp) if certified else
                           affordable_batch(stats, result, norm, opened, keys.cached_offsets, remaining))
                if not len(records):
                    reason = "key bound passed" if certified else "no affordable candidate"
                    if not certified and opened.all():
                        reason = "all records opened"
                    pivot = {"reason": reason, "pre_batches": len(keys.openings),
                             "pre_records": sum(map(len, keys.openings)), "rank_budget_bytes": initial_allowance,
                             "remaining_bytes": remaining, "padded_backing_at_pivot": initial_cost + keys.padded_rank,
                             "alignment_budget_floor": 44 * (512 * n) // 100}
                    key_first = False
                    vectors = VectorSum(heads, True)
                    for b in range(bcount):
                        point, bounds, radii = values_for(b)
                        start = b * RECORD
                        w = mass_interval(*pending[:, :, start:start + len(radii)])
                        install(b, w, point, bounds, radii)
                    pending = None
                    continue
            else:
                if certified:
                    break
                if opened.all():
                    raise ExactCompletionNeeded("all exact records exhausted")
                records = pick(stats, result, norm, opened)
                if budget:
                    records = records[:4]
            keys.order(records)
            opened[records] = True
            for b in records:
                old, new = keys.changed(query, b, not key_first)
                w = weights(new, shift)
                point, bounds, radii = values_for(b)
                if not key_first:
                    u = weights(old, shift)
                    vectors.add(vector_bounds(u[1], u[3], point, bounds, knot), remove=True)
                install(b, w, point, bounds, radii)
        if key_first:
            vectors = VectorSum(heads, False)
            for b in range(bcount):
                start = b * RECORD
                codes, point = values.read(b, True)
                _, caps = scale_bounds(codes, cap_hi)
                if b == keys.complete:
                    caps = np.r_[caps, local_norm]
                vectors.add(vector_bounds(anchors[:, start:start + len(point)], None, point, caps, knot))
            result, _ = criterion(stats, vectors, cap, knot, widest, key_first)
        if not eligible(result):
            raise ExactCompletionNeeded("rounded output misses certificate")
    except ExactCompletionNeeded as reason:
        failure = str(reason)
        keys.charge_completion()
        decoded = []
        for b in range(bcount):
            _, point = values.read(b, True)
            decoded.append(point)
        represented = np.concatenate(decoded)
        v = Values(represented, None, None, cap_lo, cap_hi)
        result = precision_output(query, tail[-1], tail[:-1], packed, n, v)
        if not eligible(result):
            raise ArithmeticError("integer precision completion failed")
    logical = keys.base + keys.directory + keys.rank + keys.full_key + values.total + NORM_BYTES
    # All changed blocks consist of 128 rows, so each repeat starts and ends
    # on a line in both value layouts. A fresh full fallback read is separate.
    if mode == "packed_cache":
        v_aligned = line_bytes(values.full, ALIGNMENT)
    elif mode in ("key_first", "budget44"):
        v_aligned = line_bytes(values.headers, ALIGNMENT)
        if failure:
            v_aligned += line_bytes((ROW_BYTES - 2) * n, ALIGNMENT)
        v_aligned += line_bytes(values.ranks - (n * (ROW_BYTES - 2) if failure else 0), ALIGNMENT)
    else:
        partial = values.full - (n * ROW_BYTES if failure else 0)
        v_aligned = line_bytes(partial, ALIGNMENT) + (line_bytes(n * ROW_BYTES, ALIGNMENT) if failure else 0)
    aligned = keys.aligned_base + keys.aligned_directory + keys.padded_rank + keys.aligned_full + v_aligned + ALIGNMENT
    extra_bins = sum(map(len, keys.openings)) * (WIDTH * RECORD + 4 * WIDTH)
    sizes = {"packed_bin_fields": keys.ends.nbytes + keys.codes.nbytes,
             "tag_and_record_maps": sum(x.nbytes for x in (keys.tags, keys.coded, keys.raw, keys.valid, opened)),
             "record_scalars": stats.nbytes, "vector_accumulators": vector_bytes,
             "retained_value_headers": values.codes.nbytes if values.codes is not None else 0,
             "retained_midpoint_masses": anchors.nbytes if anchors is not None else 0,
             "prepass_mass_endpoints": pending_bytes,
             "retained_directory": keys.cached_offsets.nbytes if keys.cached_offsets is not None else 0,
             "retained_packed_values": values.cached_rows.nbytes if values.cached_rows is not None else 0}
    if sizes["packed_bin_fields"] != bins:
        raise ArithmeticError("packed bin cache disagrees with the byte ledger")
    return result, dict(logical_bytes=logical, aligned_bytes=aligned,
        cold_bin_bytes=logical + extra_bins, cold_bin_aligned_bytes=aligned + extra_bins,
        base_key_bytes=keys.base, rank_directory_bytes=keys.directory, rank_payload_bytes=keys.rank,
        aligned_base_bytes=keys.aligned_base, aligned_directory_bytes=keys.aligned_directory,
        padded_rank_bytes=keys.padded_rank, aligned_value_bytes=v_aligned, completion_key_bytes=keys.full_key,
        value_bytes=values.total, value_header_reads=values.headers, value_rank_reads=values.ranks,
        value_interleaved_reads=values.full, local_packed_value_reads=values.local_reads,
        decoded_rows=values.evaluated, batches=keys.openings,
        iterations=masks, completion=failure, base_cache_bytes=bins, arrays=sizes, budget_pivot=pivot)


def run_group(task):
    args, row = task
    keys, value_words, query, src = source(args, row)
    name = prefix(row)
    base = args.scratch / name
    packed_v = base.with_suffix(".bin").read_bytes()
    meta = json.loads(base.with_suffix(".json").read_text())
    n = row["position"]
    if meta["source_sha256"] != src or meta["payload_sha256"] != digest(packed_v) or len(packed_v) != n * ROW_BYTES:
        raise ValueError(f"prepared values disagree with the verified source at {name}")
    original = expand_bf16(value_words)
    lo, hi = norm_bounds(original)
    cap = float(lo.max()), float(hi.max())
    backing = ValueBacking.from_bytes(packed_v, original[-1])
    packed, _ = append_stream(keys[:-1], 8)
    tail = keys[n // RECORD * RECORD:]
    start = process_time()
    # Validate actual row radii against the pinned BF16 inputs in bounded
    # blocks independently of the simulated serving reads or chosen masks.
    worst = 0.
    check = ValueReader(backing, "replace")
    for b in range(n // RECORD + 1):
        codes, point = check.read(b, True)
        s = b * RECORD
        residual = distance_upper(point[:len(codes)], original[s:s + len(codes)])
        rad, c = scale_bounds(codes, cap[1])
        if np.any(residual > rad) or np.any(norm_bounds(point[:len(codes)])[1] > c):
            raise ArithmeticError("serialized rows fail the scale-only bounds")
        if len(codes):
            worst = max(worst, float(np.max(np.divide(residual, lo[s:s + len(codes)],
                                                     out=np.zeros_like(residual), where=lo[s:s + len(codes)] > 0.))))
    ref = dense_reference_bounds(query, expand_bf16(keys), original)
    results = {}
    methods = {"budget": ("budget44",), "cached": ("packed_cache",)}.get(args.stage, METHODS)
    for method in methods:
        begin = process_time()
        result, info = stream(query, packed, tail, backing, cap, method)
        info["query_cpu_s"] = process_time() - begin
        actual = reference_error_bounds(result.output, ref)[1]
        if not eligible(result) or np.any(actual > result.upper):
            raise ArithmeticError(f"directed dense check failed on {name} {method}")
        info.update(directed_error=actual.tolist(), certified=result.upper.tolist(),
                    key_upper=result.key_upper.tolist(), value_upper=result.value_upper.tolist(),
                    numeric_upper=result.numeric_upper.tolist(), output_sha256=digest(result.output.astype("<f8").tobytes()))
        if info["completion"] is None:
            records = [b for batch in info["batches"] for b in batch]
            expected = n * ROW_BYTES + (len(records) * RECORD * ROW_BYTES if method == "replace" else 0)
            if method == "budget44":
                pivot = info["budget_pivot"]
                expected += (len(records) - pivot["pre_records"]) * RECORD * (ROW_BYTES - 2)
                if (pivot["remaining_bytes"] < 0 or
                        any(len(batch) > 8 for batch in info["batches"][:pivot["pre_batches"]]) or
                        any(len(batch) > 4 for batch in info["batches"][pivot["pre_batches"]:])):
                    raise ArithmeticError("invalid budget clamp or pivot")
            if len(records) != len(set(records)) or info["value_bytes"] != expected:
                raise ArithmeticError("value-read log disagrees with the committed schedule")
        results[method] = info
    output = dict(group=row, source_sha256=src, lattice_payload_sha256=meta["payload_sha256"],
                  max_relative_row_error=worst, pack_cpu_s=meta["pack_cpu_s"], methods=results)
    target = {"budget": ".budget.json", "cached": ".cached.json"}.get(args.stage, ".result.json")
    base.with_suffix(target).write_text(json.dumps(output, allow_nan=False, separators=(",", ":")) + "\n")
    return name, process_time() - start


def fixtures():
    # Identical huge leading contributions erase the binary64 lower mass
    # after the local shift. The packed fallback must recover on finite BF16.
    from audit_kv_selective_lattice import to_words
    rng = np.random.default_rng(91042)
    n = 129
    raw = to_words(rng.choice([-1., -.5, 0., .5, 1.], size=(n + 1, WIDTH)))
    q = expand_bf16(to_words(rng.choice([-1., 0., 1.], size=(6, WIDTH))))
    vals = to_words(rng.choice([-.5, 0., .5], size=(n + 1, WIDTH)))
    raw[:, 0] = to_words(np.array(2.**60))
    q[:, 0] = 2.**60
    original = expand_bf16(vals)
    cap = tuple(float(a.max()) for a in norm_bounds(original))
    blob = b"".join(index().encode(v.tolist()) for v in vals[:-1])
    backing = ValueBacking.from_bytes(blob, original[-1])
    keys, _ = append_stream(raw[:-1], 8)
    tail = raw[RECORD:]
    reference = dense_reference_bounds(q, expand_bf16(raw), original)
    out = {}
    for method in ALL_METHODS:
        result, info = stream(q, keys, tail, backing, cap, method)
        zeros = ValueBacking.from_bytes(bytes(n * ROW_BYTES), np.zeros(WIDTH))
        zero, cost = stream(q, keys, tail, zeros, (0., 0.), method)
        error = reference_error_bounds(result.output, reference)[1]
        if (not eligible(result) or np.any(error > result.upper) or not info["completion"]
                or cost["logical_bytes"] != NORM_BYTES or np.any(zero.output)):
            raise ArithmeticError("full-range or zero-norm fixture failed")
        out[method] = dict(reason=info["completion"], directed_error_max=float(error.max()),
                           certified_max=float(result.upper.max()), logical_bytes=info["logical_bytes"],
                           aligned_bytes=info["aligned_bytes"], value_bytes=info["value_bytes"],
                           completion_key_bytes=info["completion_key_bytes"], zero_norm_bytes=cost["logical_bytes"])
    # One overflow-side guard and one raw tagged record exercise the other
    # mass-range branch, the raw-tail layout, and a base cost above 44%.
    from replay_kv_channel_bins import ChannelBins
    from replay_kv_channel_rank_suffix import RankedKeys
    for case in ("positive_range", "raw_record"):
        test_q = q.copy()
        test_q[:, 0] = 1.
        test_k = raw.copy()
        test_k[:, 0] = to_words(np.array(0.))
        if case == "positive_range":
            test_k[:RECORD, 0] = to_words(np.array(8192.))
        bins = ChannelBins.encode(test_k[:RECORD], 8)
        if case == "raw_record":
            bins = replace(bins, raw_record=np.array([True]))
        packed, bounds = RankedKeys.encode(test_k[:RECORD], bins)
        packed.verify_words(test_k[:RECORD], bounds)
        ref = dense_reference_bounds(test_q, expand_bf16(test_k), original)
        for method in ALL_METHODS:
            ans, ledger = stream(test_q, packed, test_k[RECORD:], backing, cap, method)
            err = reference_error_bounds(ans.output, ref)[1]
            reason = "fixed-shift range" if case == "positive_range" else None
            if not eligible(ans) or ledger["completion"] != reason or np.any(err > ans.upper):
                raise ArithmeticError("fixed-shift or raw-record fixture failed")
            if case == "raw_record" and (ledger["batches"] or ledger["base_cache_bytes"]):
                raise ArithmeticError("tagged raw record fetched a rank or bin field")
            out[method][case] = {"completion": reason, "logical_bytes": ledger["logical_bytes"],
                                 "aligned_bytes": ledger["aligned_bytes"], "directed_error_max": float(err.max())}
    return out


def footprint(args, row):
    import tracemalloc
    keys, words, q, src = source(args, row)
    name = prefix(row)
    path = args.scratch / name
    meta = json.loads(path.with_suffix(".json").read_text())
    payload = path.with_suffix(".bin").read_bytes()
    if meta["source_sha256"] != src or meta["payload_sha256"] != digest(payload):
        raise ValueError("unverified input to memory replay")
    v = expand_bf16(words)
    backing = ValueBacking.from_bytes(payload, v[-1])
    cap = tuple(float(a.max()) for a in norm_bounds(v))
    packed, _ = append_stream(keys[:-1], 8)
    tail = keys[(len(keys) - 1) // RECORD * RECORD:]
    # The static shell-count and exponential tables are shared by all queries.
    # Initialize them before measuring the incremental per-query allocations.
    index()
    local_scores = scores(q, expand_bf16(tail[-1:]))
    weights(local_scores, local_scores[1][:, 0])
    warm = args.stage == "warm_memory"
    if warm:
        # NumPy lazily imports its masked-array module on the first indexed
        # directory read. Isolate that one-time library cost from query scratch.
        packed.suffix.read_cost([0])
        packed.suffix.read_cost([0], line=ALIGNMENT, pad_records=True)
    memory = {"group": row, "source_sha256": src, "payload_sha256": meta["payload_sha256"], "methods": {}}
    methods = (args.method,) if warm else (("budget44",) if args.stage == "budget_memory" else METHODS)
    for method in methods:
        tracemalloc.start()
        result, info = stream(q, packed, tail, backing, cap, method)
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        memory["methods"][method] = {"tracemalloc_peak_bytes": peak, "arrays": info["arrays"],
                                      "logical_bytes": info["logical_bytes"],
                                      "output_sha256": digest(result.output.astype("<f8").tobytes())}
        print(name, method, peak, flush=True)
    output = ".budget-memory.json" if args.stage == "budget_memory" else ".memory.json"
    if warm:
        output = "." + args.method + "-warm-memory.json"
    path.with_suffix(output).write_text(json.dumps(memory, allow_nan=False) + "\n")


def combine(args, panel):
    if args.output is None:
        raise ValueError("combine requires --output")
    entries = [json.loads((args.scratch / (prefix(r) + ".result.json")).read_text()) for r in panel]
    for row, entry in zip(panel, entries, strict=True):
        extra = json.loads((args.scratch / (prefix(row) + ".budget.json")).read_text())
        if (entry["group"] != row or any(entry[k] != extra[k] for k in
                ("group", "source_sha256", "lattice_payload_sha256", "max_relative_row_error"))):
            raise ValueError("result identity, input, or frozen panel rank changed")
        entry["methods"].update(extra["methods"])
        cached = json.loads((args.scratch / (prefix(row) + ".cached.json")).read_text())
        source = entry["methods"]["replace"]
        same = cached["methods"]["packed_cache"]
        if (any(cached[k] != entry[k] for k in ("group", "source_sha256", "lattice_payload_sha256"))
                or any(source[k] != same[k] for k in
                       ("output_sha256", "certified", "directed_error", "batches", "iterations", "decoded_rows"))
                or same["local_packed_value_reads"] != source["value_bytes"]
                or same["value_bytes"] != row["position"] * ROW_BYTES):
            raise ArithmeticError("explicit packed-value cache changed a result, mask, or decode cost")
        entry["methods"].update(cached["methods"])
    comparison = args.artifacts / "kv_decoder_selective_lattice_groups_16k.jsonl.gz"
    lookup = {identity(r): e for r, e in zip(panel, entries, strict=True)}
    with gzip.open(comparison, "rt") as f:
        for line in f:
            base = json.loads(line)
            entry = lookup.get(identity(base))
            if entry is None:
                continue
            if "resident_reference" in entry or base["dense_bytes"] != entry["group"]["dense_bytes"]:
                raise ValueError("invalid identity in the full resident reference ledger")
            data = base["79"]
            entry["resident_reference"] = {
                "retained_bytes": data["backing_bytes"],
                "full_value_reread_bytes": data["backing_bytes"] + data["value_reread_bytes"],
                "refined_records": data["refined_keys"] // RECORD, "batches": data["refinement_batches"]}
    if any("resident_reference" not in entry for entry in entries):
        raise ValueError("a frozen panel member is absent in the resident reference ledger")
    summary = {}
    for method in ALL_METHODS:
        summary[method] = {}
        for field in ("logical_bytes", "aligned_bytes", "cold_bin_bytes", "cold_bin_aligned_bytes"):
            by_cut = {}
            for pct in (44, 46, 48):
                old = [e for e in entries if e["group"][f"uncovered_{pct}"]]
                yes = lambda e: 100 * e["methods"][method][field] <= pct * e["group"]["dense_bytes"]
                by_cut[str(pct)] = {"passed": sum(map(yes, entries)), "groups": len(entries),
                                    "old_misses_recovered": sum(map(yes, old)), "old_misses": len(old)}
            summary[method][field] = by_cut
    overlap = {}
    for pct in (44, 46, 48):
        old = [e for e in entries if e["group"][f"uncovered_{pct}"]]
        observed = []
        for entry in old:
            room = entry["group"]["dense_bytes"] * pct
            baseline = entry["resident_reference"]
            observed.append([100 * e <= room for e in
                             (baseline["retained_bytes"], baseline["full_value_reread_bytes"],
                              *(entry["methods"][m]["logical_bytes"] for m in ALL_METHODS))])
        overlap[str(pct)] = {"old_misses": len(old), "resident": sum(x[0] for x in observed),
                             "full_v_reread": sum(x[1] for x in observed),
                             "both_new": sum(x[2] and x[3] for x in observed),
                             "replace_only": sum(x[2] and not x[3] for x in observed),
                             "key_first_only": sum(x[3] and not x[2] for x in observed),
                             "either": sum(x[2] or x[3] for x in observed),
                             "new_vs_full_reread": sum((x[2] or x[3]) and not x[1] for x in observed),
                             "resident_only_vs_both_new": sum(x[0] and not x[2] and not x[3] for x in observed),
                             "exploratory_budget44": sum(x[4] for x in observed),
                             "exploratory_only_vs_frozen_controls": sum(x[4] and not (x[2] or x[3]) for x in observed),
                             "exploratory_new_vs_full_reread": sum(x[4] and not x[1] for x in observed),
                             "exploratory_new_vs_resident": sum(x[4] and not x[0] for x in observed),
                             "resident_new_vs_exploratory": sum(x[0] and not x[4] for x in observed),
                             "resident_only_vs_first_three": sum(x[0] and not any(x[2:5]) for x in observed),
                             "packed_cache": sum(x[5] for x in observed),
                             "packed_cache_new_vs_full_reread": sum(x[5] and not x[1] for x in observed),
                             "resident_only_vs_all": sum(x[0] and not any(x[2:]) for x in observed)}
    memory = json.loads((args.scratch / (prefix(panel[2]) + ".memory.json")).read_text())
    memory["methods"].update(json.loads((args.scratch / (prefix(panel[2]) + ".budget-memory.json")).read_text())["methods"])
    memory["methods"].update(json.loads((args.scratch / (prefix(panel[2]) + ".packed_cache-warm-memory.json")).read_text())["methods"])
    warm = {}
    for m in ALL_METHODS:
        rec = json.loads((args.scratch / (prefix(panel[2]) + "." + m + "-warm-memory.json")).read_text())
        if rec["group"] != panel[2] or rec["methods"][m]["output_sha256"] != entries[2]["methods"][m]["output_sha256"]:
            raise ArithmeticError("warm memory pass disagrees with the directed replay")
        warm[m] = rec["methods"][m]["tracemalloc_peak_bytes"]
    memory["warmed_tracemalloc_bytes"] = warm
    memory["scope"] = ("Incremental allocations in CPython/NumPy during one real query, excluding prepared backing "
                       "and preinitialized shell-count/exp tables. Each warmed method used a fresh process with "
                       "directory indexing initialized. The individual method runs trace first directory indexing "
                       "in replace and budget44, key_first follows replace, and packed_cache is the warmed run.")
    if memory["group"] != panel[2] or any(
            memory["methods"][m]["output_sha256"] != entries[2]["methods"][m]["output_sha256"]
            or memory["methods"][m]["logical_bytes"] != entries[2]["methods"][m]["logical_bytes"] for m in ALL_METHODS):
        raise ArithmeticError("memory run disagrees with the independent replay")
    report = {"panel": "Within each original 44%-miss cohort/workload stratum, nearest-rank q25/q75/max of the archived fixed-79 share, ties by the full identity. Selected before replay; no cohort extrapolation.",
              "ledger_sha256": digest((args.artifacts / "kv_lattice_target_groups_16k.csv.gz").read_bytes()),
              "design": {"replace": "Frozen record replacement with three absolute-deviation knots.",
                         "key_first": "Frozen 2-byte-scale control, one retained midpoint per row and head.",
                         "budget44": "Exploratory after observing the first six frozen groups. Primary prepass ceiling is 44% with 128-byte padding. Up to eight prepass and four postpass records per batch.",
                         "packed_cache": "Matched storage test after the frozen replay. Explicitly copy all packed values and require bit-identical outputs, certificates and masks to replace."},
              "resident_ledger_sha256": digest(comparison.read_bytes()), "memory": memory,
              "full_range_fixtures": fixtures(), "summary": summary, "overlap": overlap, "groups": entries}
    args.output.write_text(json.dumps(report, allow_nan=False, indent=2) + "\n")


def verify_report(args, panel):
    """Reconstruct all observed bills from capture-derived offsets and the logged masks."""
    if args.output is None:
        raise ValueError("verify requires the published --output")
    report = json.loads(args.output.read_text())
    checked = 0
    def aligned(b):
        return (b + 127) // 128 * 128
    for row, entry in zip(panel, report["groups"], strict=True):
        words, _, _, layer_hash = source(args, row)
        if row != entry["group"] or layer_hash != entry["source_sha256"]:
            raise ValueError("published identity or pinned layer changed")
        n = row["position"]
        stream, _ = append_stream(words[:-1], 8)
        full = n // 128
        coded = full - int(stream.raw_tag[:full].sum())
        streams = (64, full, 512 * coded, 16384 * coded, 256 * (n - 128 * coded))
        offsets = list(map(int, stream.suffix.offsets[:full + 1]))
        for method, measured in entry["methods"].items():
            batches = measured["batches"]
            opened = [b for batch in batches for b in batch]
            if (len(opened) != len(set(opened)) or any(b < 0 or b >= full or stream.raw_tag[b] for b in opened)
                    or measured["completion"] is not None):
                raise ArithmeticError("invalid fast-path masks or completion in this panel")
            lengths = [offsets[b + 1] - offsets[b] for b in opened]
            pointers = [{i for b in batch for i in (b, b + 1)} for batch in batches]
            directory = sum(4 * len(v) for v in pointers)
            padded_directory = sum(128 * len({i // 32 for i in v}) for v in pointers)
            vcs = [79 * n]
            if method == "replace":
                vcs.append(79 * 128 * len(opened))
            elif method == "key_first":
                vcs = [2 * n, 77 * n]
            elif method == "budget44":
                pivot = measured["budget_pivot"]
                k = pivot["pre_records"]
                if k != sum(map(len, batches[:pivot["pre_batches"]])):
                    raise ArithmeticError("pivot and batch masks disagree")
                directory = 4 * (full + 1)
                padded_directory = aligned(directory)
                vcs = [2 * n, 77 * n, 77 * 128 * (len(opened) - k)]
                at_pivot = (sum(map(aligned, streams)) + padded_directory + 128
                            + aligned(2 * n) + aligned(77 * n) + sum(map(aligned, lengths[:k])))
                if at_pivot != pivot["padded_backing_at_pivot"] or 100 * at_pivot > 44 * 512 * n:
                    raise ArithmeticError("prepass charge or cap disagrees with the stored offsets")
            elif method != "packed_cache":
                raise ValueError("unknown reported policy")
            logical = 16 + sum(streams) + directory + sum(lengths) + sum(vcs)
            padded = 128 + sum(map(aligned, streams)) + padded_directory + sum(map(aligned, lengths)) + sum(map(aligned, vcs))
            cold = 16896 * len(opened)
            wanted = (logical, padded, logical + cold, padded + cold, directory, sum(lengths), sum(vcs))
            got = tuple(measured[k] for k in ("logical_bytes", "aligned_bytes", "cold_bin_bytes", "cold_bin_aligned_bytes",
                                                "rank_directory_bytes", "rank_payload_bytes", "value_bytes"))
            if got != wanted or any(not (0 <= a <= c <= TARGET) for a, c in
                                    zip(measured["directed_error"], measured["certified"], strict=True)):
                raise ArithmeticError(f"independent bill or directed head check failed at {prefix(row)} {method}")
            checked += 1
    if checked != len(panel) * len(ALL_METHODS):
        raise ArithmeticError("missing method in group ledger")
    print(f"Verified {checked} logical, padded and cold-bin bills and {6 * checked} directed head checks.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage", choices=("pack", "run", "combine", "fixtures", "memory", "budget", "budget_memory", "warm_memory", "cached", "verify"), required=True)
    p.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    p.add_argument("--traces", type=Path, required=True)
    p.add_argument("--follow-up", type=Path, required=True)
    p.add_argument("--scratch", type=Path, required=True)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--method", choices=ALL_METHODS, default="replace", help="policy for the warm memory replay")
    p.add_argument("--output", type=Path)
    p.add_argument("--only", type=int, choices=range(12), action="append")
    args = p.parse_args()
    args.scratch.mkdir(exist_ok=True, parents=True)
    panel = select_panel(args.artifacts)
    if args.stage == "verify":
        verify_report(args, panel)
    elif args.stage == "combine":
        combine(args, panel)
    elif args.stage in ("memory", "budget_memory", "warm_memory"):
        footprint(args, panel[2])
    elif args.stage == "fixtures":
        print(json.dumps(fixtures(), indent=2))
    else:
        if args.only:
            panel = [panel[i] for i in sorted(set(args.only))]
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for name, seconds in pool.map(pack_group if args.stage == "pack" else run_group,
                                          [(args, row) for row in panel], chunksize=1):
                print(f"{name} {seconds:.2f} CPU seconds", flush=True)


if __name__ == "__main__":
    main()
