"""Selective two-axis serving with compact mass endpoints and metered packed value records."""

from collections import OrderedDict
from dataclasses import dataclass

import numpy as np
from kv_boxed_value_pages import mass_stats, page_error, plus_hi
from kv_capped_staging import BudgetPolicy, MassStore, SparseKeyTiles
from kv_cert_intervals import norm_bounds, scores
from kv_guarded_e8_values import decode_columns, radius_values, validate_configuration, validate_descriptor
from replay_kv_adaptive_rank_values import eligible
from replay_kv_boxed_value_pages import PAGE, POLICY, SCHEMA_BYTES
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_guarded_e8_values import exact_key_size
from replay_kv_refined_key_scan import Certificate, Values, line_bytes
from replay_kv_selective_lattice import NORM_BYTES, precision_output
from replay_kv_streaming_lattice import (
    RV,
    VE,
    ExactCompletionNeeded,
    R,
    VectorSum,
    Z,
    criterion,
    local_stats,
    total_stats,
    vector_bounds,
    weights,
)


@dataclass(frozen=True)
class StatePolicy:
    name: str
    precision: str
    key_cache: int
    value_cache: int
    price_cold_reads: bool = False
    pair_mode: str = ""
    projection_target: float = 0.0
    release_completed: bool = False


POLICIES = (
    StatePolicy("f64_full", "f64", 128, 128),
    StatePolicy("f16_full", "f16", 128, 128),
    StatePolicy("f16_one_value", "f16", 128, 1),
    StatePolicy("f16_16_bins", "f16", 16, 1),
    StatePolicy("f16_zero_bins", "f16", 0, 1),
    StatePolicy("f16_16_bins_priced", "f16", 16, 1, True),
    StatePolicy("f16_16_bins_paired", "f16", 16, 1, True, "optional"),
    StatePolicy("f16_16_bins_key_first", "f16", 16, 1, True, "key_first"),
)

PHASED = (
    StatePolicy("f16_16_bins_project40", "f16", 16, 1, True, projection_target=0.040),
    StatePolicy("f16_16_bins_project45", "f16", 16, 1, True, projection_target=0.045),
    StatePolicy("f16_64_bins_project45", "f16", 64, 1, True, projection_target=0.045),
    StatePolicy("f16_128_bins_project45", "f16", 128, 1, True, projection_target=0.045),
)

MIDDLE = (
    StatePolicy("f16_64_bins_1_value_priced", "f16", 64, 1, True),
    StatePolicy("f16_64_bins_32_values_priced", "f16", 64, 32, True),
    StatePolicy("f16_64_bins_64_values_priced", "f16", 64, 64, True),
)

RELEASED = (
    StatePolicy("f16_64_bins_32_values_release", "f16", 64, 32, True, release_completed=True),
    StatePolicy("f16_64_bins_64_values_release", "f16", 64, 64, True, release_completed=True),
)


def touched_lines(start, stop):
    return 0 if start == stop else ((stop + 127) // 128 - start // 128) * 128


def paired_actions(kp, vp, key_open, value_open, key_prices, value_prices, mode):
    """Choose at most eight monotone reads; simultaneous opens need only one value fetch."""
    choices = []
    for b in range(len(key_open)):
        kc, vc = max(1, key_prices[b]), max(1, value_prices[b])
        if not key_open[b]:
            choices.append((-kp[b] / kc, "key", b))
        if value_open[b]:
            continue
        if key_open[b]:
            choices.append((-vp[b] / vc, "value", b))
            continue
        choices.append((-(kp[b] + vp[b]) / (kc + vc), "pair", b))
        if mode == "optional":
            # Reserve up to a second packed-V read in the proposal price when
            # key gain per byte is comparable to value gain per byte here.
            reserve = min(1.0, (kp[b] / kc) / max(vp[b] / vc, np.finfo(float).tiny))
            choices.append((-vp[b] / (vc * (1.0 + reserve)), "value", b))
    choices.sort()
    positive = [c for c in choices if c[0] < 0.0]
    result, seen = [], set()
    slots = 8
    for c in positive if positive else choices:
        _, kind, b = c
        size = 2 if kind == "pair" else 1
        if b in seen or size > slots:
            continue
        result.append(c)
        seen.add(b)
        slots -= size
        if slots == 0:
            break
    return result


class RecordValues:
    """Only packed tags, one offset per complete record, and a bounded payload cache remain live."""

    def __init__(self, n, columns, codec_args, cap_hi, capacity, release_completed=False):
        self.n, self.full, self.cap_hi = n, n // PAGE, cap_hi
        self.capacity, self.codec_args = capacity, codec_args
        h, tags, directory, self.short_backing, self.long_backing, _, short_pages = columns
        validate_descriptor(h, POLICY, *codec_args[2:])
        self.h = h
        self.tags = memoryview(tags)[: (n + 7) // 8].tobytes()
        self.directory = np.frombuffer(directory, "<u4", count=self.full).copy()
        self.page_codes = memoryview(short_pages)[: self.full].tobytes()
        self.meta_sizes = [len(self.h), len(self.tags), self.directory.nbytes, len(self.page_codes)]
        self.meta = sum(self.meta_sizes)
        self.reads = []
        self.calls = []
        self.retain = [] if release_completed else None
        self.cache = OrderedDict()
        self.cache_live = self.cache_peak = self.cache_writes = 0
        self.logical = self.aligned = 0

    def ranges(self, b):
        a, end = b * PAGE, min(self.n, (b + 1) * PAGE)
        if a > end:
            raise IndexError("value record outside the visible history")
        first = int(self.directory[b - 1]) if b else 0
        tag = self.tags[a // 8 : (end + 7) // 8]
        s = int(np.unpackbits(np.frombuffer(tag, np.uint8), count=end - a, bitorder="little").sum())
        last = first + s
        if b < self.full and int(self.directory[b]) != last:
            raise ValueError("packed tags and offsets differ")
        return a, end, tag, (66 * first, 66 * last), (79 * (a - first), 79 * (end - last))

    def read(self, b, retain=True):
        a, end, tag, s, l = self.ranges(b)
        self.calls.append(b)
        if self.retain is not None:
            self.retain.append(bool(retain))
        if a == end:
            return np.empty((0, PAGE)), np.empty(0), np.empty(0)
        if b in self.cache:
            sp, lp = self.cache[b]
            if retain:
                self.cache.move_to_end(b)
            else:
                self.cache.pop(b)
                self.cache_live -= len(sp) + len(lp)
        else:
            if retain and self.capacity and len(self.cache) >= self.capacity:
                _, old = self.cache.popitem(last=False)
                self.cache_live -= sum(map(len, old))
            sp, lp = self.short_backing[s[0] : s[1]], self.long_backing[l[0] : l[1]]
            read = len(sp) + len(lp)
            self.logical += read
            self.aligned += touched_lines(*s) + touched_lines(*l)
            self.reads.append(b)
            if retain and self.capacity:
                self.cache[b] = sp, lp
                self.cache_live += read
                self.cache_peak = max(self.cache_peak, self.cache_live)
                self.cache_writes += read
        local_dir = np.array([len(sp) // 66], "<u4").tobytes() if end - a == PAGE else b""
        cols = (self.h, tag, local_dir, sp, lp, b"", self.page_codes[b : b + 1])
        return decode_columns(cols, end - a, self.cap_hi, POLICY, *self.codec_args)


def run(query, packed, tail, local, cap, n, header, columns, codec_args, policy):
    heads, width = query.shape
    cap_lo, cap_hi = cap
    if cap_hi == 0.0:
        # The zero certificate reads only the norm summary.
        validate_configuration(POLICY, *codec_args[2:])
        return Certificate.zero(heads, width), {"backing_bytes": NORM_BYTES, "zero": True}
    full = n // PAGE
    blocks = full + 1
    # The captured matrices and compressed backing already exist outside the
    # query. Copy the declared query-resident metadata here.
    mean_words = header.means[:full].copy()
    raw_words = header.raw[:full].copy()
    dec_words = header.decoded[:full].copy()
    header_sizes = [SCHEMA_BYTES, mean_words.nbytes, raw_words.nbytes, dec_words.nbytes]
    reader = RecordValues(n, columns, codec_args, cap_hi, policy.value_cache, policy.release_completed)
    keys = SparseKeyTiles(packed, tail, n, BudgetPolicy(records=policy.key_cache))
    key_open = keys.tags.copy()
    value_open = np.zeros(full, dtype=bool)
    store = MassStore(blocks, policy.precision)
    vectors = VectorSum(heads, True)
    stats = np.zeros((blocks, heads, 9))
    decoded_prediction = np.zeros((full, heads))
    max_radius = np.zeros(blocks)
    key_batches, value_batches = [], []
    key_reads = []
    shift = scores(query, expand_bf16(tail[-1:]))[1][:, 0]
    knot = cap_hi / 16
    key_extra = aligned_key_extra = 0
    completion = None
    scanned_blocks = 0
    local_norm = norm_bounds(local)[1]
    costs = np.asarray([sum(y - x for x, y in reader.ranges(b)[3:]) for b in range(full)], dtype=np.int64)
    tail_cost = sum(y - x for x, y in reader.ranges(full)[3:])

    def geometry(b, opened, final=False):
        if b == full:
            pt, norms, rad = reader.read(b, not policy.release_completed)
            return np.vstack((pt, local)), np.r_[norms, local_norm], np.r_[rad, 0.0]
        if opened:
            return reader.read(b, not (final and policy.release_completed))
        mean = expand_bf16(mean_words[b])
        gamma, sigma = radius_values(raw_words[b])
        return (
            np.broadcast_to(mean, (PAGE, width)),
            np.full(PAGE, norm_bounds(mean)[1]),
            np.full(PAGE, plus_hi(gamma, sigma)),
        )

    def fresh_stats(b, w, norms, rad, opened):
        st = local_stats(w, norms, rad)
        if b < full:
            m, spread = mass_stats(w[0], w[2], 1)
            after = page_error(m, spread, dec_words[b : b + 1])[:, 0]
            now = after if opened else page_error(m, spread, raw_words[b : b + 1])[:, 0]
            st[:, VE] = np.minimum(st[:, VE], now)
            decoded_prediction[b] = after
        stats[b] = st
        max_radius[b] = float(rad.max())

    def candidates(cert, norm_out):
        # Action scores order permitted reads. The directed certificate uses
        # the decoded payloads and mass endpoints after each complete batch.
        bad = cert.upper > 0.05
        z = np.maximum(total_stats(stats)[:, Z] * cap_lo, np.finfo(float).tiny)
        kp = np.max(np.where(bad[None, :], (stats[:full, :, RV] + stats[:full, :, R] * norm_out) / z, 0.0), axis=1)
        vp = np.max(np.where(bad[None, :], np.maximum(0.0, stats[:full, :, VE] - decoded_prediction) / z, 0.0), axis=1)
        if policy.pair_mode:
            key_prices = keys.rank_lengths.copy()
            for b in np.flatnonzero(~key_open):
                if b not in keys.cache:
                    key_prices[b] += keys.bin_bytes
                if value_open[b] and b not in reader.cache:
                    key_prices[b] += costs[b]
            return paired_actions(kp, vp, key_open, value_open, key_prices, costs, policy.pair_mode)
        scores_ = []
        for b in np.flatnonzero(~key_open):
            price = int(keys.rank_lengths[b])
            if policy.price_cold_reads:
                price += 0 if b in keys.cache else keys.bin_bytes
                if value_open[b] and b not in reader.cache:
                    price += int(costs[b])
            scores_.append((-float(np.nan_to_num(kp[b] / max(1, price))), "key", int(b)))
        for b in np.flatnonzero(~value_open):
            scores_.append((-float(np.nan_to_num(vp[b] / max(1, int(costs[b])))), "value", int(b)))
        if policy.projection_target:
            # Project all pages onto their decoded residual witnesses at the
            # present key boxes. This quantity only schedules the next batch;
            # the checked result still uses each actual current representation.
            after = np.minimum(0.045, (decoded_prediction.sum(axis=0) + stats[full, :, VE]) / z)
            need_keys = np.any(bad & (cert.key_upper + cert.numeric_upper + after > policy.projection_target))
            kind = "key" if need_keys else "value"
            preferred = [s for s in scores_ if s[1] == kind]
            if preferred:
                scores_ = preferred
        scores_.sort()
        good = [s for s in scores_ if s[0] < 0.0]
        return (good if good else scores_)[:8]

    try:
        for b in range(blocks):
            interval, tile = keys.prefix(query, b)
            scanned_blocks = b + 1
            w = store.put(b, weights(interval, shift))
            pt, norms, rad = geometry(b, False)
            fresh_stats(b, w, norms, rad, False)
            vectors.add(vector_bounds(w[1], w[3], pt, norms, knot))
            keys.retain(b, tile, stats[b], cap_hi)
        while True:
            result, norm_out = criterion(stats, vectors, cap, knot, max_radius.max(), False)
            if eligible(result):
                break
            proposed = candidates(result, norm_out)
            if not proposed:
                raise ExactCompletionNeeded("all key and value records opened")
            ks = [b for _, kind, b in proposed if kind in ("key", "pair")]
            vs = [b for _, kind, b in proposed if kind in ("value", "pair")]
            key_batches.append(ks)
            value_batches.append(vs)
            # Charge at most one existing point fetch per changed record.
            # A simultaneous value open also supplies that record's new point.
            for b in dict.fromkeys(x[2] for x in proposed):
                old = store.get(b)
                pt, norms, rad = geometry(b, value_open[b], final=b in ks)
                vectors.add(vector_bounds(old[1], old[3], pt, norms, knot), remove=True)
                if b in ks:
                    exact = keys.exact(query, b)
                    key_reads.append(b)
                    w = store.put(b, weights(exact, shift))
                    key_open[b] = True
                else:
                    w = old
                if b in vs:
                    pt, norms, rad = geometry(b, True, final=key_open[b])
                    value_open[b] = True
                fresh_stats(b, w, norms, rad, value_open[b])
                vectors.add(vector_bounds(w[1], w[3], pt, norms, knot))
    except ExactCompletionNeeded as exc:
        completion = str(exc)
        key_extra = exact_key_size(packed, n)
        rank_lines = sum(
            touched_lines(int(left), int(right))
            for left, right in zip(keys.offsets[:-1], keys.offsets[1:], strict=True)
        )
        aligned_key_extra = keys.aligned_base + line_bytes(keys.offsets.nbytes, 128) + rank_lines
        point = np.vstack([geometry(b, True, final=True)[0] for b in range(blocks)])
        result = precision_output(query, tail[-1], tail[:-1], packed, n, Values(point, None, None, cap_lo, cap_hi))
    if not eligible(result):
        raise ArithmeticError("compact serving failed the six-head target")
    key_dir = keys.offsets.nbytes
    initial, aligned_initial = keys.base, keys.aligned_base
    if scanned_blocks < blocks:
        # A range failure can precede completion of the initial pass. The
        # descriptor, all raw flags and the full suffix directory were read;
        # charge only the visited raw/coded records before the extra full pass.
        seen = keys.tags[:scanned_blocks]
        raw = int(np.count_nonzero(seen))
        coded = len(seen) - raw
        fields = [
            keys.streams[0],
            keys.streams[1],
            coded * 4 * width,
            coded * PAGE * (keys.bits * width // 8),
            raw * PAGE * 2 * width,
        ]
        initial = sum(fields)
        aligned_initial = sum(line_bytes(x, 128) for x in fields)
    key_bytes = initial + key_dir + keys.rank + keys.cold + key_extra
    value_bytes = reader.meta + sum(header_sizes) + reader.logical
    ranks_aligned = sum(touched_lines(*map(int, keys.offsets[b : b + 2])) for b in key_reads)
    aligned = (
        aligned_initial
        + line_bytes(key_dir, 128)
        + ranks_aligned
        + keys.cold
        + aligned_key_extra
        + sum(line_bytes(x, 128) for x in reader.meta_sizes + header_sizes)
        + reader.aligned
        + 128
    )
    state = {
        "mass_endpoints_bytes": store.bytes,
        "bin_cache_peak_bytes": keys.cache_peak,
        "bin_priorities_peak_bytes": (keys.cache_peak // keys.bin_bytes) * heads * 8,
        "value_cache_peak_bytes": reader.cache_peak,
        "block_statistics_bytes": stats.nbytes,
        "decoded_prediction_bytes": decoded_prediction.nbytes,
        "maximum_radius_bytes": max_radius.nbytes,
        "vector_accumulators_bytes": vectors.nlo.nbytes + vectors.nhi.nbytes + vectors.au.nbytes,
        "value_metadata_bytes": reader.meta + sum(header_sizes),
        "key_directory_bytes": key_dir,
        "masks_and_indices_bytes": sum(
            a.nbytes
            for a in (keys.codes, keys.raw, keys.rank_lengths, keys.rank_aligned, key_open, value_open, costs, shift)
        ),
    }
    bill = {
        "backing_bytes": int(key_bytes + value_bytes + NORM_BYTES),
        "aligned_backing_bytes": int(aligned),
        "key_bytes": int(key_bytes),
        "value_bytes": int(value_bytes),
        "initial_key_bytes": int(initial),
        "initial_aligned_key_bytes": int(aligned_initial),
        "bin_tile_bytes": keys.bin_bytes,
        "cold_bin_bytes": int(keys.cold),
        "cold_bin_records": [int(b) for b in keys.misses],
        "bin_cache_writes": keys.cache_written,
        "rank_bytes": int(keys.rank),
        "value_payload_bytes": reader.logical,
        "value_payload_aligned_bytes": reader.aligned,
        "value_cache_writes": reader.cache_writes,
        "value_read_order": reader.reads,
        "value_decode_order": reader.calls,
        "key_batches": key_batches,
        "key_read_order": key_reads,
        "value_batches": value_batches,
        "exact_completion": completion,
        "completion_key_bytes": int(key_extra),
        "aligned_completion_key_bytes": int(aligned_key_extra),
        "rank_lengths": keys.rank_lengths.tolist(),
        "value_record_costs": costs.tolist(),
        "value_tail_cost": tail_cost,
        "metadata_field_lengths": reader.meta_sizes + header_sizes,
        "state": state,
        "open_keys": int((key_open & ~keys.tags).sum()),
        "open_values": int(value_open.sum()),
        "certified_per_head": result.upper.tolist(),
        "value_upper_max": float(result.value_upper.max()),
        "key_upper_max": float(result.key_upper.max()),
        "numeric_upper_max": float(result.numeric_upper.max()),
    }
    if policy.release_completed:
        bill["retain_on_value_decode"] = reader.retain
        bill["initial_raw_key_pages"] = np.flatnonzero(keys.tags).tolist()
    return result, bill
