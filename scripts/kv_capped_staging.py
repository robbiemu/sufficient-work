"""Bounded bin retention and directed compact mass state for 79-byte attention."""

from dataclasses import dataclass, replace

import numpy as np

from kv_cert_intervals import box_scores, down, norm_bounds, scores, up
from kv_narrow_bins import unpack_indices
from replay_kv_channel_bins import bin_endpoints
from replay_kv_channel_rank_suffix import ALIGNMENT, RECORD, WIDTH, base_lengths
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_lossless_exponents import NORM_BYTES
from replay_kv_refined_key_scan import Certificate, TARGET, Values, line_bytes
from replay_kv_selective_lattice import LATTICE_FACTOR, lattice_scales, precision_output
from replay_kv_streaming_lattice import (
    MU, R, RV, ROW_BYTES, ExactCompletionNeeded, VectorSum, criterion,
    local_stats, mass_interval, pick, scale_bounds, total_stats, vector_bounds, weights,
)


BIN_BYTES = WIDTH * (RECORD + 4)
RANK_METERS = ("packed-offsets", "independent-records")


@dataclass(frozen=True)
class BudgetPolicy:
    budget: int = 44
    records: int = 128
    precision: str = "f64"
    retention: str = "peak"
    meter_postpass: bool = True
    rank_meter: str = "independent-records"

    def __post_init__(self):
        if self.budget not in (44, 46, 48) or self.records < 0:
            raise ValueError("unsupported budget or bin count")
        if self.precision not in ("f16", "f32", "f64") or self.retention not in ("peak", "balanced"):
            raise ValueError("unsupported interval or bin policy")
        if self.rank_meter not in RANK_METERS:
            raise ValueError("unsupported suffix rank meter")


def packed_rank_line_bytes(offsets):
    """Charge each tight suffix span separately, including shared lines on later reads."""
    start, stop = offsets[:-1].astype(np.int64), offsets[1:].astype(np.int64)
    return np.where(stop > start, line_bytes(stop, ALIGNMENT) - (start // ALIGNMENT) * ALIGNMENT, 0)


def outward_cast(bound, dtype, *, upper):
    cast = bound.astype(dtype)
    wrong = cast < bound if upper else cast > bound
    return np.where(wrong, np.nextafter(cast, dtype(np.inf if upper else -np.inf)), cast)


class MassStore:
    """Per-block head exponents and directed endpoint significands."""

    def __init__(self, blocks, fmt):
        self.dtype = {"f16": np.float16, "f32": np.float32, "f64": np.float64}[fmt]
        self.entries = [None] * blocks
        self.bytes = 0

    def put(self, slot, w):
        low, _, high, _ = w
        if self.dtype == np.float64:
            entry = (low, high, None)
        else:
            _, exponent = np.frexp(high.max(axis=1))
            exponent = exponent.astype(np.int16)[:, None]
            with np.errstate(under="ignore"):
                a = np.where(low == 0., 0., np.maximum(0., down(np.ldexp(low, -exponent))))
                b = np.where(high == 0., 0., up(np.ldexp(high, -exponent)))
                entry = (outward_cast(a, self.dtype, upper=False),
                         outward_cast(b, self.dtype, upper=True), exponent)
        if self.entries[slot] is not None:
            self.bytes -= sum(p.nbytes for p in self.entries[slot] if p is not None)
        self.entries[slot] = entry
        self.bytes += sum(p.nbytes for p in entry if p is not None)
        return self.get(slot)

    def get(self, slot):
        low, high, exponent = self.entries[slot]
        if exponent is not None:
            with np.errstate(under="ignore"):
                low = np.where(low == 0., 0., np.maximum(0., down(np.ldexp(low.astype(np.float64), exponent))))
                high = np.where(high == 0., 0., up(np.ldexp(high.astype(np.float64), exponent)))
        return mass_interval(low, high)


def resident_order(priorities, normalizer, balanced):
    score = priorities / np.maximum(normalizer, 1e-300)
    if not balanced:
        return np.argsort(-score.max(axis=1), kind="stable")
    # Each head ranks the same available records. Interleave the head lists
    # and keep only the first occurrence of each record.
    orders = np.argsort(-score, axis=0, kind="stable")
    head_order = np.argsort(-score.max(axis=0), kind="stable")
    flattened = orders[:, head_order].ravel()
    _, first = np.unique(flattened, return_index=True)
    return flattened[np.sort(first)]


class SparseKeyTiles:
    """One ascending scan of bin fields and a bounded cache of eligible tiles."""

    def __init__(self, packed, tail, n, policy):
        self.packed, self.tail = packed, tail
        self.policy = policy
        self.n_records = n // RECORD
        self.tags = packed.raw_tag[:self.n_records]
        self.codes = np.cumsum(~self.tags) - 1
        self.raw = np.cumsum(self.tags) - 1
        coded_records = int(np.count_nonzero(~self.tags))
        self.bits = packed.fields.bits
        self.bin_bytes = (self.bits * WIDTH//8)*RECORD + 4*WIDTH
        self.streams = list(base_lengths(n, self.n_records, coded_records, 8))
        self.streams[3] = (self.bits * WIDTH//8)*RECORD*coded_records
        self.offsets = packed.suffix.offsets[:self.n_records + 1].copy()
        self.suffix = replace(packed.suffix, offsets=self.offsets)
        self.rank_lengths = np.diff(self.offsets.astype(np.int64))
        self.rank_aligned = (packed_rank_line_bytes(self.offsets) if policy.rank_meter == "packed-offsets"
                             else line_bytes(self.rank_lengths, ALIGNMENT))
        self.cache = {}
        self.cache_peak = self.cache_written = 0
        self.misses = []
        self.batches = []
        self.rank = self.padded_rank = 0
        self.norm = None

    def fields(self, b):
        index = self.codes[b]
        fields = self.packed.fields
        if fields.bits not in (5, 6, 7, 8):
            raise ValueError("the capped cache assumes at most eight packed bin bits")
        return fields.endpoints[:, index].copy(), fields.low_byte[index].copy()

    def bounds(self, tile):
        ends, codes = tile
        lower, upper = expand_bf16(ends)
        if self.bits == 8:
            codes = codes.astype(np.uint16)
        else:
            codes = unpack_indices(codes, self.bits)
        return bin_endpoints(lower, upper, codes, self.bits)

    def prefix(self, query, b):
        if b == self.n_records:
            return scores(query, expand_bf16(self.tail)), None
        if self.tags[b]:
            return scores(query, expand_bf16(self.packed.raw_exceptions[self.raw[b]])), None
        tile = self.fields(b)
        lower, upper = self.bounds(tile)
        lower_score, upper_score = box_scores(query, lower, upper)
        return (lower_score[0], upper_score[1]), tile

    def retain(self, b, tile, stats, cap_hi):
        if self.norm is None:
            self.norm = np.zeros(stats.shape[0])
        self.norm += stats[:, MU]
        limit = self.policy.records
        if tile is None or limit == 0:
            return
        # A proposal only. No arithmetic here is used to accept an output.
        priority = (stats[:, RV] + cap_hi * stats[:, R]) / max(1, self.rank_aligned[b])
        if len(self.cache) == limit:
            ids = [*self.cache, b]
            signals = np.vstack([*(v[1] for v in self.cache.values()), priority])
            tail = ids[int(resident_order(signals, self.norm, self.policy.retention == "balanced")[-1])]
            if tail == b:
                return
            self.cache.pop(tail)
        self.cache[b] = tile, priority
        self.cache_written += self.bin_bytes
        self.cache_peak = max(self.cache_peak, self.bin_bytes * len(self.cache))

    def exact(self, query, b):
        if b in self.cache:
            tile, _ = self.cache.pop(b)
        else:
            tile = self.fields(b)
            self.misses.append(b)
        lower, upper = self.bounds(tile)
        known = self.suffix.read(b, lower, upper)
        self.rank += int(self.rank_lengths[b])
        self.padded_rank += int(self.rank_aligned[b])
        return scores(query, expand_bf16(known))

    @property
    def base(self):
        return sum(self.streams)

    @property
    def aligned_base(self):
        return sum(line_bytes(total, ALIGNMENT) for total in self.streams)

    @property
    def cold(self):
        return len(self.misses) * self.bin_bytes

    def plans(self, stats, result, norms, opened, allowance, value_charge=None):
        candidates = np.flatnonzero(~opened)
        cold_charge = self.bin_bytes * np.array([b not in self.cache for b in candidates], dtype=np.int64)
        cost = self.rank_aligned[candidates] + cold_charge
        if value_charge is not None:
            cost += value_charge[candidates]
        gap = stats[candidates, :, RV] + stats[candidates, :, R] * norms
        denominator = total_stats(stats)[:, MU]
        priority = np.max(np.where(result.upper > TARGET, gap / denominator, 0.), axis=1) / np.maximum(cost, 1)
        selected = []
        for i in np.argsort(-priority, kind="stable"):
            if cost[i] <= allowance:
                selected.append(int(candidates[i]))
                allowance -= int(cost[i])
                if len(selected) == (4 if value_charge is not None else 8):
                    break
        return selected


@dataclass
class LatticeTiles:
    """The same represented values from split packed bytes or exact-point replay."""

    scales: np.ndarray
    rows: np.ndarray
    current: np.ndarray
    decoder: object = None
    rank_reads: int = 0
    decode_calls: int = 0

    @property
    def header_bytes(self):
        return self.scales.nbytes

    @property
    def header_padded(self):
        return line_bytes(self.header_bytes, ALIGNMENT)

    @property
    def full_rank_padded(self):
        return line_bytes(77*len(self.scales), ALIGNMENT)

    def repeat_rank_padded(self, record):
        return 77 * RECORD

    def bounds(self, record, cap_hi):
        start = record * RECORD
        return scale_bounds(self.scales[start:start + RECORD], cap_hi)

    def read(self, block):
        start = block * RECORD
        end = min(start + RECORD, len(self.rows))
        if self.decoder is None:
            point = self.rows[start:end]
        else:
            payload = np.empty((end - start, ROW_BYTES), dtype=np.uint8)
            payload[:, :2] = self.scales[start:end, None].view(np.uint8)
            payload[:, 2:] = self.rows[start:end]
            point = self.decoder(payload)
        self.rank_reads += (end - start) * 77
        self.decode_calls += int(end > start)
        return np.vstack((point, self.current)) if block == len(self.rows) // RECORD else point


# Frozen by the separate high-rank-bit replay on original calibration prompts.
TAG_MULTIPLIERS = np.array((897, 915, 936, 1024), dtype=np.float64) / 1024.


@dataclass
class SplitRadiusTiles(LatticeTiles):
    """Two separate header bits per row and a packed 614-bit native rank stream."""

    tags: np.ndarray = None

    @classmethod
    def encode_frames(cls, payload, residual_upper, current, decoder):
        if payload.dtype != np.uint8 or payload.ndim != 2 or payload.shape[1] != ROW_BYTES:
            raise ValueError("expected ordinary canonical packed lattice rows")
        scales = np.ascontiguousarray(payload[:, :2]).view("<u2").ravel()
        uniform = np.where(scales == 0, 0., up(LATTICE_FACTOR * lattice_scales(scales)))
        if np.any(residual_upper > uniform):
            raise ArithmeticError("the exact lattice points exceed the original radius")
        # A zero tag still encloses cells whose reconstruction error is very
        # small. All fit tests are against independently outward residuals.
        buckets = up(uniform[:, None] * TAG_MULTIPLIERS[None, :])
        tag = np.argmax(residual_upper[:, None] <= buckets, axis=1).astype(np.uint8)
        packed_tags = np.packbits((tag[:, None] >> np.arange(2)) & 1, bitorder="little")
        if np.any(payload[:, -1] >= 64):
            raise ValueError("a canonical code used one of the two reserved rank bits")
        ranks = np.unpackbits(payload[:, 2:], axis=1, bitorder="little")[:, :614]
        stream = np.packbits(ranks.ravel(), bitorder="little")
        if scales.nbytes + packed_tags.nbytes + stream.nbytes != payload.nbytes + int(len(scales) % 4 != 0):
            raise ArithmeticError("splitting rank and tags changed the view's logical byte count")
        return cls(scales, stream, current, decoder, tags=packed_tags)

    def query_view(self, n, current):
        rank_bytes = (n * 614 + 7) // 8
        tag_bytes = (2 * n + 7) // 8
        return SplitRadiusTiles(self.scales[:n].copy(), self.rows[:rank_bytes], current, self.decoder,
                                tags=self.tags[:tag_bytes].copy())

    @property
    def header_bytes(self):
        return self.scales.nbytes + self.tags.nbytes

    @property
    def header_padded(self):
        return line_bytes(self.scales.nbytes, ALIGNMENT) + line_bytes(self.tags.nbytes, ALIGNMENT)

    @property
    def full_rank_padded(self):
        return line_bytes(len(self.rows), ALIGNMENT)

    def repeat_rank_padded(self, record):
        start = (record * RECORD * 614) // 8
        stop = ((record + 1) * RECORD * 614) // 8
        return line_bytes(stop, ALIGNMENT) - (start // ALIGNMENT) * ALIGNMENT

    def bounds(self, record, cap_hi):
        start = record * RECORD
        stop = min(start + RECORD, len(self.scales))
        codes = self.scales[start:stop]
        raw = np.unpackbits(self.tags[start//4:(stop+3)//4], count=2*(stop-start), bitorder="little").reshape(-1, 2)
        tag = raw[:, 0] + 2*raw[:, 1]
        radius, norm = scale_bounds(codes, cap_hi)
        tight = np.where(codes == 0, 0., up(radius * TAG_MULTIPLIERS[tag]))
        # Reconstruct the known norm component directly so subtractive
        # rounding cannot reduce the decoded norm upper bound.
        octave, mant = np.divmod(codes.astype(np.int32) - 1, 128)
        next_scale = np.ldexp((129 + mant).astype(np.float64), octave - 140)
        norm = np.minimum(norm, np.where(codes == 0, 0., up(np.minimum(next_scale, cap_hi) + tight)))
        return tight, norm

    def read(self, block):
        start = block * RECORD
        end = min(start + RECORD, len(self.scales))
        a, b = start*614//8, (end*614+7)//8
        rank_bits = np.unpackbits(self.rows[a:b], count=614*(end-start), bitorder="little").reshape((end-start, 614))
        payload = np.empty((end-start, ROW_BYTES), dtype=np.uint8)
        payload[:, :2] = self.scales[start:end, None].view(np.uint8)
        # packbits pads the last two reserved positions of each row with zero.
        payload[:, 2:] = np.packbits(rank_bits, axis=1, bitorder="little")
        values = self.decoder(payload)
        self.rank_reads += b-a
        self.decode_calls += int(end > start)
        return np.vstack((values, self.current)) if block == len(self.scales)//RECORD else values


def certify_bound(result):
    return np.all((0. <= result.upper) & (result.upper <= TARGET)
                  & (0. <= result.numeric_upper) & (result.numeric_upper <= down(.005)))


def run_capped(query, packed, tail, values, cap, policy, *, key_tiles=None):
    """Refine exact keys under a padded prepass byte cap, then certify actual values."""
    n, heads = len(values.scales), len(query)
    cap_lo, cap_hi = cap
    if not 0 <= cap_lo <= cap_hi < np.inf or (cap_lo == 0 and cap_hi != 0):
        raise ValueError("unusable value norm interval")
    if cap_hi == 0.:
        return Certificate.zero(heads, WIDTH), {
            "logical": NORM_BYTES, "padded": ALIGNMENT, "completion": None,
            "cache_bytes": 0, "cache_writes": 0, "cold_records": [], "batches": [], "mass_bytes": 0,
            "rank_bytes": 0, "padded_rank_bytes": 0, "pivot_records": 0, "value_ranks": 0,
            "padded_at_pivot": ALIGNMENT, "reopened_value_records": 0, "certified_at_first_value_pass": True,
            "fast_possible_under_cap": True,
        }
    keys = SparseKeyTiles(packed, tail, n, policy) if key_tiles is None else key_tiles
    count = keys.n_records + 1
    stats = np.zeros((count, heads, 9))
    pending = MassStore(count, policy.precision)
    opened = np.r_[keys.tags, True]
    cap_bytes = policy.budget * 512 * n // 100
    directory_bytes = keys.offsets.nbytes
    # Charge independently aligned streams and a separate norm pair.
    padded_base = (keys.aligned_base + line_bytes(directory_bytes, ALIGNMENT)
                   + values.header_padded + values.full_rank_padded + ALIGNMENT)
    knot = cap_hi / 16.
    widest = 0.
    shift = scores(query, expand_bf16(tail[-1:]))[1][:, 0]
    local_norm = norm_bounds(values.current)[1]
    vector = None

    pivot = padded_at_pivot = mass_peak = 0
    reopened = []
    padded_value_ranks = 0
    repeat_values = np.asarray([values.repeat_rank_padded(b) for b in range(keys.n_records)], dtype=np.int64)
    first_value_passed = False
    reason = None
    completion_key = aligned_completion_key = 0

    def header(block):
        radius, caps = values.bounds(block, cap_hi)
        if block == keys.n_records:
            return np.r_[radius, 0.], np.r_[caps, local_norm]
        return radius, caps

    def update_stats(block, interval):
        w = pending.put(block, weights(interval, shift))
        radius, caps = header(block)
        stats[block] = local_stats(w, caps, radius)

    try:
        for b in range(count):
            interval, tile = keys.prefix(query, b)
            w = pending.put(b, weights(interval, shift))
            radius, caps = header(b)
            widest = max(widest, float(radius.max()))
            stats[b] = local_stats(w, caps, radius)
            keys.retain(b, tile, stats[b], cap_hi)
        if key_tiles is not None:
            keys.prepare(query, stats, cap_hi, cap_bytes - padded_base, update_stats,
                         lambda: certify_bound(criterion(stats, None, cap, knot, widest, True)[0]))
        while True:
            current, norms = criterion(stats, None, cap, knot, widest, True)
            allowance = cap_bytes - padded_base - keys.padded_rank - keys.cold
            batch = [] if certify_bound(current) else keys.plans(stats, current, norms, opened, allowance)
            if not batch:
                pivot = sum(map(len, keys.batches))
                padded_at_pivot = padded_base + keys.padded_rank + keys.cold
                break
            keys.batches.append([])
            opened[batch] = True
            for b in batch:
                interval = keys.exact(query, b)
                keys.batches[-1].append(b)
                update_stats(b, interval)
        vector = VectorSum(heads, True)
        padded_value_ranks += values.full_rank_padded
        for b in range(count):
            point = values.read(b)
            radius, _ = header(b)
            caps = norm_bounds(point)[1]
            w = pending.get(b)
            stats[b] = local_stats(w, caps, radius)
            vector.add(vector_bounds(w[1], w[3], point, caps, knot))
        mass_peak = pending.bytes
        while True:
            result, norms = criterion(stats, vector, cap, knot, widest, False)
            if certify_bound(result):
                first_value_passed = not reopened
                break
            if opened.all():
                raise ExactCompletionNeeded("all exact records exhausted")
            allowance = cap_bytes - padded_base - keys.padded_rank - keys.cold
            allowance -= padded_value_ranks - values.full_rank_padded
            if policy.meter_postpass:
                batch = keys.plans(stats, result, norms, opened, allowance, repeat_values)
            else:
                batch = []
            if not batch:
                batch = pick(stats, result, norms, opened)[:4].tolist()
            keys.batches.append([])
            opened[batch] = True
            for b in batch:
                old = pending.get(b)
                interval = keys.exact(query, b)
                keys.batches[-1].append(b)
                w = pending.put(b, weights(interval, shift))
                point = values.read(b)
                reopened.append(b)
                padded_value_ranks += int(repeat_values[b])
                radius, _ = header(b)
                caps = norm_bounds(point)[1]
                stats[b] = local_stats(w, caps, radius)
                vector.add(vector_bounds(old[1], old[3], point, caps, knot), remove=True)
                vector.add(vector_bounds(w[1], w[3], point, caps, knot))
    except ExactCompletionNeeded as exc:
        reason = str(exc)
        # Trailing fallback charges a new full read of stored keys and ranks.
        extra = 0 if key_tiles is None else keys.completion_planes
        completion_key = keys.base + extra + sum(keys.suffix.storage_cost())
        completion_packed = packed
        if policy.rank_meter == "packed-offsets":
            # The exact decoder fetches records separately, even in a full pass.
            # Reread the directory into the existing query buffer for this scan.
            np.copyto(keys.offsets, packed.suffix.offsets[:keys.n_records + 1])
            completion_packed = replace(packed, suffix=keys.suffix)
            aligned_suffix = line_bytes(directory_bytes, ALIGNMENT) + int(packed_rank_line_bytes(keys.offsets).sum())
        else:
            aligned_suffix = sum(keys.suffix.storage_cost(line=ALIGNMENT, pad_records=True))
        aligned_completion_key = keys.aligned_base + extra + aligned_suffix
        decoded = np.concatenate([values.read(b) for b in range(count)])
        padded_value_ranks += values.full_rank_padded
        v = Values(decoded, None, None, cap_lo, cap_hi)
        result = precision_output(query, tail[-1], tail[:-1], completion_packed, n, v)
        if not certify_bound(result):
            raise ArithmeticError("precision completion failed")
    header_charge = values.header_bytes
    total_ranks = values.rank_reads
    aligned_value = values.header_padded + padded_value_ranks
    logical = (keys.base + directory_bytes + keys.rank + keys.cold + completion_key
               + header_charge + total_ranks + NORM_BYTES)
    padded = (keys.aligned_base + line_bytes(directory_bytes, ALIGNMENT) + keys.padded_rank + keys.cold
              + aligned_completion_key + aligned_value + ALIGNMENT)
    if padded < logical or padded_value_ranks < total_ranks:
        raise ArithmeticError("the padded ledger failed to charge physical value ranks")
    sizes = {"mass_bytes": max(pending.bytes, mass_peak),
             "value_headers_bytes": getattr(values, "resident_header_bytes",
                                            header_charge + getattr(values, "directory_state", 0)),
             "cache_bytes": keys.cache_peak, "cache_writes": keys.cache_written, "block_statistics_bytes": stats.nbytes,
             "vector_accumulator_bytes": (0 if vector is None else 5 * heads * WIDTH * 8),
             "directory_bytes": directory_bytes}
    physical_suffix = {}
    if policy.rank_meter == "packed-offsets":
        physical_suffix = {"suffix_offsets": keys.offsets.tolist(),
                           "completion_key_bytes": completion_key,
                           "completion_key_line_bytes": aligned_completion_key}
        if reason:
            physical_suffix["reopened_value_ids"] = reopened
    return result, {
        "logical": int(logical), "padded": int(padded), "completion": reason,
        "cold_records": keys.misses, "batches": keys.batches, "bin_bits": keys.bits, "bin_tile_bytes": keys.bin_bytes, "base_bytes": keys.base, "aligned_base_bytes": keys.aligned_base,
        "rank_bytes": keys.rank, "padded_rank_bytes": keys.padded_rank, "value_ranks": total_ranks, "padded_value_ranks": padded_value_ranks,
        "reopened_value_records": len(reopened), "padded_at_pivot": padded_at_pivot,
        "pivot_records": pivot, "certified_at_first_value_pass": first_value_passed,
        "fast_possible_under_cap": padded_base <= cap_bytes, **sizes, **physical_suffix,
    }
