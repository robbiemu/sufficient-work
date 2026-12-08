"""Append-only BF16 value tape with coarse prefixes and exact code refinements."""

import struct
import zlib

import numpy as np

import coded_value_stream as original
import greedy_baselines as base
import kv_cert_intervals as ci


TILE = 128
TAGS = TILE // 4
WIDTHS = np.array((4, 6, 8, 16), dtype=np.int64)
METADATA = 896
ENTRY = struct.Struct("<QQ")
HEADER = struct.Struct("<8sQQQ")
LENGTH = struct.Struct("<H")


def _pad(data):
    return data + bytes(-len(data) % TILE)


def _deflate(raw):
    packed = zlib.compress(raw, level=1)
    if base.align(LENGTH.size + len(packed)) < len(raw):
        return _pad(LENGTH.pack(len(packed)) + packed), True
    return raw, False


def _inflate(record, compressed):
    if not compressed:
        return record
    size, = LENGTH.unpack_from(record)
    stop = LENGTH.size + size
    assert not any(record[stop:])
    return zlib.decompress(record[LENGTH.size:stop])


def _starts(fees, header=0):
    ends = np.cumsum(fees, dtype=np.int64)
    return header + ends - fees, int(header + ends[-1])


def _geometry(widths):
    raw = widths == 16
    prefix, prefix_used = _starts(np.where(raw, 256, 68), TAGS)
    suffix, suffix_used = _starts(np.where(raw, 0, 16 * (widths - 4)))
    return prefix, prefix_used, suffix, suffix_used


def _pack_fields(fields, width):
    shifts = np.arange(0, 8, width, dtype=np.uint8)
    return np.bitwise_or.reduce(fields.reshape(len(fields), -1, len(shifts)) << shifts, axis=2)


def _unpack_fields(packed, width):
    shifts = np.arange(0, 8, width, dtype=np.uint8)
    return ((packed[:, :, None] >> shifts) & ((1 << width) - 1)).reshape(len(packed), -1)


def _widths(prefix):
    return WIDTHS[_unpack_fields(prefix[:TAGS][None], 2)[0]]


def _encode(words, raw, widths, make_baseline):
    pstart, pused, sstart, sused = _geometry(widths)
    prefix = np.zeros(base.align(pused), dtype=np.uint8)
    suffix = np.zeros(base.align(sused), dtype=np.uint8)
    tags = np.searchsorted(WIDTHS, widths).astype(np.uint8)
    prefix[:TAGS] = _pack_fields(tags[None], 2)[0]
    baseline = None
    if make_baseline:
        bstart, bused = original.starts(widths)
        baseline = np.zeros(base.align(bused), dtype=np.uint8)
        baseline[:TAGS] = prefix[:TAGS]
    for width in WIDTHS:
        rows = np.flatnonzero(widths == width)
        if not len(rows):
            continue
        poff = pstart[rows, None]
        if width == 16:
            data = words[rows].astype("<u2").view("u1")
            prefix[poff + np.arange(256)] = data
            if make_baseline:
                baseline[bstart[rows, None] + np.arange(256)] = data
            continue
        values = raw[rows]
        codes, scales = base.quantize(values, np.abs(values).max(1), int(width))
        scale_bytes = scales.astype("<f4").view("u1").reshape(-1, 4)
        prefix[poff + np.arange(4)] = scale_bytes
        if make_baseline:
            boff = bstart[rows, None]
            baseline[boff + np.arange(4)] = scale_bytes
            baseline[boff + 4 + np.arange(16 * width)] = base.pack(codes, int(width))
        low_bits = width - 4
        magnitude = np.abs(codes).astype(np.uint8)
        # The quantizer's integer zero has a positive sign in this format.
        high = (magnitude >> low_bits) | (np.uint8(8) * (codes < 0))
        prefix[poff + 4 + np.arange(64)] = _pack_fields(high, 4)
        if low_bits:
            low = magnitude & ((1 << low_bits) - 1)
            suffix[sstart[rows, None] + np.arange(16 * low_bits)] = _pack_fields(low, low_bits)
    return prefix.tobytes(), suffix.tobytes(), baseline


def _baseline_deflate_bytes(record, reference):
    raw = record.tobytes()
    stamped, compressed = _deflate(raw)
    inflated = _inflate(stamped, compressed)
    assert inflated == raw
    checker = original.WireCache.__new__(original.WireCache)
    checker.values, checker.offsets = inflated, (0, len(inflated))
    checker.pool, checker.vread = TILE, 0
    actual = checker.value(0, TILE)
    if not np.array_equal(actual.view("u8"), reference.view("u8")):
        raise ArithmeticError("complete comparator disagrees with the original encoder")
    return len(stamped)


def _decode(prefix, suffix):
    prefix = np.frombuffer(prefix, dtype="u1")
    coarse = suffix is None
    if not coarse:
        suffix = np.frombuffer(suffix, dtype="u1")
    widths = _widths(prefix)
    pstart, pused, sstart, sused = _geometry(widths)
    out = np.empty((TILE, TILE), dtype=np.float64)
    for width in WIDTHS:
        rows = np.flatnonzero(widths == width)
        if not len(rows):
            continue
        poff = pstart[rows, None]
        if width == 16:
            out[rows] = base.li.decode(prefix[poff + np.arange(256)].view("<u2"))
            continue
        scales = prefix[poff + np.arange(4)].view("<f4").astype(np.float64)
        high = _unpack_fields(prefix[poff + 4 + np.arange(64)], 4)
        sign = np.where((high & 8) != 0, -1., 1.)
        low_bits = width - 4
        step = 1 << low_bits
        magnitude = ((high & 7) * step).astype(np.float64)
        if low_bits:
            if coarse:
                magnitude += (step - 1) / 2
            else:
                low = suffix[sstart[rows, None] + np.arange(16 * low_bits)]
                magnitude += _unpack_fields(low, low_bits)
        # The signed half-integer and the binary32 scale multiply exactly in binary64.
        out[rows] = sign * magnitude * scales
    assert not np.any(prefix[pused:])
    assert coarse or not np.any(suffix[sused:])
    return out


def _upper_sum(left, right):
    total = left + right
    return np.where(total == 0., 0., ci.up(total))


def _difference_roundoff(left, right, rounded):
    """One adjacent-float gap encloses the error of an IEEE subtraction."""
    gap = np.maximum(ci.up(rounded) - rounded, rounded - ci.down(rounded))
    return np.where(left == right, 0., gap)


def _center_caps(raw, coarse):
    """Bound the stored mean error and the exact zero-mean residual's norm."""
    error = raw - coarse
    error_radius = _difference_roundoff(raw, coarse, error)
    mean = error.sum(axis=0) / TILE
    sum_low, sum_high = ci.sum_bounds(error, axis=0)
    # The divisor is a power of two. The directed neighbors also cover a
    # division that would round at the subnormal boundary.
    mean_low = np.where(sum_low == 0., 0., ci.down(sum_low / TILE))
    mean_high = np.where(sum_high == 0., 0., ci.up(sum_high / TILE))
    nominal_radius = np.maximum(ci.up(mean - mean_low), ci.up(mean_high - mean))
    nominal_radius = np.where(mean_low == mean_high, 0., nominal_radius)
    error_total = ci.positive_sum_bounds(error_radius, axis=0)[1]
    error_average = np.where(error_total == 0., 0., ci.up(error_total / TILE))
    mean_radius = _upper_sum(nominal_radius, error_average)

    center_words = (mean.astype("<f4").view("<u4") >> 16).astype("<u2")
    center = base.li.decode(center_words)
    center_delta = np.where(mean == center, 0., ci.up(np.abs(mean - center)))
    gamma = ci.norm_bounds(_upper_sum(center_delta, mean_radius))[1].item()

    centered = error - mean
    center_roundoff = _difference_roundoff(error, mean, centered)
    entry_radius = _upper_sum(_upper_sum(error_radius, mean_radius), center_roundoff)
    disturbance = ci.norm_bounds(entry_radius.ravel())[1].item()

    # With A the stored binary64 centered matrix, each real dot in A.T @ A
    # has a sum of absolute products <= TILE * peak_i * peak_j. The shared
    # summation slack exceeds the binary64 product-and-sum error for 128
    # terms in any order, with or without FMA. The additive allowance covers
    # subnormal arithmetic. Directed endpoints therefore enclose real Gram
    # entries. Their maximum absolute row sum bounds lambda_max by Gershgorin.
    estimate = centered.T @ centered
    peak = np.abs(centered).max(axis=0)
    magnitude = ci.up(TILE * ci.up(peak[:, None] * peak[None, :]))
    roundoff = ci.up(ci.up(magnitude * ci._slack(TILE + 2)) + (16 * TILE + 32) * ci.MIN_SUBNORMAL)
    gram_low, gram_high = ci.down(estimate - roundoff), ci.up(estimate + roundoff)
    absolute = np.maximum(np.abs(gram_low), np.abs(gram_high))
    absolute = np.where((peak[:, None] == 0.) | (peak[None, :] == 0.), 0., absolute)
    row_bound = ci.positive_sum_bounds(absolute, axis=1)[1].max()
    # The exact mean-centered error differs entrywise from A by entry_radius.
    # Its operator-norm disturbance is at most that radius's Frobenius norm.
    sigma = _upper_sum(ci.sqrt_upper(row_bound), disturbance).item()
    return center_words, gamma, sigma


def _half_bound(values, upper):
    with np.errstate(over="ignore", under="ignore"):
        nearest = values.astype("<f2")
        decoded = nearest.astype(np.float64)
        if upper:
            return np.where(decoded < values, np.nextafter(nearest, np.float16(np.inf)), nearest)
        return np.where(decoded > values, np.nextafter(nearest, np.float16(-np.inf)), nearest)


def _metadata(raw, full, coarse):
    lower_norm = ci.norm_bounds(raw)[0]
    energy = _half_bound(np.maximum(0., ci.down(lower_norm * lower_norm)), upper=False)
    full_error = _half_bound(ci.distance_upper(raw, full), upper=True)
    center_words, gamma, sigma = _center_caps(raw, coarse)
    record = _pad(energy.tobytes() + full_error.tobytes() + center_words.tobytes() + struct.pack("<dd", gamma, sigma))
    assert len(record) == METADATA
    return record


class SplitValues:
    """Aligned prefix, refinement and fixed-stride certificate byte streams."""

    def __init__(self, tolerance=.049, compress=False):
        self.tolerance = tolerance
        self.compress = compress
        self._prefix = bytearray()
        self._suffix = bytearray()
        self._metadata = bytearray()
        self._entries = bytearray(ENTRY.pack(0, 0))
        self._base_lengths = []

    @property
    def pool(self):
        return (len(self._entries) // ENTRY.size - 1) * TILE

    def directory(self):
        return _pad(HEADER.pack(b"KVVSPL01", self.pool, TILE, METADATA) + self._entries)

    @property
    def directory_bytes(self):
        return base.align(HEADER.size + len(self._entries))

    @property
    def prefix_payload_bytes(self):
        return len(self._prefix)

    @property
    def suffix_payload_bytes(self):
        return len(self._suffix)

    @property
    def metadata_payload_bytes(self):
        return len(self._metadata)

    def _tile_check(self, tile):
        if not 0 <= tile < self.pool // TILE:
            raise IndexError("unsealed value tile")

    def _span(self, tile, stream):
        self._tile_check(tile)
        tagged = ENTRY.unpack_from(self._entries, tile * ENTRY.size)[stream]
        next_tagged = ENTRY.unpack_from(self._entries, (tile + 1) * ENTRY.size)[stream]
        return tagged & -TILE, next_tagged & -TILE, bool(tagged & 1)

    def prefix_bytes(self, tile):
        left, right, _ = self._span(tile, 0)
        return right - left

    def suffix_bytes(self, tile):
        left, right, _ = self._span(tile, 1)
        return right - left

    def metadata_bytes(self, tile):
        self._tile_check(tile)
        return METADATA

    def base_record_bytes(self, tile):
        self._tile_check(tile)
        if self.compress:
            return self._base_lengths[tile]
        start, _, _ = self._span(tile, 0)
        tags = np.frombuffer(self._prefix, dtype="u1", count=TAGS, offset=start)
        widths = _widths(tags)
        return base.align(int(TAGS + np.sum(16 * widths + 4 * (widths < 16))))

    def append(self, words):
        words = np.asarray(words)
        if words.ndim != 2 or words.shape[1] != TILE or len(words) % TILE:
            raise ValueError("value tape requires complete 128-by-128 BF16 tiles")
        if words.dtype.kind != "u" or words.dtype.itemsize != 2:
            raise TypeError("BF16 input must contain uint16 words")
        if np.any((words & 0x7f80) == 0x7f80):
            raise ValueError("value tape requires finite BF16 words")
        for tile in words.reshape(-1, TILE, TILE):
            raw = base.li.decode(tile)
            widths, reference = base.encode(raw, self.tolerance)
            prefix, suffix, baseline = _encode(tile, raw, widths, self.compress)
            prefix_flag = suffix_flag = False
            if self.compress:
                prefix, prefix_flag = _deflate(prefix)
                if suffix:
                    suffix, suffix_flag = _deflate(suffix)
                base_length = _baseline_deflate_bytes(baseline, reference)
            read_prefix = _inflate(prefix, prefix_flag)
            full = _decode(read_prefix, _inflate(suffix, suffix_flag))
            if not np.array_equal(reference.view("u8"), full.view("u8")):
                raise ArithmeticError("split full decoder disagrees with the original encoder")
            coarse = _decode(read_prefix, None)
            metadata = _metadata(raw, full, coarse)
            # Starts use bit zero as the Deflate flag. Each stream keeps its
            # aligned byte address in the remaining bits, including at EOF.
            ENTRY.pack_into(self._entries, len(self._entries) - ENTRY.size,
                            len(self._prefix) | prefix_flag, len(self._suffix) | suffix_flag)
            self._prefix.extend(prefix)
            self._suffix.extend(suffix)
            self._metadata.extend(metadata)
            self._entries.extend(ENTRY.pack(len(self._prefix), len(self._suffix)))
            if self.compress:
                self._base_lengths.append(base_length)

    def get_fields(self, tile):
        self._tile_check(tile)
        start = tile * METADATA
        energy = np.frombuffer(self._metadata, dtype="<f2", count=TILE, offset=start).astype(np.float64)
        full_error = np.frombuffer(self._metadata, dtype="<f2", count=TILE, offset=start + 256).astype(np.float64)
        words = np.frombuffer(self._metadata, dtype="<u2", count=TILE, offset=start + 512)
        gamma, sigma = struct.unpack_from("<dd", self._metadata, start + 768)
        return base.li.decode(words), gamma, sigma, energy, full_error

    def decode(self, tile, coarse: bool):
        start, end, compressed = self._span(tile, 0)
        prefix = _inflate(memoryview(self._prefix)[start:end], compressed)
        if coarse:
            return _decode(prefix, None)
        start, end, compressed = self._span(tile, 1)
        suffix = _inflate(memoryview(self._suffix)[start:end], compressed)
        return _decode(prefix, suffix)
