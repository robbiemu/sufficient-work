"""Lossless BF16 rank suffix for records with decoded numeric bin bounds.

The first and last BF16 ordinals in each cell determine its rank base and
bit width. A reader must reproduce the ordinals computed at seal time.
For the replay's channel bins, use the specified outward binary64 recipe
at both ends of the format.
"""

from dataclasses import dataclass

import numpy as np


BF16_MAX = float.fromhex("0x1.fep+127")
SIGN = np.uint16(0x8000)
ALL_BITS = np.uint16(0xffff)
DIRECTORY_BYTES = 4
_RANK_BITS = np.fromiter((n.bit_length() for n in range(1 << 16)), np.uint8, count=1 << 16)


def _word_order(words):
    return words ^ np.where(words < SIGN, SIGN, ALL_BITS)


def _restore_words(order):
    return order ^ np.where(order < SIGN, ALL_BITS, SIGN)


def _bf16_end_order(values, *, lower):
    # Binary32 rounding followed by truncation toward zero is monotone and
    # fixes every BF16 real. Between adjacent BF16 numbers it therefore
    # returns one of them. Comparing back in binary64 supplies the direction.
    with np.errstate(under="ignore"):
        binary32 = values.astype(np.float32)
    raw = (binary32.view(np.uint32) >> 16).astype(np.uint16)
    candidate = (raw.astype(np.uint32) << 16).view(np.float32).astype(np.float64)
    order = _word_order(raw).astype(np.int32)
    # Resolve a zero candidate on the same side as a nonzero input. At an
    # exact zero bound, the closed numeric interval admits both signed zeros.
    zero_order = np.where(np.signbit(values), int(SIGN) - 1, int(SIGN))
    order = np.where(candidate == 0, zero_order, order)
    if lower:
        order += candidate < values
        return np.where(values == 0, int(SIGN) - 1, order)
    order -= candidate > values
    return np.where(values == 0, int(SIGN), order)


def bf16_bin_orders(lower, upper):
    """Return the first and last finite BF16 ordinals inside each closed interval."""
    lower, upper = (np.asarray(x, dtype=np.float64) for x in (lower, upper))
    if lower.shape != upper.shape or np.any(np.isnan(lower) | np.isnan(upper)):
        raise ValueError("bin bounds must have matching shapes and ordered values")
    lower = np.maximum(lower, -BF16_MAX)
    upper = np.minimum(upper, BF16_MAX)
    if np.any(lower > upper):
        raise ValueError("a bin has no finite BF16 values")
    first = _bf16_end_order(lower, lower=True)
    last = _bf16_end_order(upper, lower=False)
    if np.any(first > last):
        raise ValueError("a bin has no finite BF16 values")
    return first.astype(np.uint16), last.astype(np.uint16)


def _rank_fields(lower, upper):
    first, last = bf16_bin_orders(lower, upper)
    widths = _RANK_BITS[last - first].ravel()
    ends = np.cumsum(widths, dtype=np.uint32)
    bits = int(ends[-1]) if len(ends) else 0
    active = widths > 0
    positions = ends[active] - widths[active]
    return first, last, active, widths[active], positions >> 3, positions & 7, bits


def _encode(words, lower, upper):
    words = np.asarray(words)
    if words.dtype.kind != "u" or words.dtype.itemsize != 2:
        raise ValueError("keys must be raw uint16 BF16 words")
    first, last, active, _, at, shift, bits = _rank_fields(lower, upper)
    if words.shape != first.shape:
        raise ValueError("keys and bin bounds must have matching shapes")
    order = _word_order(words.astype(np.uint16, copy=False))
    if np.any((order < first) | (order > last)):
        raise ValueError("a BF16 key was outside its bin")
    size = (bits + 7) // 8
    # A rank is at most 16 bits and can start at bit 7 within a byte.
    # Guard bytes exist in the working array only.
    packed = np.zeros(size + 2, dtype=np.uint8)
    fields = (order - first).ravel()[active].astype(np.uint32) << shift
    for byte in range(3):
        np.bitwise_or.at(packed, at + byte, (fields >> (8 * byte)).astype(np.uint8))
    return packed[:size], size * 8 - bits


def encode_rank_record(words, lower, upper):
    """Pack token-major BF16 ranks, least-significant bit first within each byte."""
    return _encode(words, lower, upper)[0]


def decode_rank_record(payload, lower, upper):
    """Decode exact uint16 BF16 words from the packed ranks and original bin bounds."""
    first, last, active, widths, at, shift, bits = _rank_fields(lower, upper)
    packed = np.asarray(payload)
    size = (bits + 7) // 8
    if packed.dtype != np.uint8 or packed.shape != (size,):
        raise ValueError("rank payload length or dtype disagrees with the bin bounds")
    if bits % 8 and packed[-1] >> (bits % 8):
        raise ValueError("rank payload has nonzero padding bits")
    guarded = np.zeros(size + 2, dtype=np.uint8)
    guarded[:size] = packed
    packed_fields = guarded[at].astype(np.uint32)
    packed_fields |= guarded[at + 1].astype(np.uint32) << 8
    packed_fields |= guarded[at + 2].astype(np.uint32) << 16
    ranks = (packed_fields >> shift) & ((np.uint32(1) << widths) - 1)
    order = first.ravel().copy()
    cap = (last - first).ravel()[active]
    if np.any(ranks > cap):
        raise ValueError("a decoded rank is outside its bin")
    order[active] += ranks.astype(np.uint16)
    return _restore_words(order.reshape(first.shape))


def _line_size(line):
    if line < DIRECTORY_BYTES or line % DIRECTORY_BYTES:
        raise ValueError("line size must be a positive multiple of the directory word size")
    return line


@dataclass(frozen=True)
class RankSuffix:
    """Byte-aligned records in one stream, with uint32 offsets and an end sentinel."""

    payload: np.ndarray
    offsets: np.ndarray
    tail_padding_bits: int

    @classmethod
    def from_records(cls, records):
        """Encode an iterable of (words, lower, upper), with None for raw records."""
        payloads = []
        starts = [0]
        padding = 0
        for item in records:
            if item is None:
                starts.append(starts[-1])
                continue
            payload, unused = _encode(*item)
            starts.append(starts[-1] + len(payload))
            padding += unused
            payloads.append(payload)
        if starts[-1] > np.iinfo(np.uint32).max:
            raise ValueError("rank suffix exceeds its uint32 offset range")
        payload = np.concatenate(payloads) if payloads else np.empty(0, dtype=np.uint8)
        return cls(payload, np.asarray(starts, dtype="<u4"), padding)

    @classmethod
    def encode(cls, words, lower, upper):
        """Encode arrays beginning with the record axis."""
        if not words.shape == lower.shape == upper.shape or words.ndim < 2:
            raise ValueError("key and bin arrays must share a record axis and shape")
        return cls.from_records(zip(words, lower, upper))

    def read(self, record, lower, upper):
        """Open one record against the same directed endpoints used at seal time."""
        if not 0 <= record < len(self.offsets) - 1:
            raise IndexError("rank record is outside the suffix directory")
        start, stop = self.offsets[record:record + 2]
        return decode_rank_record(self.payload[start:stop], lower, upper)

    def storage_cost(self, count=None, *, line=None, pad_records=False):
        """Return directory and payload allocation for an initialized prefix."""
        count = len(self.offsets) - 1 if count is None else count
        if not 0 <= count < len(self.offsets):
            raise IndexError("rank storage prefix is outside the suffix directory")
        directory = (count + 1) * DIRECTORY_BYTES
        payload = int(self.offsets[count])
        if line is None:
            return directory, payload
        line = _line_size(line)
        directory = (directory + line - 1) // line * line
        if pad_records:
            sizes = np.diff(self.offsets[:count + 1].astype(np.int64))
            payload = int(((sizes + line - 1) // line).sum()) * line
        else:
            payload = (payload + line - 1) // line * line
        return directory, payload

    def read_cost(self, records, *, line=None, pad_records=False):
        """Return (directory bytes, payload bytes) for one batch of distinct opens.

        A line size charges the union of touched lines in independently aligned
        streams. Padding places each record at a fresh line. A caller can sum
        costs across batches to account for repeated line fetches.
        """
        records = np.unique(np.asarray(records, dtype=np.intp))
        if np.any((records < 0) | (records >= len(self.offsets) - 1)):
            raise IndexError("rank record is outside the suffix directory")
        ends = np.unique(np.r_[records, records + 1])
        start = self.offsets[records].astype(np.int64)
        stop = self.offsets[records + 1].astype(np.int64)
        if line is None:
            return len(ends) * DIRECTORY_BYTES, int((stop - start).sum())
        line = _line_size(line)
        directory = len(np.unique(ends * DIRECTORY_BYTES // line)) * line
        if pad_records:
            payload = int(((stop - start + line - 1) // line).sum()) * line
            return directory, payload
        present = stop > start
        begin = start[present] // line
        finish = (stop[present] + line - 1) // line
        previous = np.r_[0, finish][:-1]
        payload_lines = np.maximum(0, finish - np.maximum(begin, previous)).sum()
        return directory, int(payload_lines) * line
