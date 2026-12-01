"""Parity, header-bit and per-record width-directory variants of the exact Rice value layout."""

import ctypes
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from kv_lattice_native import matrix
from kv_lattice_residue import ResidueStream, line


PARITY, HEADER_BITS, DIRECTORY = 1, 2, 4
SPAN_BITS = np.array([0] + [(x - 1).bit_length() for x in range(1, 257)], dtype=np.uint8)


@dataclass
class CompactStream(ResidueStream):
    flags: int

    @classmethod
    def from_wire(cls, source, rows, padded, flags):
        if not 0 <= flags <= 7:
            raise ValueError("unknown compact format")
        s = ResidueStream.from_wire(source, rows, padded)
        return cls(s.rows, s.padded, s.directory, s.data, flags)


class CompactCodec:
    def __init__(self, path):
        self.lib = ctypes.CDLL(str(Path(path).resolve()))
        self.lib.kvcmp_error.restype = ctypes.c_char_p
        self.lib.kvcmp_error.argtypes = []
        n, flag = ctypes.c_size_t, ctypes.c_int

        def ptr(dtype, ndim=1):
            return np.ctypeslib.ndpointer(dtype=dtype, ndim=ndim, flags="C_CONTIGUOUS")

        byte, directory = ptr(np.uint8), ptr(np.uint32)
        packed, words, values = ptr(np.uint8, 2), ptr(np.uint16, 2), ptr(np.float64, 2)
        enc = [n, byte, flag, flag, flag, flag, directory, byte, n, ctypes.POINTER(n)]
        signatures = {
            "stats": [
                packed,
                n,
                ptr(np.uint8, 2),
                ptr(np.uint64, 2),
                ptr(np.uint64, 2),
                ptr(np.uint64),
                ptr(np.uint64),
                ptr(np.uint64, 2),
            ],
            "from_packed": [packed, *enc],
            "from_bf16": [words, *enc],
            "decode": [directory, byte, n, n, n, n, flag, values, byte],
            "weighted": [directory, byte, n, n, flag, values, values],
            "row": [byte, n, ctypes.c_uint16, flag, flag, ptr(np.float64), byte],
        }
        for name, signature in signatures.items():
            function = getattr(self.lib, "kvcmp_" + name)
            function.argtypes = signature
            function.restype = ctypes.c_int

    def check(self, status):
        if status:
            raise ValueError(self.lib.kvcmp_error().decode())

    def stats(self, payload):
        p = matrix(payload, np.uint8, 79)
        lengths = np.empty((len(p), 8), dtype=np.uint8)
        hist = {
            key: np.empty(shape, dtype=np.uint64)
            for key, shape in (
                ("coordinates", (128, 157)),
                ("golay", (5, 4096)),
                ("parities", (64,)),
                ("scales", (33921,)),
            )
        }
        bits = np.empty((2, 2), dtype=np.uint64)
        self.check(self.lib.kvcmp_stats(p, len(p), lengths, *hist.values(), bits))
        return lengths, hist, bits

    def encode(self, rows, *, adaptive=True, cap=88, padded=False, tags=None, flags=7):
        if not isinstance(cap, int) or not 79 <= cap <= 254 or not isinstance(flags, int) or not 0 <= flags <= 7:
            raise ValueError("invalid compact options")
        src = np.asarray(rows)
        if src.dtype == np.uint8:
            src = matrix(src, np.uint8, 79)
            fn = self.lib.kvcmp_from_packed
        else:
            src = matrix(src, np.uint16, 128)
            fn = self.lib.kvcmp_from_bf16
        n = len(src)
        tags = np.zeros(n, dtype=np.uint8) if tags is None else np.ascontiguousarray(tags)
        if tags.dtype != np.uint8 or tags.shape != (n,) or np.any(tags > 3):
            raise ValueError("expected a two-bit tag per row")
        count = (n + 127) // 128
        capacity = count * (146 + (127 if padded else 0)) + n * cap
        if capacity > 0xFFFFFFFF:
            raise ValueError("stream exceeds its offset domain")
        data = np.empty(capacity, dtype=np.uint8)
        offsets = np.empty(count + 1, dtype=np.uint32)
        used = ctypes.c_size_t()
        self.check(fn(src, n, tags, adaptive, cap, padded, flags, offsets, data, capacity, ctypes.byref(used)))
        return CompactStream(n, padded, offsets, data[: used.value].copy(), flags)

    def decode(self, s, start=0, length=None):
        length = s.rows - start if length is None else length
        if not 0 <= start <= s.rows or not 0 <= length <= s.rows - start:
            raise ValueError("window outside stream")
        out, tags = np.empty((length, 128), dtype=np.float64), np.empty(length, dtype=np.uint8)
        self.check(
            self.lib.kvcmp_decode(s.directory, s.data, len(s.data), s.rows, start, length, s.flags, out, tags)
        )
        return out, tags

    def single(self, payload, parameters, descriptor, flags):
        if not 0 <= parameters < 4096 or not 0 <= descriptor <= 254 or not 0 <= flags <= 7:
            raise ValueError("invalid compact row parameters")
        data = np.frombuffer(payload, dtype=np.uint8)
        out, tag = np.empty(128, dtype=np.float64), np.zeros(1, dtype=np.uint8)
        self.check(self.lib.kvcmp_row(data, len(data), parameters, descriptor, flags, out, tag))
        return out, int(tag[0])

    def weighted(self, s, weights):
        weights = matrix(weights, np.float64, 6)
        if len(weights) != s.rows:
            raise ValueError("expected six head weights for every historical value")
        out = np.empty((6, 128), dtype=np.float64)
        self.check(self.lib.kvcmp_weighted(s.directory, s.data, len(s.data), s.rows, s.flags, weights, out))
        return out


def full_layout(lengths, adaptive, cap, flags):
    """Per-full-record payload, directory, descriptor bits and escape count."""
    count = len(lengths) // 128
    direct = lengths[: 128 * count, 4 * int(adaptive) + (flags & 3)].reshape(count, 128)
    escaped = direct > cap
    payload = np.where(escaped, 79, direct).sum(axis=1, dtype=np.int64)
    if flags & DIRECTORY:
        lo = np.where(escaped, 255, direct).min(axis=1).astype(np.int16)
        hi = np.where(escaped, 0, direct).max(axis=1).astype(np.int16)
        span = np.where(hi > 0, hi - lo + 1 + escaped.any(axis=1), 1)
        bits = SPAN_BITS[span]
        metadata = 18 + 16 * bits.astype(np.int16)
    else:
        bits = np.full(count, 8, dtype=np.int16)
        metadata = np.full(count, 144, dtype=np.int16)
    return payload, metadata, bits, escaped.sum(axis=1)


def prefix_price(lengths, rows, adaptive, cap, flags, cumulative):
    """Use the fixed k=2 open tail at every prefix, even when that block later seals."""
    if not 0 <= rows <= len(lengths):
        raise ValueError("incomplete width census")
    records, tail = divmod(rows, 128)
    tight, aligned, escapes = (int(v[records]) for v in cumulative)
    outer = 4 * (records + bool(tail) + 1)
    if tail:
        last = lengths[records * 128 : rows, flags & 3]
        escaped = last > cap
        last_size = (146 if flags & DIRECTORY else 144) + int(np.where(escaped, 79, last).sum())
        tight += last_size
        aligned += line(last_size)
        escapes += int(escaped.sum())
    return tight + outer, aligned + line(outer), escapes


def prices(lengths, adaptive, cap, flags):
    payload, meta, bits, escapes = full_layout(lengths, adaptive, cap, flags)
    sizes = payload + meta
    return [np.r_[0, np.cumsum(a, dtype=np.int64)] for a in (sizes, line(sizes), escapes)], bits
