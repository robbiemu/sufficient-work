"""Positioned reads of actual aligned plane records, including partial row and synopsis requests."""

import os

import numpy as np

from kv_lattice_residue import line


def symbols(data, width, first_bit, count):
    if width == 0:
        return np.zeros(count, dtype=np.uint32)
    p = np.frombuffer(data + bytes(2), dtype=np.uint8).astype(np.uint32)
    bits = first_bit + width * np.arange(count)
    i = bits // 8
    return ((p[i] | (p[i + 1] << 8) | (p[i + 2] << 16)) >> ((bits % 8).astype(np.uint32))) & ((1 << width) - 1)


def prelude(data, count):
    base, bits = int.from_bytes(data[:2], "little"), data[2]
    if (
        len(data) != 4
        or base > 33920
        or bits > 16
        or data[3] + 1 != count
        or (count < 128 and (base or bits != 16))
    ):
        raise ValueError("invalid positioned plane prelude")
    return base, bits


def descriptors(first, n):
    modes, base, selector = int.from_bytes(first[:2], "little"), first[2], first[3]
    bits, escape, raw = selector & 15, bool(selector & 16), bool(selector & 32)
    if (
        modes >= 4096
        or bits > 8
        or selector & 192
        or raw != (n < 128)
        or (raw and (bits != 8 or base or not escape))
    ):
        raise ValueError("invalid positioned body descriptor")
    return modes, base, bits, escape, raw


def widths(data, bits, start, n, base, escape, raw):
    x = symbols(data, bits, start, n)
    d = x if raw else np.where(escape & (x == (1 << bits) - 1), 0, base + x)
    if np.any(d > 254) or (not raw and not escape and np.any(d == 0)):
        raise ValueError("invalid positioned body length")
    return d


class PlaneFile:
    """The backing meter supplies take(offset,size) and a real file descriptor."""

    def __init__(self, meter, rows, codec):
        self.file, self.rows, self.codec = meter, rows, codec
        self.records = (rows + 127) // 128
        self.base = line(4 * (self.records + 1))
        self.file_size = os.fstat(meter.fd).st_size
        if self.base > self.file_size or self.file_size % 128:
            raise ValueError("invalid positioned plane stream size")

    def offsets(self, r0, r1):
        directory = np.frombuffer(self.file.take(4 * r0, 4 * (r1 - r0 + 1)), dtype="<u4").astype(np.int64)
        if (
            np.any(directory % 128)
            or np.any(np.diff(directory) <= 0)
            or self.base + directory[-1] > self.file_size
            or (r0 == 0 and directory[0] != 0)
            or (r1 == self.records and self.base + directory[-1] != self.file_size)
        ):
            raise ValueError("invalid positioned outer directory")
        return directory + self.base

    def header(self, at, end, n, a, b):
        if at + 4 > end:
            raise ValueError("truncated plane header")
        base, bits = prelude(self.file.take(at, 4), n)
        reserved = 36 + 16 * bits
        if at + reserved > end or not 0 <= a < b <= n:
            raise ValueError("bad positioned window or reserved extent")
        ta, te = at + 4 + a // 4, at + 4 + (b + 3) // 4
        sa, se = at + 36 + a * bits // 8, at + 36 + (b * bits + 7) // 8
        if te == sa and se > sa:
            payload = self.file.take(ta, se - ta)
            tags, scales = payload[: te - ta], payload[te - ta :]
        else:
            tags = self.file.take(ta, te - ta)
            scales = self.file.take(sa, se - sa) if se > sa else b""
        tags = symbols(tags, 2, (2 * a) % 8, b - a).astype(np.uint8)
        codes = base + symbols(scales, bits, (a * bits) % 8, b - a)
        if np.any(codes > 33920):
            raise ValueError("positioned scale code outside registered domain")
        return codes.astype(np.uint16), tags, at + reserved

    def headers(self, start=0, length=None):
        """Read one directory slice and only requested scale/tag bytes; return value-body ranges."""
        length = self.rows - start if length is None else length
        if not 0 <= start <= self.rows or not 0 <= length <= self.rows - start:
            raise ValueError("invalid file synopsis window")
        codes = np.empty(length, dtype=np.uint16)
        tags = np.empty(length, dtype=np.uint8)
        ranges = []
        if not length:
            return codes, tags, ranges
        r0, r1 = start // 128, (start + length + 127) // 128
        offsets = self.offsets(r0, r1)
        for j, r in enumerate(range(r0, r1)):
            n = min(128, self.rows - 128 * r)
            a = max(0, start - 128 * r)
            b = min(n, start + length - 128 * r)
            c, t, body_at = self.header(int(offsets[j]), int(offsets[j + 1]), n, a, b)
            lo = 128 * r + a - start
            codes[lo : lo + b - a] = c
            tags[lo : lo + b - a] = t
            ranges.append((body_at, int(offsets[j + 1])))
        return codes, tags, ranges

    def body(self, region, n, *, exact):
        """Read the checked record from its body boundary, retaining both independent header planes."""
        at, end = region
        if end - at < 146:
            raise ValueError("record shorter than minimum complete/open body")
        if not exact:
            return self.file.take(at, end - at)
        # The maximum width directory is 146 bytes. Every complete body contains at
        # least 128 one-byte rows beyond an >=18-byte header; every open body starts
        # with a 146-byte header. This peek stays within the logical body in both cases.
        first = self.file.take(at, 146)
        _, base, bits, escape, raw = descriptors(first, n)
        desc = widths(first[18:], bits, 0, n, base, escape, raw)
        logical = 18 + 16 * bits + int(np.where(desc == 0, 77, desc).sum())
        if not 146 <= logical <= end - at or end - at - logical >= 128:
            raise ValueError("invalid positioned exact-body extent")
        return first + self.file.take(at + 146, logical - 146) if logical > 146 else first

    def single(self, i):
        codes, tags, ranges = self.headers(i, 1)
        n = min(128, self.rows - 128 * (i // 128))
        row = i % 128
        slot, inside = divmod(row, 16)
        at, end = ranges[0]
        first = self.file.take(at, 18)
        mode, base, bits, escape, raw = descriptors(first, n)
        before = int.from_bytes(first[2 + 2 * slot : 4 + 2 * slot], "little") if slot else 0
        need = ((inside + 1) * bits + 7) // 8
        ds = self.file.take(at + 18 + 2 * slot * bits, need) if need else b""
        d = widths(ds, bits, 0, inside + 1, base, escape, raw)
        pos = at + 18 + 16 * bits + before + int(np.where(d[:-1] == 0, 77, d[:-1]).sum())
        item = int(d[-1])
        size = item or 77
        if pos + size > end:
            raise ValueError("positioned point exceeds record")
        return self.codec.single(self.file.take(pos, size), int(codes[0]), int(tags[0]), mode, item), int(tags[0])

    def weighted_bodies(self, retained, weights, *, exact):
        codes, tags, ranges = retained
        if len(codes) != self.rows or len(tags) != self.rows or len(ranges) != self.records:
            raise ValueError("complete retained metadata is required")
        total = np.zeros((6, 128), dtype=np.float64)
        for r, region in enumerate(ranges):
            a = 128 * r
            b = min(a + 128, self.rows)
            raw = self.body(region, b - a, exact=exact)
            self.codec.accumulate_body(raw, codes[a:b], tags[a:b], weights[a:b], total)
        return total
