"""Independent append arenas for the existing compressed synopsis planes and exact direct bodies."""

from dataclasses import dataclass
from itertools import pairwise

import numpy as np
from kv_lattice_plane_pread import PlaneFile, descriptors, widths
from kv_lattice_residue import line
from kv_lattice_scale_planes import ScalePlaneStream


@dataclass
class ArenaStream:
    rows: int
    padded: bool
    hdir: np.ndarray
    bdir: np.ndarray
    headers: np.ndarray
    bodies: np.ndarray

    @property
    def directory_span(self):
        return line(self.hdir.nbytes) if self.padded else self.hdir.nbytes

    @property
    def header_span(self):
        return line(len(self.headers)) if self.padded else len(self.headers)

    def wire(self):
        gap = bytes(self.directory_span - self.hdir.nbytes)
        return (
            self.hdir.astype("<u4", copy=False).tobytes()
            + gap
            + self.bdir.astype("<u4", copy=False).tobytes()
            + gap
            + self.headers.tobytes()
            + bytes(self.header_span - len(self.headers))
            + self.bodies.tobytes()
        )

    @classmethod
    def from_wire(cls, source, rows, padded):
        if not isinstance(rows, int) or rows < 0:
            raise ValueError("invalid arena row count")
        blob = memoryview(source)
        d = 4 * ((rows + 127) // 128 + 1)
        area = line(d) if padded else d
        if len(blob) < 2 * area or (
            padded and (len(blob) % 128 or any(blob[d:area]) or any(blob[area + d : 2 * area]))
        ):
            raise ValueError("invalid arena directory extent or padding")
        hd = np.frombuffer(blob[:d], dtype="<u4")
        bd = np.frombuffer(blob[area : area + d], dtype="<u4")
        hbody = 2 * area + (line(int(hd[-1])) if padded else int(hd[-1]))
        if (
            hd[0]
            or bd[0]
            or np.any(hd[1:] <= hd[:-1])
            or np.any(bd[1:] <= bd[:-1])
            or hbody + int(bd[-1]) != len(blob)
            or (padded and (np.any(bd % 128) or any(blob[2 * area + int(hd[-1]) : hbody])))
        ):
            raise ValueError("invalid arena offsets or header padding")
        return cls(
            rows,
            padded,
            hd,
            bd,
            np.frombuffer(blob[2 * area : 2 * area + int(hd[-1])], dtype=np.uint8),
            np.frombuffer(blob[hbody:], dtype=np.uint8),
        )

    def complete_headers(self, codec):
        return codec.headers(ScalePlaneStream(self.rows, False, self.hdir, self.headers))

    def record(self, r, codec, codes, tags):
        if not 0 <= r < len(self.bdir) - 1 or len(codes) != self.rows or len(tags) != self.rows:
            raise ValueError("invalid arena record or retained values")
        window = slice(128 * r, min(128 * (r + 1), self.rows))
        return codec.decode_body(self.bodies[self.bdir[r] : self.bdir[r + 1]], codes[window], tags[window])

    def weighted(self, codec, weights, retained=None):
        if len(weights) != self.rows:
            raise ValueError("each historical row requires six weights")
        codes, tags = self.complete_headers(codec) if retained is None else retained
        if len(codes) != self.rows or len(tags) != self.rows:
            raise ValueError("invalid retained metadata extent")
        out = np.zeros((6, 128), dtype=np.float64)
        for r, (a, b) in enumerate(zip(self.bdir[:-1], self.bdir[1:], strict=True)):
            w = slice(128 * r, min(self.rows, 128 * (r + 1)))
            codec.accumulate_body(self.bodies[a:b], codes[w], tags[w], weights[w], out)
        return out


def offsets(lengths):
    total = np.r_[0, np.cumsum(lengths, dtype=np.int64)]
    if total[-1] > 0xFFFFFFFF:
        raise ValueError("arena exceeds its 32-bit offset domain")
    return total.astype(np.uint32)


def transpose(s, layout, *, padded):
    """Transcribe the exact existing fields; each body is independently aligned when requested."""
    hd = offsets(layout.reserved_header)
    bd = offsets(line(layout.body) if padded else layout.body)
    h = np.empty(int(hd[-1]), dtype=np.uint8)
    b = np.zeros(int(bd[-1]), dtype=np.uint8)
    for i, at in enumerate(s.directory[:-1].astype(np.int64)):
        split = at + layout.reserved_header[i]
        end = split + layout.body[i]
        start = int(bd[i])
        h[hd[i] : hd[i + 1]] = s.data[at:split]
        b[start : start + layout.body[i]] = s.data[split:end]
    return ArenaStream(s.rows, padded, hd, bd, h, b)


def causal_prefix(full, n, tail):
    """Reuse completed records and replace the active tail with its actual contemporaneous wire."""
    if not 0 <= n <= full.rows or (
        n % 128 and (tail is None or tail.rows != n % 128 or tail.padded != full.padded)
    ):
        raise ValueError("invalid arena prefix or live tail")
    count, active = divmod(n, 128)
    h = int(full.hdir[count])
    b = int(full.bdir[count])
    if active:
        hd = np.r_[full.hdir[: count + 1], np.uint32(h + len(tail.headers))]
        bd = np.r_[full.bdir[: count + 1], np.uint32(b + len(tail.bodies))]
        headers = np.r_[full.headers[:h], tail.headers]
        bodies = np.r_[full.bodies[:b], tail.bodies]
    else:
        hd = full.hdir[: count + 1]
        bd = full.bdir[: count + 1]
        headers = full.headers[:h]
        bodies = full.bodies[:b]
    return ArenaStream(n, full.padded, hd, bd, headers, bodies)


class ArenaFile(PlaneFile):
    """An aligned file. Header-only requests can omit the body directory entirely."""

    def __init__(self, meter, rows, codec):
        super().__init__(meter, rows, codec)
        self.area = self.base
        self.headstart = 2 * self.area
        if self.headstart > self.file_size:
            raise ValueError("partial arena directories")

    def head_offsets(self, start, stop):
        ix = np.frombuffer(self.file.take(4 * start, 4 * (stop - start + 1)), dtype="<u4").astype(np.int64)
        if (
            np.any(np.diff(ix) <= 0)
            or self.headstart + int(ix[-1]) > self.file_size
            or (start == 0 and ix[0] != 0)
        ):
            raise ValueError("invalid synopsis-directory range")
        return self.headstart + ix

    def headers(self, start=0, length=None):
        """Partial header reads use only the requested fields. Complete headers use the coalesced path."""
        length = self.rows - start if length is None else length
        if not 0 <= start <= self.rows or not 0 <= length <= self.rows - start:
            raise ValueError("invalid arena header window")
        if start == 0 and length == self.rows:
            return self.scan(retain=False)
        c = np.empty(length, dtype=np.uint16)
        t = np.empty(length, dtype=np.uint8)
        if not length:
            return c, t, []
        r0, r1 = start // 128, (start + length + 127) // 128
        loc = self.head_offsets(r0, r1)
        for j, r in enumerate(range(r0, r1)):
            n = min(128, self.rows - 128 * r)
            a = max(0, start - 128 * r)
            b = min(n, start + length - 128 * r)
            codes, tags, stop = self.header(int(loc[j]), int(loc[j + 1]), n, a, b)
            if stop != loc[j + 1]:
                raise ValueError("arena header length disagrees with directory")
            at = 128 * r + a - start
            c[at : at + b - a] = codes
            t[at : at + b - a] = tags
        return c, t, []

    def headers_coalesced(self, start, length):
        """Fetch a contiguous run of participating headers instead of scatter-reading individual fields."""
        if not 0 <= start <= self.rows or not 0 <= length <= self.rows - start:
            raise ValueError("invalid contiguous arena window")
        if not length:
            return self.headers(start, 0)
        r0, r1 = start // 128, (start + length + 127) // 128
        loc = self.head_offsets(r0, r1)
        index = (loc - loc[0]).astype(np.uint32)
        n = min(self.rows, r1 * 128) - r0 * 128
        tail = n % 128
        total = int(index[-1])
        need = int(index[-2]) + 36 + 2 * tail if tail else total
        if need > total:
            raise ValueError("active synopsis exceeds contiguous range")
        blob = self.file.take(int(loc[0]), need) + bytes(total - need)
        return (
            *self.codec.headers(
                ScalePlaneStream(n, False, index, np.frombuffer(blob, dtype=np.uint8)), start % 128, length
            ),
            [],
        )

    def scan(self, *, retain):
        """Read both directories in one positioned call when later body access is requested."""
        d = 4 * (self.records + 1)
        first = self.file.take(0, self.area + d if retain else d)
        hd = np.frombuffer(first[:d], dtype="<u4")
        if hd[0] or np.any(hd[1:] <= hd[:-1]):
            raise ValueError("invalid arena header directory")
        tail = self.rows % 128
        need = int(hd[-2]) + 36 + 2 * tail if tail else int(hd[-1])
        hi = int(hd[-1])
        body_at = self.headstart + line(hi)
        if not 0 <= need <= hi or body_at > self.file_size:
            raise ValueError("invalid synopsis arena bounds")
        packed = self.file.take(self.headstart, need) if need else b""
        # Reconstruct only the unoccupied reserved scale slots skipped at EOF of the active header.
        data = np.frombuffer(packed + bytes(hi - need), dtype=np.uint8)
        lens = np.diff(hd)
        if np.any(lens < 36) or np.any(36 + 16 * data[hd[:-1].astype(np.int64) + 2].astype(np.int32) != lens):
            raise ValueError("incomplete in-arena record fields")
        codes, tags = self.codec.headers(ScalePlaneStream(self.rows, False, hd, data))
        if not retain:
            return codes, tags, []
        bd = np.frombuffer(first[self.area : self.area + d], dtype="<u4").astype(np.int64)
        if bd[0] or np.any(np.diff(bd) <= 0) or np.any(bd % 128) or body_at + bd[-1] != self.file_size:
            raise ValueError("invalid arena body directory")
        return codes, tags, [(body_at + int(a), body_at + int(b)) for a, b in pairwise(bd)]

    def single(self, i):
        """Read one full value without retained headers from both directories and the requested body."""
        if not 0 <= i < self.rows:
            raise ValueError("invalid arena row")
        r, slot = divmod(i, 128)
        n = min(128, self.rows - 128 * r)
        hd = self.head_offsets(r, r + 1)
        codes, tags, stop = self.header(int(hd[0]), int(hd[1]), n, slot, slot + 1)
        if stop != hd[1]:
            raise ValueError("invalid individual arena header")
        # The terminal header offset locates the independent body arena.
        total = int.from_bytes(self.file.take(4 * self.records, 4), "little")
        loc = np.frombuffer(self.file.take(self.area + 4 * r, 8), dtype="<u4").astype(np.int64)
        body_at = self.headstart + line(total)
        a, b = map(int, body_at + loc)
        if a >= b or b > self.file_size or b % 128 or a % 128:
            raise ValueError("invalid random body extent")
        first = self.file.take(a, 18)
        mode, base, bits, escape, raw = descriptors(first, n)
        group, inside = divmod(slot, 16)
        before = int.from_bytes(first[2 + 2 * group : 4 + 2 * group], "little") if group else 0
        nibs = ((inside + 1) * bits + 7) // 8
        ds = self.file.take(a + 18 + 2 * group * bits, nibs) if nibs else b""
        desc = widths(ds, bits, 0, inside + 1, base, escape, raw)
        d = int(desc[-1])
        pos = a + 18 + 16 * bits + before + int(np.where(desc[:-1] == 0, 77, desc[:-1]).sum())
        if pos + (d or 77) > b:
            raise ValueError("body coordinate exceeds selected record")
        return self.codec.single(self.file.take(pos, d or 77), int(codes[0]), int(tags[0]), mode, d), int(tags[0])


def prices(full, body_lengths):
    """Prices from a physical aligned snapshot and the true logical width of each value body."""
    if (
        not full.padded
        or len(body_lengths) != len(full.bdir) - 1
        or not np.array_equal(line(body_lengths), np.diff(full.bdir))
    ):
        raise ValueError("arena body lengths do not account for physical alignment")
    n = full.rows
    tail = n % 128
    dirbytes = full.hdir.nbytes
    d = full.directory_span
    h = len(full.headers)
    b = int(np.sum(body_lengths))
    head_scan = h - (256 - 2 * tail) if tail else h
    useful_head = head_scan - (32 - (tail + 3) // 4) if tail else h
    return {
        "arena_bytes": 2 * dirbytes + h + b,
        "arena_aligned": 2 * d + line(h) + len(full.bodies),
        "arena_directory_bytes": 2 * dirbytes,
        "arena_directory_lines": 2 * d,
        "reserved_headers": h,
        "body_useful": b,
        "body_lines": len(full.bodies),
        "header_useful": useful_head,
        "header_returned": dirbytes + head_scan,
        "header_lines": d + line(head_scan),
        "retained_header_returned": d + dirbytes + head_scan,
        "retained_header_lines": 2 * d + line(head_scan),
    }
