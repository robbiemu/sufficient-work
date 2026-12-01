"""Single-writer live-tail reference using four actual independently appendable backing files."""

import os
from collections import Counter

import numpy as np
from kv_lattice_plane_arenas import transpose
from kv_lattice_residue import line


class ArenaAppender:
    """Publish snapshots on completed calls. The caller serializes readers and the single writer."""

    def __init__(self, folder, codec, dtype=np.uint16, *, cap=88):
        if dtype not in (np.uint16, np.uint8):
            raise ValueError("expected BF16 words or canonical byte rows")
        self.codec = codec
        self.cap = cap
        self.rows = 0
        self.closed_records = 0
        self.fill = 0
        self.hstart = self.bstart = self.cursor = 0
        self.hlen = self.blen = 0
        self.queue = np.empty((128, 128 if dtype == np.uint16 else 79), dtype=dtype)
        self.tags = np.empty(128, dtype=np.uint8)
        self.fd = {
            k: os.open(folder / k, os.O_RDWR | os.O_CREAT | os.O_EXCL, 0o600)
            for k in ("hdir", "bdir", "headers", "bodies")
        }
        self.state = {name: 0 for name in self.fd}
        self.writes = Counter()
        self.calls = Counter()
        self.resize = Counter()
        self.by_phase = Counter()
        self.phase = "init"
        self.failed = False
        for k in ("hdir", "bdir"):
            self._extent(k, 128)
            self._write(k, 0, (0).to_bytes(4, "little"))

    def _write(self, k, at, data):
        if not data:
            return
        v = os.pwrite(self.fd[k], data, at)
        if v != len(data):
            raise OSError("short positioned arena write")
        self.writes[k] += v
        self.calls[k] += 1
        self.by_phase[self.phase] += v

    def _extent(self, k, extent):
        if self.state[k] != extent:
            os.ftruncate(self.fd[k], extent)
            self.state[k] = extent
            self.resize[k] += 1

    def _endpoint(self, k, value):
        self._extent(k, line(4 * (self.closed_records + 2)))
        self._write(k, 4 * (self.closed_records + 1), int(value).to_bytes(4, "little"))

    def append(self, row, tag):
        if self.failed:
            raise RuntimeError("backing files failed during a previous append")
        try:
            self._append(row, tag)
        except OSError:
            self.failed = True
            raise

    def _append(self, row, tag):
        x = np.asarray(row)
        if (
            x.dtype != self.queue.dtype
            or x.shape != self.queue.shape[1:]
            or not isinstance(tag, (int, np.integer))
            or not 0 <= tag < 4
        ):
            raise ValueError("expected one registered row and two-bit radius class")
        i = self.fill
        self.queue[i] = x
        self.tags[i] = tag
        if i == 127:
            self.phase = "seal"
            # All 128 source rows are now known. Rewrite only the last record in each arena.
            s = self.codec.encode(self.queue, tags=self.tags, cap=self.cap, padded=True)
            frame = transpose(s, self.codec.layout(s), padded=True)
            self.hlen = self.hstart + len(frame.headers)
            self.blen = self.bstart + len(frame.bodies)
            self._write("headers", self.hstart, frame.headers.tobytes())
            # Truncating to the logical header end before extending clears obsolete open slots.
            self._extent("headers", self.hlen)
            self._extent("headers", line(self.hlen))
            self._extent("bodies", self.blen)
            self._write("bodies", self.bstart, frame.bodies.tobytes())
            self._endpoint("hdir", self.hlen)
            self._endpoint("bdir", self.blen)
            self.closed_records += 1
            self.fill = 0
            self.hstart = self.hlen
            self.bstart = self.blen
        else:
            self.phase = "live"
            # Sole-row encoding uses fixed k=2 and the same cap as its live record.
            one = self.codec.encode(x[None], cap=self.cap, tags=np.array([tag], dtype=np.uint8))
            scale = one.data[36:38].tobytes()
            d = int(one.data[292 + 18])
            size = d or 77
            point = one.data[292 + 146 : 292 + 146 + size].tobytes()
            if len(point) != size:
                raise ArithmeticError("incomplete append source body")
            if i == 0:
                self.hlen = self.hstart + 292
                self._extent("headers", line(self.hlen))
                self._write("headers", self.hstart, bytes((0, 0, 16, 0)))
                self._endpoint("hdir", self.hlen)
                self.cursor = 146
                old_b = self.blen
                self.blen = self.bstart + line(self.cursor + size)
                self._extent("bodies", self.blen)
                self._write("bodies", self.bstart, bytes((85, 5, 0, 56)))
            else:
                old_b = self.blen
                self.blen = self.bstart + line(self.cursor + size)
                self._extent("bodies", self.blen)
                self._write("headers", self.hstart + 3, bytes([i]))
            if i % 4 == 0:
                self.tag_byte = 0
            self.tag_byte |= int(tag) << (2 * (i % 4))
            self._write("headers", self.hstart + 4 + i // 4, bytes([self.tag_byte]))
            self._write("headers", self.hstart + 36 + 2 * i, scale)
            self._write("bodies", self.bstart + 18 + i, bytes([d]))
            if i and i % 16 == 0:
                self._write(
                    "bodies", self.bstart + 4 + 2 * (i // 16 - 1), (self.cursor - 146).to_bytes(2, "little")
                )
            self._write("bodies", self.bstart + self.cursor, point)
            self.cursor += size
            if old_b != self.blen:
                self._endpoint("bdir", self.blen)
            self.fill += 1
        self.rows += 1

    def wire(self):
        if self.failed:
            raise RuntimeError("incomplete arena writes cannot be published")
        fields = [os.pread(self.fd[k], self.state[k], 0) for k in ("hdir", "bdir", "headers", "bodies")]
        if any(len(f) != n for f, n in zip(fields, self.state.values(), strict=True)):
            raise OSError("short arena snapshot read")
        return b"".join(fields)

    def close(self):
        for fd in self.fd.values():
            os.close(fd)
