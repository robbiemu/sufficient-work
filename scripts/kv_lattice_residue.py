"""Append, serialize and fetch independently addressable records of exact lattice coordinates."""

import ctypes
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from kv_lattice_native import matrix


def line(n):
    return 128 * ((n + 127) // 128)


@dataclass
class ResidueStream:
    rows: int
    padded: bool
    directory: np.ndarray
    data: np.ndarray

    def wire(self):
        index = self.directory.astype("<u4", copy=False).tobytes()
        padding = bytes(line(len(index)) - len(index)) if self.padded else b""
        return index + padding + self.data.tobytes()

    @classmethod
    def from_wire(cls, source, rows, padded):
        """The cache supplies its row count and alignment policy out of band."""
        if not isinstance(rows, int) or rows < 0:
            raise ValueError("invalid row count")
        raw = memoryview(source)
        size = 4 * ((rows + 127) // 128 + 1)
        start = line(size) if padded else size
        if len(raw) < start or (padded and (len(raw) % 128 or any(raw[size:start]))):
            raise ValueError("invalid stream extent or directory padding")
        directory = np.frombuffer(raw[:size], dtype="<u4").astype(np.uint32, copy=False)
        data = np.frombuffer(raw[start:], dtype=np.uint8)
        if (directory[0] or directory[-1] != len(data) or np.any(directory[1:] <= directory[:-1])
                or (padded and np.any(directory % 128))):
            raise ValueError("invalid record offsets")
        return cls(rows, padded, directory, data)


class ResidueCodec:
    def __init__(self, path):
        self.lib = ctypes.CDLL(str(Path(path).resolve()))
        self.lib.kvres_error.restype = ctypes.c_char_p
        self.lib.kvres_error.argtypes = []
        n = ctypes.c_size_t
        def ptr(dtype, ndim=1):
            return np.ctypeslib.ndpointer(dtype=dtype, ndim=ndim, flags="C_CONTIGUOUS")
        u8, f64 = ptr(np.uint8), ptr(np.float64, 2)
        directory, packed, raw = ptr(np.uint32), ptr(np.uint8, 2), ptr(np.uint16, 2)
        encoder = [n, u8, ctypes.c_int, ctypes.c_int, ctypes.c_int, directory, u8, n, ctypes.POINTER(n)]
        decoder = [directory, u8, n, n]
        signatures = {
            "widths": [packed, n, ptr(np.uint16, 2), ptr(np.uint8, 2)],
            "from_packed": [packed, *encoder], "from_bf16": [raw, *encoder],
            "decode": [*decoder, n, n, f64, u8], "weighted": [*decoder, f64, f64],
            "row": [u8, n, ctypes.c_uint16, ctypes.c_int, ptr(np.float64), u8],
        }
        for name, args in signatures.items():
            function = getattr(self.lib, "kvres_" + name)
            function.argtypes = args
            function.restype = ctypes.c_int

    def check(self, status):
        if status:
            raise ValueError(self.lib.kvres_error().decode())

    def widths(self, payload):
        packed = matrix(payload, np.uint8, 79)
        lengths = np.empty((len(packed), 2), dtype=np.uint16)
        modes = np.empty(((len(packed) + 127) // 128, 6), dtype=np.uint8)
        self.check(self.lib.kvres_widths(packed, len(packed), lengths, modes))
        return lengths, modes

    def encode(self, rows, *, adaptive=True, cap=88, padded=False, tags=None):
        """Accept native-width BF16 words or canonical 79-byte records, with optional radius tags."""
        source = np.asarray(rows)
        if source.dtype == np.uint8:
            rows = matrix(source, np.uint8, 79)
            function = self.lib.kvres_from_packed
        else:
            rows = matrix(source, np.uint16, 128)
            function = self.lib.kvres_from_bf16
        n = len(rows)
        if not isinstance(cap, int) or not 79 <= cap <= 254:
            raise ValueError("a direct row cap from 79 through 254 is required")
        tags = np.zeros(n, dtype=np.uint8) if tags is None else np.ascontiguousarray(tags)
        if tags.shape != (n,) or tags.dtype != np.uint8 or np.any(tags > 3):
            raise ValueError("expected a two-bit tag per row")
        count = (n + 127) // 128
        bound = count * (144 + (127 if padded else 0)) + n * cap
        if bound > 0xffffffff:
            raise ValueError("stream exceeds its 32-bit record offset domain")
        data = np.empty(bound, dtype=np.uint8)
        offsets = np.empty(count + 1, dtype=np.uint32)
        length = ctypes.c_size_t()
        self.check(function(rows, n, tags, adaptive, cap, padded, offsets, data, bound, ctypes.byref(length)))
        return ResidueStream(n, padded, offsets, data[:length.value].copy())

    def decode(self, stream, start=0, length=None):
        if length is None:
            length = stream.rows - start
        if not 0 <= start <= stream.rows or not 0 <= length <= stream.rows - start:
            raise ValueError("row window outside stream")
        values = np.empty((length, 128), dtype=np.float64)
        tags = np.empty(length, dtype=np.uint8)
        self.check(self.lib.kvres_decode(stream.directory, stream.data, len(stream.data), stream.rows,
                                         start, length, values, tags))
        return values, tags

    def single(self, payload, parameters, descriptor):
        """Decode one payload fetched with its 12-bit record parameters and one length byte."""
        if not 0 <= parameters < 4096 or not 0 <= descriptor <= 254:
            raise ValueError("invalid row parameters")
        data = np.frombuffer(payload, dtype=np.uint8)
        out, tag = np.empty(128, dtype=np.float64), np.empty(1, dtype=np.uint8)
        self.check(self.lib.kvres_row(data, len(data), parameters, descriptor, out, tag))
        return out, int(tag[0])

    def weighted(self, stream, weights):
        weights = matrix(weights, np.float64, 6)
        if len(weights) != stream.rows:
            raise ValueError("each historical row needs six weights")
        output = np.empty((6, 128), dtype=np.float64)
        self.check(self.lib.kvres_weighted(stream.directory, stream.data, len(stream.data), stream.rows,
                                           weights, output))
        return output


def price(lengths, rows, cap, adaptive=True, padded=False):
    """Exact prefix; the in-progress record always uses fixed k=2."""
    if not 0 <= rows <= len(lengths) or lengths.ndim != 2 or lengths.shape[1] != 2:
        raise ValueError("expected fixed and adaptive lengths covering the query prefix")
    records, tail = divmod(rows, 128)
    full = lengths[:128 * records, int(adaptive)].reshape(records, 128)
    sizes = 144 + np.where(full <= cap, full, 79).sum(axis=1, dtype=np.int64)
    count = records
    if tail:
        direct = lengths[128 * records:rows, 0]
        last = 144 + np.where(direct <= cap, direct, 79).sum(dtype=np.int64)
        sizes = np.append(sizes, last)
        count += 1
    directory = 4 * (count + 1)
    if padded:
        return int(line(directory) + line(sizes).sum())
    return int(directory + sizes.sum())
