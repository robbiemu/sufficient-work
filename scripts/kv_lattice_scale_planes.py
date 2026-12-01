"""Direct value records with independent compressed scale and two-bit radius planes."""

import ctypes
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from kv_lattice_native import matrix
from kv_lattice_residue import ResidueStream, line
from kv_lattice_residue_compact import CompactCodec

ScalePlaneStream = ResidueStream


@dataclass
class PlaneLayout:
    logical: np.ndarray
    padded: np.ndarray
    reserved_header: np.ndarray
    header: np.ndarray
    header_lines: np.ndarray
    body: np.ndarray
    body_lines: np.ndarray
    scale_bits: np.ndarray
    descriptor_bytes: np.ndarray
    directory: int
    directory_lines: int


def covered(*spans):
    """Bytes in the union of 128-byte lines intersected by file ranges."""
    touched = set()
    for at, length in spans:
        if length:
            touched.update(range(int(at) // 128, (int(at) + int(length) - 1) // 128 + 1))
    return 128 * len(touched)


class ScalePlaneCodec:
    def __init__(self, path):
        self.compact = CompactCodec(path)
        self.lib = self.compact.lib
        self.lib.kvplane_error.argtypes = []
        self.lib.kvplane_error.restype = ctypes.c_char_p
        n, flag = ctypes.c_size_t, ctypes.c_int

        def ptr(dtype, ndim=1):
            return np.ctypeslib.ndpointer(dtype=dtype, ndim=ndim, flags="C_CONTIGUOUS")

        byte, code, offsets, values = ptr(np.uint8), ptr(np.uint16), ptr(np.uint32), ptr(np.float64, 2)
        prefix = [offsets, byte, n, n]
        signatures = {
            "transcode": [*prefix, flag, offsets, byte, n, ctypes.POINTER(n)],
            "decode": [*prefix, n, n, values, byte],
            "headers": [*prefix, n, n, code, byte],
            "weighted": [*prefix, values, values],
            "body": [byte, n, flag, code, byte, values],
            "row": [byte, n, ctypes.c_uint16, flag, ctypes.c_uint16, flag, ptr(np.float64)],
            "layout": [*prefix, ptr(np.uint32, 2)],
        }
        if hasattr(self.lib, "kvplane_body_weighted"):
            signatures["body_weighted"] = [byte, n, flag, code, byte, values, values]
        for name, sig in signatures.items():
            fn = getattr(self.lib, "kvplane_" + name)
            fn.argtypes, fn.restype = sig, ctypes.c_int

    def check(self, result):
        if result:
            raise ValueError(self.lib.kvplane_error().decode())

    @staticmethod
    def args(s):
        return s.directory, s.data, len(s.data), s.rows

    def transcode(self, compact, *, padded=False):
        if compact.flags != 7:
            raise ValueError("expected the parity, header-bit and packed-directory compact format")
        records = (compact.rows + 127) // 128
        bound = len(compact.data) + records * (292 + 128 + (127 if padded else 0))
        if bound > 0xFFFFFFFF:
            raise ValueError("stream exceeds 32-bit offset domain")
        data, index = np.empty(bound, dtype=np.uint8), np.empty(records + 1, dtype=np.uint32)
        used = ctypes.c_size_t()
        self.check(self.lib.kvplane_transcode(*self.args(compact), padded, index, data, bound, ctypes.byref(used)))
        return ScalePlaneStream(compact.rows, padded, index, data[: used.value].copy())

    def encode(self, rows, *, adaptive=True, cap=88, padded=False, tags=None):
        compact = self.compact.encode(rows, adaptive=adaptive, cap=cap, flags=7, tags=tags)
        return self.transcode(compact, padded=padded)

    @staticmethod
    def window(s, start, length):
        length = s.rows - start if length is None else length
        if not 0 <= start <= s.rows or not 0 <= length <= s.rows - start:
            raise ValueError("window outside plane stream")
        return start, length

    def headers(self, s, start=0, length=None):
        start, length = self.window(s, start, length)
        codes, tags = np.empty(length, dtype=np.uint16), np.empty(length, dtype=np.uint8)
        self.check(self.lib.kvplane_headers(*self.args(s), start, length, codes, tags))
        return codes, tags

    def decode(self, s, start=0, length=None):
        start, length = self.window(s, start, length)
        values, tags = np.empty((length, 128), dtype=np.float64), np.empty(length, dtype=np.uint8)
        self.check(self.lib.kvplane_decode(*self.args(s), start, length, values, tags))
        return values, tags

    def weighted(self, s, weights):
        weights = matrix(weights, np.float64, 6)
        if len(weights) != s.rows:
            raise ValueError("expected six weights for each historical row")
        out = np.empty((6, 128), dtype=np.float64)
        self.check(self.lib.kvplane_weighted(*self.args(s), weights, out))
        return out

    def layout(self, s):
        """Per-record actual field sizes and separately modeled 128-byte line unions.

        directory covers the outer directory once. Header includes its 4-byte prelude,
        the active radius selectors and the active deltas. Body includes the width
        directory and every point. A later body read can use retained scale/tag codes.
        Header and body line counts each include their shared boundary line when touched.
        """
        lengths = np.empty(((s.rows + 127) // 128, 5), dtype=np.uint32)
        self.check(self.lib.kvplane_layout(*self.args(s), lengths))
        logical, reserved, header, bits, desc = lengths.astype(np.int64).T
        file_start = line(s.directory.nbytes) if s.padded else s.directory.nbytes
        starts = file_start + s.directory[:-1].astype(np.int64)
        counts = np.minimum(128, s.rows - np.arange(len(starts), dtype=np.int64) * 128)
        body = logical - reserved
        header_lines = np.array(
            [
                covered((at, 4 + (n + 3) // 4), (at + 36, (n * b + 7) // 8))
                for at, n, b in zip(starts, counts, bits, strict=True)
            ],
            dtype=np.int64,
        )
        body_lines = line(starts + logical) - ((starts + reserved) // 128) * 128
        return PlaneLayout(
            logical,
            np.diff(s.directory.astype(np.int64)),
            reserved,
            header,
            header_lines,
            body,
            body_lines,
            bits,
            desc,
            s.directory.nbytes,
            line(s.directory.nbytes),
        )

    def decode_body(self, body, codes, tags):
        raw = np.frombuffer(body, dtype=np.uint8)
        codes, tags = np.ascontiguousarray(codes), np.ascontiguousarray(tags)
        if codes.dtype != np.uint16 or tags.dtype != np.uint8 or codes.ndim != 1 or tags.shape != codes.shape:
            raise ValueError("expected one scale code and radius selector per row")
        out = np.empty((len(codes), 128), dtype=np.float64)
        self.check(self.lib.kvplane_body(raw, len(raw), len(codes), codes, tags, out))
        return out

    def accumulate_body(self, body, codes, tags, weights, out):
        """Add a positioned body to the six retained sums in chronological scalar order."""
        raw = np.frombuffer(body, dtype=np.uint8)
        codes, tags = np.ascontiguousarray(codes), np.ascontiguousarray(tags)
        weights = matrix(weights, np.float64, 6)
        if (
            codes.dtype != np.uint16
            or tags.dtype != np.uint8
            or codes.shape != (len(weights),)
            or tags.shape != codes.shape
            or out.shape != (6, 128)
            or out.dtype != np.float64
            or not out.flags.c_contiguous
            or not out.flags.writeable
        ):
            raise ValueError("invalid staged weights, retained metadata or sum buffer")
        self.check(self.lib.kvplane_body_weighted(raw, len(raw), len(codes), codes, tags, weights, out))

    def record(self, s, layout, record, codes, tags):
        """Consume only the selected body with the supplied retained scale/tag arrays."""
        if not 0 <= record < len(layout.body) or len(codes) != s.rows or len(tags) != s.rows:
            raise ValueError("invalid record or retained metadata")
        start = int(s.directory[record] + layout.reserved_header[record])
        end = start + int(layout.body[record])
        window = slice(128 * record, min(128 * (record + 1), s.rows))
        return self.decode_body(s.data[start:end], codes[window], tags[window])

    def single(self, body, code, tag, parameters, descriptor):
        if not (0 <= code <= 33920 and 0 <= tag < 4 and 0 <= parameters < 4096 and 0 <= descriptor <= 254):
            raise ValueError("invalid individual row metadata")
        raw = np.frombuffer(body, dtype=np.uint8)
        out = np.empty(128, dtype=np.float64)
        self.check(self.lib.kvplane_row(raw, len(raw), code, tag, parameters, descriptor, out))
        return out
