"""Single-entry native six-head arena reader and checked dense scale/tag scan for matched timings."""

import ctypes

import numpy as np
from kv_lattice_native import matrix


class ArenaNative:
    def __init__(self, codec):
        self.codec = codec
        self.lib = codec.lib

        def ptr(dtype, ndim=1):
            return np.ctypeslib.ndpointer(dtype=dtype, ndim=ndim, flags="C_CONTIGUOUS")

        n = ctypes.c_size_t
        byte = ptr(np.uint8)
        codes = ptr(np.uint16)
        f64 = ptr(np.float64, 2)
        self.lib.kvarena_sidecar.argtypes = [byte, n, byte, n, ctypes.c_int, n, codes, byte]
        self.lib.kvarena_sidecar.restype = ctypes.c_int
        self.lib.kvarena_weighted.argtypes = [ptr(np.uint32), byte, n, n, codes, byte, f64, f64]
        self.lib.kvarena_weighted.restype = ctypes.c_int

    def sidecar(self, raw, packed, start, n):
        src = np.frombuffer(raw, dtype=np.uint8)
        tag_bytes = np.frombuffer(packed, dtype=np.uint8)
        if not 0 <= start < 4 or n < 0:
            raise ValueError("invalid tag window")
        codes = np.empty(n, dtype=np.uint16)
        tags = np.empty(n, dtype=np.uint8)
        if self.lib.kvarena_sidecar(src, len(src), tag_bytes, len(tag_bytes), start, n, codes, tags):
            raise ValueError("invalid dense sidecar extent or scale code")
        return codes, tags

    def weighted(self, stream, weights, retained):
        c, t = retained
        weights = matrix(weights, np.float64, 6)
        if (
            len(weights) != stream.rows
            or c.shape != (stream.rows,)
            or t.shape != c.shape
            or c.dtype != np.uint16
            or t.dtype != np.uint8
        ):
            raise ValueError("invalid retained arena fields")
        out = np.empty((6, 128), dtype=np.float64)
        if self.lib.kvarena_weighted(
            stream.bdir, stream.bodies, len(stream.bodies), stream.rows, c, t, weights, out
        ):
            error = self.codec.lib.kvplane_error().decode()
            raise ValueError(error or "invalid arena body directory")
        return out
