"""Encode and independently decode fixed-width 79-byte lattice rows with a shared native index.

Build (Clang C++17 and 64-bit GMP; add GMP include/library paths as needed):

    c++ -O3 -std=c++17 -ffp-contract=off -fPIC -shared \
        scripts/kv_lattice_native.cpp scripts/kv_selective_lattice_points.cpp \
        -lgmpxx -lgmp -o /tmp/kv_lattice_native.so
"""

import ctypes
from pathlib import Path

import numpy as np


def matrix(array, dtype, columns):
    array = np.asarray(array)
    if array.ndim != 2 or array.shape[1] != columns or array.dtype != dtype:
        raise ValueError(f"expected an (n, {columns}) array of {np.dtype(dtype)}")
    return np.ascontiguousarray(array)


class NativeLatticeCodec:
    """The native index is immutable and shared by all instances using the same library."""

    def __init__(self, path):
        self.lib = ctypes.CDLL(str(Path(path).resolve()))
        for name in ("error", "compiler", "gmp"):
            function = getattr(self.lib, "kv79_" + name)
            function.argtypes = []
            function.restype = ctypes.c_char_p
        self.lib.kv79_stride.argtypes = []
        self.lib.kv79_stride.restype = ctypes.c_int
        self.stride = self.lib.kv79_stride()
        self.compiler = self.lib.kv79_compiler().decode()
        self.gmp = self.lib.kv79_gmp().decode()

        def ptr(dtype, ndim=2):
            return np.ctypeslib.ndpointer(dtype=dtype, ndim=ndim, flags="C_CONTIGUOUS")

        n = ctypes.c_size_t
        reference_n = ctypes.POINTER(n)
        payload, words, values = ptr(np.uint8), ptr(np.uint16), ptr(np.float64)
        for name, signature in (
            ("prepare", [reference_n, ptr(np.uint8, 1)]),
            ("pack", [words, n, payload, reference_n]),
            ("decode", [payload, n, values]),
            ("rerank", [payload, n, payload]),
            ("weighted_lattice", [payload, n, values, values]),
            ("weighted_bf16", [words, n, values, values]),
            ("weighted_decoded", [values, n, values, values]),
        ):
            function = getattr(self.lib, "kv79_" + name)
            function.argtypes = signature
            function.restype = ctypes.c_int

        footprint = n()
        cardinality = np.empty(77, dtype=np.uint8)
        self.check(self.lib.kv79_prepare(ctypes.byref(footprint), cardinality))
        self.table_bytes = footprint.value
        self.cardinality = int.from_bytes(cardinality.tobytes(), "little")

    def check(self, status):
        if status:
            raise ValueError(self.lib.kv79_error().decode())

    def pack_with_stats(self, words):
        words = matrix(words, np.uint16, 128)
        packed = np.empty((len(words), 79), dtype=np.uint8)
        wide = ctypes.c_size_t()
        self.check(self.lib.kv79_pack(words, len(words), packed, ctypes.byref(wide)))
        return packed, wide.value

    def pack(self, words):
        return self.pack_with_stats(words)[0]

    def decode(self, packed):
        packed = matrix(packed, np.uint8, 79)
        out = np.empty((len(packed), 128), dtype=np.float64)
        self.decode_into(packed, out)
        return out

    def decode_into(self, packed, out):
        """Decode a contiguous payload slice (including a single row) into reusable storage."""
        packed = matrix(packed, np.uint8, 79)
        if (not isinstance(out, np.ndarray) or out.dtype != np.float64
                or out.shape != (len(packed), 128) or not out.flags.c_contiguous or not out.flags.writeable):
            raise ValueError("destination must be writable contiguous float64 of shape (n, 128)")
        self.check(self.lib.kv79_decode(packed, len(packed), out))

    def rerank(self, packed):
        """Unrank and rank the stored integer point, retaining the two scale bytes."""
        packed = matrix(packed, np.uint8, 79)
        out = np.empty_like(packed)
        self.check(self.lib.kv79_rerank(packed, len(packed), out))
        return out

    def weighted(self, source, rows, weights):
        """A staged six-head V reduction with supplied binary64 weights in (row,head) order."""
        dtype, columns = {"lattice": (np.uint8, 79), "bf16": (np.uint16, 128),
                          "decoded": (np.float64, 128)}[source]
        rows = matrix(rows, dtype, columns)
        weights = matrix(weights, np.float64, 6)
        if len(rows) != len(weights):
            raise ValueError("each value row needs six head weights")
        out = np.empty((6, 128), dtype=np.float64)
        function = getattr(self.lib, "kv79_weighted_" + source)
        self.check(function(rows, len(rows), weights, out))
        return out
