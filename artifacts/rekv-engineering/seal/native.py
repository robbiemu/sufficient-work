"""Load the optional native four-power seal implementation."""

from ctypes import CDLL, c_int, c_size_t
from pathlib import Path

import numpy as np

from seal import ROWS, WIDTH, PAGES, TileSeals, check_shape


class NativeSealer:
    def __init__(self, library, *, slope=False):
        self._library = CDLL(str(Path(library).resolve()))
        self._seal = self._library.rekv_seal_tiles_slope if slope else self._library.rekv_seal_tiles
        self._geometry_fields = 12 if slope else 10
        self._seal.argtypes = [c_size_t, *(
            np.ctypeslib.ndpointer(dtype=dtype, flags=("C_CONTIGUOUS", "ALIGNED"))
            for dtype in (np.uint16, np.uint16, np.uint16, np.int8, np.float32, np.float32)
        )]
        self._seal.restype = c_int

    def __call__(self, k, v):
        check_shape(k, v)
        count = len(k)
        headers = np.empty((4, count, WIDTH), dtype=np.uint16)
        packed = np.empty((2, count, ROWS, WIDTH), dtype=np.int8)
        metadata = np.empty((self._geometry_fields, count*PAGES), dtype=np.float32)
        scales = np.empty((3, count), dtype=np.float32)
        result = self._seal(count, np.require(k, requirements=("C", "A")),
                            np.require(v, requirements=("C", "A")),
                            headers, packed, metadata, scales)
        if result == -2:
            raise MemoryError("native seal could not allocate its workspace")
        if result:
            reason = {-1: "unsupported tile count or floating-point rounding mode",
                      -3: "BF16 KV input outside the finite magnitude or lattice limits",
                      -4: "affine header outside its admitted domain",
                      -5: "geometry outside its admitted range"}.get(result, "unknown failure")
            raise ValueError(f"native seal rejected the input: {reason}")
        return TileSeals(*headers, *packed, metadata, *scales)
