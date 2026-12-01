"""Reference E8 append-side search and scale refit using the existing payload."""

from ctypes import c_bool, c_int, c_size_t, c_void_p
from dataclasses import replace
from time import perf_counter

import numpy as np

from kv_e8_short import (
    BLOCKS, SCALE_MAX_EXPONENT, SCALE_MIN_EXPONENT, SHORT_BYTES, WIDTH,
    ShortCodec, row_features, scale_words, scales_from_words, shell_tables,
)


class NeighborhoodCodec(ShortCodec):
    def __init__(self, library):
        super().__init__(library)
        arrangement, _, table = shell_tables()
        start = perf_counter()
        self.neighbors = np.zeros((len(table), 240), dtype=np.uint16)
        self.neighbor_counts = np.empty(len(table), dtype=np.uint8)
        build = self.native.kv_e8_shell_neighbors
        build.argtypes = (c_void_p, c_void_p, c_int, c_void_p, c_void_p)
        build.restype = c_bool
        if not build(arrangement.ctypes.data, table.ctypes.data, len(table),
                     self.neighbors.ctypes.data, self.neighbor_counts.ctypes.data):
            raise ArithmeticError("E8 neighbor does not match its finite table entry")
        self.setup_seconds = perf_counter() - start
        self.search = self.native.kv_e8_neighborhood_encode
        self.search.argtypes = (c_void_p, c_void_p, c_void_p, c_size_t, c_void_p,
                                c_void_p, c_int, c_void_p, c_int, c_void_p, c_void_p)
        self.search.restype = c_bool

    def encode_neighborhood(self, prepared, choice, features=None):
        """Try the greedy coarse point and three of its in-shell root neighbors."""
        if choice.codec != "e8_shell":
            raise ValueError("the shortlist uses the finite E8 shell")
        prepared = np.ascontiguousarray(prepared, dtype=np.float64)
        if prepared.ndim != 2 or prepared.shape[1] != WIDTH:
            raise ValueError("expected token-major width-128 rows")
        rms, peak = row_features(prepared) if features is None else features
        words = np.empty((len(prepared), SHORT_BYTES // 2), dtype="<u2")
        words[:, 0] = scale_words(np.maximum(choice.rms_factor * rms, choice.peak_factor * peak))
        stored = scales_from_words(words[:, 0])
        blocks = np.empty((len(prepared), BLOCKS), dtype="<u4")
        arrangement, patterns, table = shell_tables()
        if not self.search(prepared.ctypes.data, stored.ctypes.data, blocks.ctypes.data,
                           len(prepared), arrangement.ctypes.data, patterns.ctypes.data,
                           len(patterns), table.ctypes.data, choice.ratio,
                           self.neighbors.ctypes.data, self.neighbor_counts.ctypes.data):
            raise ArithmeticError("failed to encode an E8 neighbor")
        words[:, 1:] = blocks.view("<u2")
        return words.view(np.uint8)


def refit_scale(codec, prepared, payload, choice):
    """Try a rounded binary64 least-squares scale with the code fixed."""
    words = payload.view("<u2")
    old_scale = scales_from_words(words[:, 0])
    decoded = codec.decode(payload, replace(choice, rotate=False))
    numerator = np.einsum("ij,ij->i", prepared, decoded, optimize=False)
    denominator = np.einsum("ij,ij->i", decoded, decoded, optimize=False)
    factor = np.divide(numerator, denominator, out=np.ones_like(numerator), where=denominator > 0)
    optimum = old_scale * factor
    # When the optimum is at zero the all-zero representation is available.
    # In the first positive bucket compare zero and the minimum positive word.
    bounded = np.clip(optimum, 2.**SCALE_MIN_EXPONENT, np.ldexp(255., SCALE_MAX_EXPONENT - 7))
    trial = payload.copy()
    trial_words = trial.view("<u2")
    trial_words[:, 0] = scale_words(bounded)
    trial_words[optimum <= 2.**(SCALE_MIN_EXPONENT - 1), 0] = 0
    new = codec.decode(trial, replace(choice, rotate=False))
    initial_error = np.einsum("ij,ij->i", prepared - decoded, prepared - decoded, optimize=False)
    trial_error = np.einsum("ij,ij->i", prepared - new, prepared - new, optimize=False)
    keep = trial_error < initial_error
    trial[~keep] = payload[~keep]
    return trial
