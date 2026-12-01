"""Packed 66-byte short candidates and the two certified value fallbacks."""

from ctypes import CDLL, c_bool, c_int, c_size_t, c_void_p
from dataclasses import dataclass
from functools import cache
from hashlib import sha256
from itertools import combinations_with_replacement, permutations
from pathlib import Path
import sys

import numpy as np

from replay_kv_coded_value_scan import WIDTH, pack, quantize, unpack


BLOCK = 8
BLOCKS = WIDTH // BLOCK
SHORT_BYTES = 2 + 4 * BLOCKS
SCALE_MIN_EXPONENT = -160
SCALE_MAX_EXPONENT = 159
SCALE_WORDS = 128 * (SCALE_MAX_EXPONENT - SCALE_MIN_EXPONENT + 1)
SCALAR_GRID = np.array([
    0, 11814, 23723, 35821, 48205, 60974, 74230, 88078,
    102629, 117999, 134311, 151695, 170290, 191244, 211717, 234880,
    259917, 287029, 316432, 348360, 383070, 420837, 461963, 506776,
    555634, 608927, 667081, 730559, 799869, 875562, 958245, 1048576,
], dtype=np.int32)
GRID_SCALE = 1 << 20
FALLBACK_BYTES = (100, 132)
HADAMARD_SIGNS = np.array([
    1 - 2 * (sha256(b"K4d signed H128 " + bytes([i])).digest()[0] & 1)
    for i in range(WIDTH)
], dtype=np.int8)


@dataclass(frozen=True)
class ShortChoice:
    codec: str
    rms_factor: float
    peak_factor: float
    ratio: int = 0
    rotate: bool = False

    def __post_init__(self):
        if (self.codec not in ("scalar4", "e8_box", "e8_shell")
                or any(factor != 0 and not 2**-8 <= factor <= 2
                       for factor in (self.rms_factor, self.peak_factor))
                or self.rms_factor + self.peak_factor == 0
                or (self.ratio not in (3, 4, 5, 6) if self.codec == "e8_shell" else self.ratio != 0)):
            raise ValueError(f"invalid short-code choice {self}")


def scale_words(requested):
    """Nearest dyadic bucket (ties to even) with 8 significant bits."""
    if np.any((requested < 0) | ~np.isfinite(requested)):
        raise ValueError("short scales must be nonnegative and finite")
    fraction, exponent = np.frexp(requested)
    significand = np.rint(fraction * 256.).astype(np.int32)
    carried = significand == 256
    exponent = exponent - 1 + carried
    significand = np.where(carried, 128, significand)
    zero = requested == 0
    if np.any(~zero & ((exponent < SCALE_MIN_EXPONENT) | (exponent > SCALE_MAX_EXPONENT))):
        raise ValueError("positive scale must lie in the finite short-code range")
    return np.where(zero, 0, 1 + 128 * (exponent - SCALE_MIN_EXPONENT) + significand - 128).astype("<u2")


def scales_from_words(words):
    if np.any(words > SCALE_WORDS):
        raise ValueError("reserved short-scale word")
    code = words.astype(np.int32) - 1
    return np.where(words == 0, 0., np.ldexp(128 + code % 128, SCALE_MIN_EXPONENT + code // 128 - 7))


def hadamard(values, *, inverse=False):
    """Fixed signed 128-point Hadamard, with a dyadic forward/inverse pair."""
    work = np.array(values, dtype=np.float64, order="C", copy=True)
    if not inverse:
        work *= HADAMARD_SIGNS
    step = 1
    while step < WIDTH:
        blocks = work.reshape(len(work), WIDTH // (2 * step), 2 * step)
        left = blocks[:, :, :step].copy()
        right = blocks[:, :, step:]
        blocks[:, :, :step] += right
        right[:] = left - right
        step *= 2
    if inverse:
        work *= HADAMARD_SIGNS * (1. / 16.)
    else:
        work *= 1. / 8.
    return work


def row_features(values):
    peak = np.abs(values).max(axis=1)
    # Even norms of the smallest and largest finite BF16 rows have squares
    # in the normal binary64 range.
    rms = np.sqrt(np.einsum("ij,ij->i", values, values, optimize=False) / WIDTH)
    return rms, peak


@cache
def shell_tables():
    """Even E8 shells through squared norm 10, then two complete orbits at 12."""
    extra = {(4, 4, 4, 0, 0, 0, 0, 0), (3, 3, 3, 3, 3, 1, 1, 1)}
    orbits = []
    for coset in (0, 1):
        for levels in combinations_with_replacement(range(4), BLOCK):
            if not coset and sum(levels) % 2:
                continue
            magnitude = tuple(2 * x + coset for x in reversed(levels))
            squared = sum(x * x for x in magnitude)
            if squared <= 40 or magnitude in extra:
                orbits.append((squared, magnitude, coset, sum(levels) % 2))

    arrangements = np.full(2 << 16, -1, dtype=np.int32)
    points = []
    patterns = []
    offset = 0
    for squared, magnitude, coset, parity in sorted(orbits):
        patterns.append((*magnitude, squared // 4, parity))
        layouts = np.array(sorted(set(permutations(magnitude))), dtype=np.int8)
        for row in layouts:
            active = np.arange(7) if coset else np.flatnonzero(row)
            signs = (np.arange(1 << len(active))[:, None] >> np.arange(len(active))) & 1
            point = np.broadcast_to(row, (len(signs), BLOCK)).copy()
            point[:, active] *= (1 - 2 * signs).astype(np.int8)
            if coset:
                point[:, -1] *= (1 - 2 * ((signs.sum(axis=1) + parity) % 2)).astype(np.int8)
            key = (coset << 16) | sum(int(x // 2) << (2 * i) for i, x in enumerate(row))
            if arrangements[key] != -1:
                raise ArithmeticError("overlapping magnitude orbits")
            arrangements[key] = offset
            offset += len(point)
            points.append(point)
    table = np.concatenate(points)
    if (len(table) != 64_497 or np.any(table[0])
            or np.any(table.sum(axis=1) % 4)):
        raise ArithmeticError("malformed finite E8 table")
    return arrangements, np.array(patterns, dtype=np.int8), table


class ShortCodec:
    def __init__(self, library: Path):
        if sys.byteorder != "little":
            raise ValueError("the reference native kernels require a little-endian machine")
        self.native = CDLL(str(library))
        signatures = {
            "box_encode": (c_void_p, c_void_p, c_void_p, c_size_t),
            "shell_encode": (c_void_p, c_void_p, c_void_p, c_size_t, c_void_p, c_void_p,
                             c_int, c_void_p, c_int),
            "box_decode": (c_void_p, c_void_p, c_size_t),
            "shell_decode": (c_void_p, c_void_p, c_size_t, c_void_p, c_int, c_int),
        }
        for name, signature in signatures.items():
            fn = getattr(self.native, f"kv_e8_{name}")
            fn.argtypes, fn.restype = signature, c_bool
        self.native_transform = getattr(self.native, "kv_short_hadamard", None)
        if self.native_transform is not None:
            self.native_transform.argtypes = (c_void_p, c_void_p, c_void_p, c_size_t, c_bool)
            self.native_transform.restype = None

    def transform(self, values, *, inverse=False):
        values = np.ascontiguousarray(values, dtype=np.float64)
        if values.ndim != 2 or values.shape[1] != WIDTH:
            raise ValueError("the Hadamard transform requires token-major width-128 rows")
        if self.native_transform is None:
            return hadamard(values, inverse=inverse)
        output = np.empty_like(values)
        self.native_transform(values.ctypes.data, HADAMARD_SIGNS.ctypes.data, output.ctypes.data,
                              len(values), inverse)
        return output

    def encode(self, values, choice):
        prepared = self.transform(values) if choice.rotate else values
        return self.encode_prepared(prepared, choice)

    def encode_prepared(self, values, choice, features=None):
        """Encode from the selected transform coordinates, for calibration reuse."""
        values = np.ascontiguousarray(values, dtype=np.float64)
        if values.ndim != 2 or values.shape[1] != WIDTH:
            raise ValueError("the short codec requires token-major width-128 rows")
        rms, peak = row_features(values) if features is None else features
        scales = scale_words(np.maximum(choice.rms_factor * rms, choice.peak_factor * peak))
        stored = scales_from_words(scales)
        words = np.empty((len(values), SHORT_BYTES // 2), dtype="<u2")
        words[:, 0] = scales
        if choice.codec == "scalar4":
            scaled = np.divide(values, stored[:, None], out=np.zeros_like(values), where=stored[:, None] > 0)
            codes = np.clip(np.rint(scaled), -7, 7).astype(np.int8)
            words[:, 1:].view(np.uint8)[:] = pack(codes, 4)
        else:
            blocks = np.empty((len(values), BLOCKS), dtype="<u4")
            args = (values.ctypes.data, stored.ctypes.data, blocks.ctypes.data, len(values))
            if choice.codec == "e8_box":
                success = self.native.kv_e8_box_encode(*args)
            else:
                arrangement, patterns, table = shell_tables()
                success = self.native.kv_e8_shell_encode(
                    *args, arrangement.ctypes.data, patterns.ctypes.data, len(patterns),
                    table.ctypes.data, choice.ratio)
            if not success:
                raise ArithmeticError("failed to construct a finite E8 point")
            words[:, 1:] = blocks.view("<u2")
        return words.view(np.uint8)

    def decode(self, packed, choice):
        if packed.ndim != 2 or packed.shape[1] != SHORT_BYTES or packed.dtype != np.uint8:
            raise ValueError("expected packed 66-byte short rows")
        words = np.ascontiguousarray(packed).view("<u2")
        if choice.codec == "scalar4":
            scales = scales_from_words(words[:, 0])
            result = scales[:, None] * unpack(words[:, 1:].view(np.uint8), 4)
            return self.transform(result, inverse=True) if choice.rotate else result
        result = np.empty((len(words), WIDTH), dtype=np.float64)
        args = (words.ctypes.data, result.ctypes.data, len(words))
        if choice.codec == "e8_box":
            success = self.native.kv_e8_box_decode(*args)
        else:
            _, _, table = shell_tables()
            success = self.native.kv_e8_shell_decode(*args, table.ctypes.data, len(table), choice.ratio)
        if not success:
            raise ValueError("invalid short-code payload")
        return self.transform(result, inverse=True) if choice.rotate else result


def encode_fallback(values, size):
    if size == 132:
        codes, scales = quantize(values, np.abs(values).max(axis=1), 8)
        packed = np.empty((len(values), size), dtype=np.uint8)
        packed[:, :4] = scales.reshape(-1, 1).view(np.uint8)
        packed[:, 4:] = pack(codes, 8)
        return packed

    if size != 100:
        raise ValueError("unsupported fallback payload size")
    blocks = values.reshape(-1, 2, 64)
    magnitudes = np.abs(blocks)
    peaks = magnitudes.max(axis=2)
    bf16 = (peaks.astype(np.float32).view(np.uint32) >> 16).astype("<u2")
    midpoints = SCALAR_GRID[:-1] + SCALAR_GRID[1:]
    # The provisional quotient can tie against a rounded midpoint. Select
    # the exact left cell convention with dyadic products on the BF16 input.
    x = (2 * GRID_SCALE) * magnitudes
    y = peaks[:, :, None]
    provisional = np.searchsorted(midpoints, np.divide(
        x, y, out=np.zeros_like(magnitudes), where=y > 0), side="left")
    lower = y * midpoints[np.maximum(0, provisional - 1)]
    upper = y * midpoints[np.minimum(len(midpoints) - 1, provisional)]
    codes = provisional - ((provisional > 0) & (x <= lower)) + ((provisional < 31) & (x > upper))
    if (np.any((codes > 0) & (x <= y * midpoints[np.maximum(0, codes - 1)]))
            or np.any((codes < 31) & (x > y * midpoints[np.minimum(len(midpoints) - 1, codes)]))):
        raise ArithmeticError("cannot locate a BF16 magnitude in the finite scalar grid")
    codes = codes | (np.signbit(blocks) << 5)
    packed = np.empty((len(values), 100), dtype=np.uint8)
    packed[:, :4] = bf16.view(np.uint8)
    packed[:, 4:] = pack(codes.astype(np.int8).reshape(-1, WIDTH), 6)
    return packed


def decode_fallback(packed):
    if packed.ndim != 2 or packed.dtype != np.uint8 or packed.shape[1] not in FALLBACK_BYTES:
        raise ValueError("bad fallback payload")
    size = packed.shape[1]
    if size == 132:
        scales = np.ascontiguousarray(packed[:, :4]).view("<f4")
        return scales.astype(np.float64) * unpack(packed[:, 4:], 8)
    words = np.ascontiguousarray(packed[:, :4]).view("<u2")
    peaks = (words.astype(np.uint32) << 16).view(np.float32).astype(np.float64)
    codes = unpack(packed[:, 4:], 6).astype(np.int16).reshape(-1, 2, 64) & 63
    grid = np.ldexp(SCALAR_GRID[codes & 31].astype(np.float64), -20)
    grid *= np.where(codes & 32, -1., 1.)
    return (peaks[:, :, None] * grid).reshape(-1, WIDTH)
