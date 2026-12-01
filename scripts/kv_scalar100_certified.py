"""100-byte BF16 value rows using the proved 190244 scalar grid."""

from fractions import Fraction

import numpy as np

from kv_cert_intervals import down, norm_bounds, up
from replay_kv_coded_value_scan import pack, unpack
from replay_kv_decoder_headroom import expand_bf16


WIDTH = 128
BLOCK = 64
SIZE = 100
DENOMINATOR = 1 << 20
EPSILON = Fraction(44671, 1_000_000)
GRID = np.array([
    0, 11814, 23723, 35821, 48205, 60974, 74230, 88078,
    102629, 117999, 134311, 151695, 170290, 190244, 211717, 234880,
    259917, 287029, 316432, 348360, 383070, 420837, 461963, 506776,
    555634, 608927, 667081, 730559, 799869, 875562, 958245, 1048576,
], dtype=np.int32)
GRID.setflags(write=False)
MIDPOINTS = GRID[:-1] + GRID[1:]
GAPS = np.diff(GRID)
CELL_WIDTH = np.maximum(np.r_[0, GAPS], np.r_[GAPS, 0])


def midpoint_squares(levels):
    """Exact squared normalized errors at the 31 adjacent-level midpoints."""
    levels = list(map(int, levels))
    if (len(levels) != 32 or levels[0] != 0 or levels[-1] != DENOMINATOR
            or any(a >= b for a, b in zip(levels, levels[1:]))):
        raise ValueError("a signed five-magnitude-bit grid needs 32 strictly increasing levels")
    return [Fraction(63 * (b - a)**2, 63 * (a + b)**2 + 4 * DENOMINATOR**2)
            for a, b in zip(levels, levels[1:])]


def encode(words):
    """Pack each block's BF16 peak and signed nearest level, sending ties left."""
    words = np.asarray(words)
    if (words.ndim != 2 or words.shape[1] != WIDTH or words.dtype != np.uint16
            or np.any((words & 0x7f80) == 0x7f80)):
        raise ValueError("expected a width-128 matrix of finite BF16 words")
    blocks = words.reshape(-1, 2, BLOCK)
    magnitude = blocks & 0x7fff
    peak_words = magnitude.max(axis=2).astype("<u2")
    peaks = expand_bf16(peak_words)[..., None]
    target = (2 * DENOMINATOR) * expand_bf16(magnitude)
    tentative = np.searchsorted(MIDPOINTS, np.divide(
        target, peaks, out=np.zeros_like(target), where=peaks > 0), side="left")
    # The midpoint products of an 8-bit BF16 significand and a <=21-bit
    # integer are exact. Check the division's proposal in the original units.
    left = peaks * MIDPOINTS[np.maximum(0, tentative - 1)]
    right = peaks * MIDPOINTS[np.minimum(len(MIDPOINTS) - 1, tentative)]
    code = tentative - ((tentative > 0) & (target <= left)) + ((tentative < 31) & (target > right))
    if (np.any((code > 0) & (target <= peaks * MIDPOINTS[np.maximum(0, code - 1)]))
            or np.any((code < 31) & (target > peaks * MIDPOINTS[np.minimum(30, code)]))):
        raise ArithmeticError("failed to locate the exact midpoint cell")
    signed = (code | ((blocks >> 15) << 5)).astype(np.int8).reshape(-1, WIDTH)
    payload = np.empty((len(words), SIZE), dtype=np.uint8)
    payload[:, :4] = peak_words.view(np.uint8)
    payload[:, 4:] = pack(signed, 6)
    return payload


def decode(payload):
    """Return represented rows, serving radii and upper norms from the bytes."""
    payload = np.asarray(payload)
    if payload.ndim != 2 or payload.shape[1] != SIZE or payload.dtype != np.uint8:
        raise ValueError("expected packed 100-byte scalar rows")
    words = np.ascontiguousarray(payload[:, :4]).view("<u2")
    if np.any(words >= 0x7f80):
        raise ValueError("a stored peak must denote a finite nonnegative BF16 value")
    peak = expand_bf16(words)[..., None]
    signed = unpack(payload[:, 4:], 6).reshape(-1, 2, BLOCK)
    code = signed & 31
    represented = np.ldexp(peak * GRID[code], -20) * np.where(signed < 0, -1., 1.)
    represented = represented.reshape(-1, WIDTH)
    norms = norm_bounds(represented)[1]
    at = np.argmax(code, axis=2)[..., None]
    if np.any((peak != 0) & (np.take_along_axis(code, at, axis=2) != 31)):
        raise ValueError("a nonzero block lacks its exact peak code")
    half_gap = CELL_WIDTH[code]
    # At least one top-level coordinate is the true peak. All top-level
    # coordinates have the same half-gap, so any one term can be removed.
    np.put_along_axis(half_gap, at, 0, axis=2)
    cell = np.ldexp(peak * half_gap, -21).reshape(-1, WIDTH)
    relative = up(float(EPSILON))
    factor = up(relative / down(1. - relative))
    radius = np.minimum(norm_bounds(cell)[1], np.where(norms == 0., 0., up(factor * norms)))
    return represented, radius, norms
