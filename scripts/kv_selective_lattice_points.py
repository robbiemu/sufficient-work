"""Recover precisely the coordinates that ranking and unranking a 79-byte row would return."""

import ctypes
from functools import cache
from hashlib import sha256
from time import process_time

import numpy as np

from kv_lattice_finite import MAX_SHELL, bf16_units, scale_code


@cache
def library(path):
    if path is None:
        raise ValueError("a compiled lattice points library is required for the larger replay")
    lib = ctypes.CDLL(str(path.resolve()))
    lib.represented_points.restype = None
    def pointer(dtype, ndim):
        return np.ctypeslib.ndpointer(dtype, ndim=ndim, flags="C_CONTIGUOUS")
    lib.represented_points.argtypes = [pointer(np.uint16, 2), pointer(np.uint16, 1), ctypes.c_size_t,
                                       pointer(np.int16, 2), pointer(np.uint8, 1)]
    return lib


def exact_codes(words, lo, hi):
    """A monotone scale bin shared by both rigorous norm endpoints contains the exact norm."""
    def codes(endpoint):
        fraction, exponent = np.frexp(endpoint)
        octave = exponent - 1 + 133
        mantissa = np.floor(256 * fraction).astype(np.int32)
        return np.where(endpoint == 0., 0, 1 + 128 * octave + mantissa - 128)
    lower, upper = codes(lo), codes(hi)
    ambiguous = np.flatnonzero(lower != upper)
    for i in ambiguous:
        lower[i] = scale_code(sum(bf16_units(x)**2 for x in words[i]))
    if np.any((lower < 0) | (lower > 265 * 128)):
        raise ArithmeticError("invalid BF16 scale from its norm enclosure")
    return lower.astype(np.uint16), len(ambiguous)


def represented_rows(words, lo, hi, path, make_index, name):
    start = process_time()
    words = np.ascontiguousarray(words)
    if words.dtype != np.uint16 or words.shape != (len(lo), 128) or len(hi) != len(lo):
        raise ValueError("expected finite width-128 BF16 rows and corresponding norm endpoints")
    codes, ambiguous = exact_codes(words, lo, hi)
    points = np.zeros_like(words, dtype=np.int16)
    fallback = np.zeros(len(words), dtype=np.uint8)
    library(path).represented_points(words, codes, len(words), points, fallback)
    # A Leech block has at most |p| < sqrt(2*3019), well inside int16 in
    # quarter units. Check each integer block shell and total before synthesis.
    energy = points.astype(np.int32) ** 2
    shells = np.add.reduceat(energy, np.arange(0, 128, 24), axis=1)
    fast = fallback == 0
    if np.any(shells[fast] % 32) or np.any(shells[fast].sum(axis=1) > 32 * MAX_SHELL):
        raise ArithmeticError("closest point is outside the represented shell")
    octave, fraction = np.divmod(codes.astype(np.int32) - 1, 128)
    coefficients = (111 * (128 + fraction))[:, None] * points
    decoded = np.ldexp(coefficients.astype(np.float64), octave[:, None] - 155)
    # Outside the safe integer range for the native path, use the exact
    # arbitrary-integer reference including its complete pack and decode.
    for i in np.flatnonzero(fallback):
        codec = make_index()
        packed = codec.encode(words[i].tolist())
        if int.from_bytes(packed[:2], "little") != codes[i]:
            raise ArithmeticError("scale disagreement in exact fallback")
        decoded[i] = codec.decode(packed)
    done = process_time()
    # Two unique, identity-seeded rows per stream also traverse the rank bijection.
    seed = sha256(name.encode()).digest()
    a = int.from_bytes(seed[:8], "little") % len(words)
    b = (a + 1 + int.from_bytes(seed[8:16], "little") % max(1, len(words) - 1)) % len(words)
    checks = {}
    for i in sorted({a, b}):
        codec = make_index()
        packed = codec.encode(words[i].tolist())
        if int.from_bytes(packed[:2], "little") != codes[i] or not np.array_equal(codec.decode(packed), decoded[i]):
            raise ArithmeticError(f"{name}: native representation differs from actual bytes at row {i}")
        checks[str(i)] = sha256(packed).hexdigest()
    return decoded, codes, {
        "mode": "exact_points", "rows": len(words), "point_reconstruction_cpu_s": done - start,
        "ambiguous_scale_checks": ambiguous, "full_integer_fallback_rows": int(fallback.sum()),
        "packed_spot_checks": checks,
    }
