"""Construct K10/V6 tile seals with ordinary round-to-nearest binary32 arithmetic."""

from dataclasses import dataclass

import numpy as np


F = np.float32
ROWS = WIDTH = 128
PAGE = 32
PAGES = ROWS // PAGE
NORM_MARGIN = F(2.**-15)
ADD_MARGIN = F(1. + 2.**-22)
GRAM_MARGIN = F(2.**-16)
POWERS = {"gram_two": 2, "gram_three": 3, "gram_four_fast": 4}
MODES = ("frobenius", "gram_rows", "gram_min", *POWERS)


def widen(words):
    return (words.astype(np.uint32) << 16).view(F)


def bf16_round(x):
    bits = x.view(np.uint32)
    words = ((bits + np.uint32(0x7FFF) + ((bits >> 16) & 1)) >> 16).astype(np.uint16)
    return widen(words)


def bf16_words(x):
    return (x.view(np.uint32) >> 16).astype(np.uint16)


def admit(x):
    magnitude = np.abs(x)
    if not np.all(magnitude <= F(2.**16)):
        raise ValueError("KV operands exceed the finite magnitude limit")
    small = magnitude[(magnitude < F(2.**-48)) & (magnitude != 0.)] * F(2.**55)
    if np.any(small != np.rint(small)):
        raise ValueError("KV operands are outside the BF16 lattice")


def codec(x, bits):
    """Pick BF16 words and integer codes. Geometry covers the exact represented proxy."""
    half = 1 << (bits - 1)
    low, high = x.min(1), x.max(1)
    mu = bf16_round((low + high)*F(.5) + (high - low)*F(.5/(2*half - 1)))
    slope = bf16_round(np.maximum((mu - low)*F(1./half), (high - mu)*F(1./(half - 1))))
    mu, slope = (np.rint(x * F(2.**34))*F(2.**-34) for x in (mu, slope))
    if np.any(np.abs(mu) > F(2.**16)) or np.any(slope > min(F(2.**16), F(2.**17 / half))):
        raise ValueError("affine header exceeds the proved magnitude limit")
    shifted = x - mu[:, None, :]
    code = np.clip(np.rint(shifted / np.where(slope, slope, F(1.))[:, None, :]),
                   -half, half - 1).astype(np.int16)
    product = slope[:, None, :] * code
    proxy = mu[:, None, :] + product
    return mu, slope, code, proxy, shifted, shifted - product


def squared_norm(x):
    return np.sum(x*x, axis=-1)


def upper_norm(squared):
    return np.sqrt(squared) * (F(1.) + NORM_MARGIN)


def lower_norm(squared):
    return np.sqrt(squared) * (F(1.) - NORM_MARGIN)


def pages(x):
    return x.reshape(-1, PAGE, WIDTH)


def gram_power_bound(gram, count):
    """Enclose the FP32 Gram norm by powering in the wider exponent range."""
    g = gram.astype(np.float64)
    radii = []
    for _ in range(count - 1):
        radii.append(2.**-46 * squared_norm(g).sum(1))
        g = g @ g.transpose(0, 2, 1)
    power = np.sqrt(squared_norm(g).sum(1) + 2.**-990)
    for radius in reversed(radii):
        power = np.sqrt(power + radius)
    return power.astype(F)


def geometry(x, mode):
    """Enclose maximum row and operator norms of 32×128 binary32 matrices."""
    row_sq = squared_norm(x)
    row = upper_norm(row_sq.max(1))
    frobenius_sq = row_sq.sum(1)
    frobenius = upper_norm(frobenius_sq)
    if mode == "frobenius":
        return row, frobenius

    gram = x @ x.transpose(0, 2, 1)
    abs_gram = np.abs(gram)
    # Bound the rounded (possibly asymmetric) Gram using both axes.
    rows = abs_gram.sum(2).max(1)
    cols = abs_gram.sum(1).max(1)
    norm = np.maximum(rows, cols)
    if mode == "gram_min":
        gram_frobenius = np.sqrt(squared_norm(gram).sum(1) + F(2.**-120))
        norm = np.minimum(norm, gram_frobenius)
    if mode in POWERS:
        norm = np.minimum(norm, gram_power_bound(gram, POWERS[mode]))
    # The radius bounds the Gram error in operator norm. The final factor
    # of upper_norm also covers the short sums and the final positive add.
    operator = upper_norm(norm + GRAM_MARGIN * frobenius_sq)
    return row, np.minimum(frobenius, operator)


def residual_geometry(shifted, residual, mode):
    row, operator = geometry(pages(residual), mode)
    shifted_row = upper_norm(squared_norm(pages(shifted)).max(1))
    error = (shifted_row + row) * F(2.**-22)
    return (row + error) * ADD_MARGIN, (operator + F(8.)*error) * ADD_MARGIN


@dataclass(frozen=True)
class TileSeals:
    km: np.ndarray
    ks: np.ndarray
    vm: np.ndarray
    vs: np.ndarray
    key_high: np.ndarray
    shared: np.ndarray
    metadata: np.ndarray
    value_lower: np.ndarray
    value_upper: np.ndarray
    value_affine_upper: np.ndarray


def merge_scales(seals, lower=0., upper=0.):
    """Merge value endpoints with bounds covering the rest of the same group."""
    if not 0. <= lower <= upper <= 2.**22:
        raise ValueError("previous value endpoints outside the proved domain")
    rounded_lower, rounded_upper = F(lower), F(upper)
    if float(rounded_lower) > lower:
        rounded_lower = np.nextafter(rounded_lower, F(-np.inf))
    if float(rounded_upper) < upper:
        rounded_upper = np.nextafter(rounded_upper, F(np.inf))
    value_lower = max(float(rounded_lower), float(seals.value_lower.max()))
    value_upper = max(float(rounded_upper), float(seals.value_upper.max()))
    if (not 0. <= value_lower <= value_upper <= 2.**22
            or (value_upper and value_lower < 2.**-34)
            or np.any(seals.value_affine_upper > 128*value_upper)):
        raise ValueError("new value endpoints outside the proved domain")
    tolerance = np.nextafter(F(value_lower/20.), F(np.inf)) if value_upper else F(0.)
    return value_upper, value_lower, float(tolerance)


def check_shape(k, v):
    if (k.dtype != np.uint16 or v.dtype != np.uint16 or k.shape != v.shape
            or k.ndim != 3 or not 1 <= len(k) <= 512 or k.shape[1:] != (ROWS, WIDTH)):
        raise ValueError("expected matching whole tiles of BF16 words")


def seal_tiles(k, v, mode="gram_four_fast"):
    """Seal one or more whole tiles. Inputs have shape (tiles, 128, 128)."""
    check_shape(k, v)
    if mode not in MODES:
        raise ValueError("unknown operator geometry")
    k, v = widen(k), widen(v)
    admit(k)
    admit(v)
    km, ks, kc, kp, k_shifted, k_residual = codec(k, 10)
    vm, vs, vc, vp, v_shifted, v_residual = codec(v, 6)
    key_high = (kc // 4).astype(np.int8)
    shared = (vc * 4 + (kc & 3)).astype(np.int8)

    kp_row = upper_norm(squared_norm(pages(kp)).max(1))
    vp_row = upper_norm(squared_norm(pages(vp)).max(1))
    mu_row = upper_norm(squared_norm(km))
    k_row = upper_norm(squared_norm(pages(k)).max(1))
    v_row, v_op = geometry(pages(v), mode)
    kr_row, kr_op = residual_geometry(k_shifted, k_residual, mode)
    vr_row, vr_op = residual_geometry(v_shifted, v_residual, mode)
    kc_row, kc_op = geometry(pages(kc.astype(F)), mode)
    kp_upper = np.maximum(kp_row * ADD_MARGIN, np.repeat(mu_row, PAGES))
    # Every operator is also bounded by sqrt(32) times the maximum row norm.
    metadata = np.stack((kp_upper, k_row, v_row, np.minimum(v_op, F(8.)*v_row),
                         kr_row, np.minimum(kr_op, F(8.)*kr_row),
                         vr_row, np.minimum(vr_op, F(8.)*vr_row),
                         kc_row, np.minimum(kc_op, F(8.)*kc_row)))
    if not np.all(metadata <= F(2.**26)):
        raise ValueError("geometry exceeds the proved magnitude limit")

    value_lower = lower_norm(squared_norm(v).max(1))
    value_upper = np.maximum(v_row, vp_row * ADD_MARGIN).reshape(-1, PAGES).max(1)
    value_affine = (upper_norm(squared_norm(vm)) + F(32.)*upper_norm(squared_norm(vs))) * ADD_MARGIN
    return TileSeals(*(bf16_words(x) for x in (km, ks, vm, vs)), key_high, shared,
                     metadata, value_lower, value_upper, value_affine)
