"""Directed regional transport from an already scored immutable cache region."""

from dataclasses import dataclass
from math import sqrt

import numpy as np

from kv_cert_intervals import (
    _inverse_sqrt_bounds,
    distance_upper,
    down,
    exp_bounds,
    norm_bounds,
    positive_sum_bounds,
    scores,
    up,
)
from kv_region_tree import round_bf16
from replay_kv_decoder_certificates import f32_endpoint


@dataclass
class Geometry:
    centers: np.ndarray
    radius: np.ndarray
    block_radii: np.ndarray


@dataclass
class Snapshot:
    maximum: np.ndarray
    mean_lo: np.ndarray
    mean_hi: np.ndarray


def geometry(blocks, block_dim=32):
    """Existing BF16 center/FP32 ball, plus one FP32 radius per coordinate block."""
    center = round_bf16(blocks.mean(axis=1))
    radius = f32_endpoint(distance_upper(blocks, center[:, None, :]).max(axis=1), upper=True)
    n, width, d = blocks.shape
    block_points = blocks.reshape(n, width, d // block_dim, block_dim)
    block_center = center.reshape(n, 1, d // block_dim, block_dim)
    sub_radius = distance_upper(block_points, block_center).max(axis=1)
    return Geometry(center, radius, f32_endpoint(sub_radius, upper=True))


def positive_scale(query, previous):
    """Choose a nonnegative dyadic multiple from 0 to 2 in steps of 1/64."""
    dot = (query * previous).sum(axis=1)
    denominator = np.square(previous).sum(axis=1)
    ratio = np.divide(dot, denominator, out=np.zeros_like(dot), where=denominator > 0.)
    return np.rint(64. * np.clip(ratio, 0., 2.)) / 64.


def residual(query, previous, alpha):
    """Error-free sum of stored BF16 query and -alpha times stored BF16 old query."""
    # alpha has at most 8 significant bits, so this BF16 product is exact.
    minus = -alpha[:, None] * previous
    delta = query + minus
    virtual = delta - query
    error = (query - (delta - virtual)) + (minus - virtual)
    return delta, error


def residual_interval(delta, error, geo, blocks=False):
    """Enclose the min and max of a residual score on every node."""
    center_lo, center_hi = scores(delta, geo.centers)
    if np.any(error):
        err_lo, err_hi = scores(error, geo.centers)
        center_lo, center_hi = down(center_lo + err_lo), up(center_hi + err_hi)
        magnitude = up(np.abs(delta) + np.abs(error))
    else:
        magnitude = np.abs(delta)
    scale = _inverse_sqrt_bounds(delta.shape[1])[1]
    radius = up(norm_bounds(magnitude)[1][:, None] * geo.radius)
    if blocks:
        groups = geo.block_radii.shape[1]
        sub_norm = norm_bounds(magnitude.reshape(len(delta), groups, -1))[1]
        parts = up(sub_norm[:, None, :] * geo.block_radii[None, :, :])
        radius = np.minimum(radius, positive_sum_bounds(parts)[1])
    radius = up(radius * scale)
    return down(center_lo - radius), up(center_hi + radius)


def transport(snapshot, remainder, alpha):
    """Bound max and log mean exp after q = alpha*old_q + residual."""
    res_lo, res_hi = remainder
    a = alpha[:, None]
    max_hi = up(up(a * snapshot.maximum) + res_hi)
    # For t >= 1, Jensen lower bounds the log mean at t by t L(1),
    # while x_i^t <= x_i max(x)^(t-1) upper bounds it by L(1)+(t-1)M.
    # Both inequalities reverse when 0 <= t <= 1.
    jensen_lo, jensen_hi = down(a * snapshot.mean_lo), up(a * snapshot.mean_hi)
    f = a - 1.  # exactly represented on the alpha grid
    max_lo = down(snapshot.mean_lo + down(f * snapshot.maximum))
    max_hi_mass = up(snapshot.mean_hi + up(f * snapshot.maximum))
    mass_lo = np.where(a >= 1., jensen_lo, max_lo)
    mass_hi = np.where(a <= 1., jensen_hi, max_hi_mass)
    # At alpha=0, Jensen upper and lower both have exact value 0.
    mass_lo = np.where(a == 0., 0., mass_lo)
    return Snapshot(max_hi, down(mass_lo + res_lo), up(mass_hi + res_hi))


def mass_snapshot(lo, hi, weights_lo, weights_hi, pivot):
    """Store separate outward FP32 max and two log-mean endpoints for a node."""
    n = lo.shape[-1]
    raw_lo = np.maximum(0., down(positive_sum_bounds(weights_lo)[0] / n))
    raw_hi = up(positive_sum_bounds(weights_hi)[1] / n)
    p = pivot[:, None]
    floor = f32_endpoint(lo.min(axis=-1), upper=False)
    maximum = f32_endpoint(hi.max(axis=-1), upper=True)
    with np.errstate(divide="ignore"):
        l = f32_endpoint(down(p + np.log(raw_lo)), upper=False)
        h = f32_endpoint(up(p + np.log(raw_hi)), upper=True)
    # Log estimates are candidates only: certify them through the outward
    # exponential, widening one extra FP32 ULP for round-trip near a boundary.
    l = np.nextafter(l.astype(np.float32), np.float32(-np.inf)).astype(np.float64)
    h = np.nextafter(h.astype(np.float32), np.float32(np.inf)).astype(np.float64)
    left, right = up(l - p), down(h - p)
    l = np.where(exp_bounds(left, left)[1] <= raw_lo, l, floor)
    h = np.where(exp_bounds(right, right)[0] >= raw_hi, h, maximum)
    return Snapshot(maximum, np.maximum(l, floor), np.minimum(h, maximum))


def choose(bounds, index):
    """Select a subset of region columns without changing the stored intervals."""
    return Snapshot(bounds.maximum[:, index], bounds.mean_lo[:, index], bounds.mean_hi[:, index])


def intersect(static, moved):
    return Snapshot(
        np.minimum(static.maximum, moved.maximum),
        np.maximum(static.mean_lo, moved.mean_lo),
        np.minimum(static.mean_hi, moved.mean_hi),
    )
