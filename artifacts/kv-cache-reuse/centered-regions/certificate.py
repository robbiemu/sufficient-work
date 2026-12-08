"""Directed residual bounds for selected exact values with interval masses."""
from dataclasses import dataclass

import numpy as np
import replay as base


@dataclass
class Certificate:
    output: np.ndarray
    bound: np.ndarray
    scale: np.ndarray
    output_norm: np.ndarray
    opened_radius: np.ndarray
    unpaid_radius: np.ndarray
    coordinate_radius: np.ndarray
    scalar_radius: np.ndarray


def midpoint(lo, hi):
    return np.clip(0.5 * lo + 0.5 * hi, lo, hi)


def radius(lo, hi, point):
    ci = base.ci
    return np.maximum(0, np.maximum(ci.up(point - lo), ci.up(hi - point)))


def upper_product(a, b):
    """An exact zero cap annihilates a nonnegative factor, even if its bound overflowed."""
    with np.errstate(invalid="ignore", over="ignore", under="ignore"):
        return np.where((a == 0) | (b == 0), 0.0, base.multiply(a, b))


def unpaid(lo, hi, norm, x_norm):
    """Upper-anchor residual for an unread value with known norm cap."""
    ci = base.ci
    lower_endpoint = base.add(upper_product(lo, norm), upper_product(ci.up(hi - lo), x_norm[:, None]))
    upper_endpoint = upper_product(hi, norm)
    return np.maximum(lower_endpoint, upper_endpoint)


def scale_below(lo, norm_low, tail_lo, tail_norm):
    ci = base.ci
    z = np.maximum(0.0, ci.down(base.pl(lo) + base.pl(tail_lo)))
    class_energy = base.pl(base.lower_product(lo, base.lower_product(norm_low, norm_low)))
    tail_energy = base.pl(base.lower_product(tail_lo, base.lower_product(tail_norm, tail_norm)))
    energy_below = np.maximum(0.0, ci.down(class_energy + tail_energy))
    return base.lower_scale(z, energy_below)


def certify(lo, hi, tail_lo, tail_hi, known_mask, known_values, tail_values, norm, tail_norm, use_coordinates=True):
    ci = base.ci
    if any(np.any(~np.isfinite(b) | (a < 0) | (b < a) | ~np.isfinite(a))
           for a, b in ((lo, hi), (tail_lo, tail_hi))):
        raise ArithmeticError("invalid mass interval")
    assert known_values.shape == (int(known_mask.sum()), tail_values.shape[1])
    norm_lo, norm_hi = norm
    remaining = ~known_mask
    selected_lo, selected_hi = lo[:, known_mask], hi[:, known_mask]
    selected_anchor = midpoint(selected_lo, selected_hi)
    tail_anchor = midpoint(tail_lo, tail_hi)
    unknown_anchor = hi[:, remaining]
    weights = np.concatenate((tail_anchor, selected_anchor), axis=1)
    values = np.concatenate((tail_values, known_values))
    denominator_terms = np.concatenate((weights, unknown_anchor), axis=1)
    den = denominator_terms.sum(axis=1)
    if np.any(den <= 0) or np.any(~np.isfinite(den)):
        raise ArithmeticError("unusable nominal denominator")
    num = weights @ values
    x = num / den[:, None]
    if np.any(~np.isfinite(x)):
        raise ArithmeticError("unusable output")
    x_norm = ci.norm_bounds(x)[1]
    selected_r = radius(selected_lo, selected_hi, selected_anchor)
    tail_r = radius(tail_lo, tail_hi, tail_anchor)
    widths = np.concatenate((tail_r, selected_r), axis=1)
    coordinate = np.empty(len(lo))
    scalar = np.empty(len(lo))
    opened_radius = np.empty_like(selected_r)
    for head in range(len(lo)):
        delta = np.where(values == x[head], 0.0, ci.up(np.abs(values - x[head])))
        per_vector = base.multiply(widths[head], ci.norm_bounds(delta)[1])
        scalar[head] = base.ps(per_vector)
        opened_radius[head] = per_vector[len(tail_values):]
        if use_coordinates:
            directions = base.ps(base.multiply(widths[head, :, None], delta), axis=0)
            coordinate[head] = ci.norm_bounds(directions)[1]
        else:
            coordinate[head] = scalar[head]
    unknown = unpaid(lo[:, remaining], hi[:, remaining], norm_hi[remaining], x_norm)
    den_low, den_high = ci.positive_sum_bounds(denominator_terms)
    den_error = np.maximum(ci.up(den - den_low), ci.up(den_high - den))
    known_cap = max(float(np.max(tail_norm[1])), float(np.max(norm_hi, initial=0.0)))
    n_error = base.add(base.multiply(ci._slack(values.shape[0] + 16),
                                    upper_product(base.ps(weights), known_cap)), 2.0**-600)
    num_rounding = base.add(n_error, base.rounded_residual(num, den, x))
    rounding = base.add(num_rounding, upper_product(den_error, x_norm))
    total = base.add(base.add(np.minimum(coordinate, scalar), base.ps(unknown)), rounding)
    scale = scale_below(lo, norm_lo, tail_lo, tail_norm[0])
    safe = np.full(len(scale), np.inf)
    with np.errstate(over="ignore", invalid="ignore"):
        np.divide(total, scale, out=safe, where=(scale > 0) & np.isfinite(scale))
    return Certificate(x, ci.up(np.where(np.isfinite(safe), safe, np.inf)), scale, x_norm,
                       opened_radius, unknown, coordinate, scalar)
