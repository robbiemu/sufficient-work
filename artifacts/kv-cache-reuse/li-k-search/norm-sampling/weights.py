"""Integer primitives shared by the finite checks and scalar-index observer."""
from __future__ import annotations

from fractions import Fraction
from functools import cache
import math


ZERO_CODE = 65535
PAGE = 64
K = Fraction(129, 128)
LOG160_UPPER = Fraction(5075174, 1000000)


def units(word):
    exponent = (word >> 7) & 255
    if exponent == 255:
        raise ValueError("nonfinite BF16 source")
    m = word & 127
    magnitude = m if exponent == 0 else (128 + m) << (exponent - 1)
    return -magnitude if word & 32768 else magnitude


def upper_code(energy):
    """Return normalized upward 8-significand-bit norm from a^2 grid energy."""
    if energy == 0:
        return ZERO_CODE
    t = (energy.bit_length() - 1) // 2
    shift = t - 7
    if shift >= 0:
        m = math.isqrt(energy) >> shift
        m += ((m << shift) ** 2 < energy)
    else:
        scaled = energy << (-2 * shift)
        m = math.isqrt(scaled)
        m += m * m < scaled
    if m == 256:
        t += 1
        m = 128
    assert 0 <= t <= 265 and 128 <= m <= 255
    return t * 128 + m - 128


def weight_units(code):
    if code == ZERO_CODE:
        return 0
    t, f = divmod(int(code), 128)
    return (128 + f) << t


def wide_prefix(rows, width):
    buf = bytearray(width)
    total = 0
    for start in range(0, len(rows), PAGE):
        total += sum(rows[start:start + PAGE])
        buf.extend(total.to_bytes(width, "little"))
    return bytes(buf)


def ordinary_count(radius_ratio, t):
    return math.ceil(2 * (1 + (radius_ratio + 1) * t / 3) * LOG160_UPPER / t ** 2)


def extrema_counts(min_code, max_code, has_zero):
    if has_zero:
        return 0, None, None, None
    # The code weights are in units 2^-140; the smallest nonzero native norm is 128.
    lower = max(128, Fraction(weight_units(min_code)) / K)
    radius_ratio = Fraction(weight_units(max_code)) / lower
    plain = ordinary_count(radius_ratio, Fraction(499, 10000))
    dyadic_lower = ordinary_count(radius_ratio, Fraction(49999, 1000000))
    dyadic = 1 << (dyadic_lower - 1).bit_length()
    return lower, radius_ratio, plain, dyadic if dyadic <= 65536 else None


def log_lower(z, terms):
    power, total = z, Fraction(0)
    for j in range(terms):
        total += 2 * power / (2*j + 1)
        power *= z*z
    return total


@cache
def exact_dyadic_grid(octaves):
    """Integer maximum-minus-dot cuts and cap weights, with certified outward slack."""
    precision = 40
    terms = 22 + octaves.bit_length()
    worst_z = Fraction(1, 3)
    remainder = 2 * worst_z**(2*terms+1) / ((2*terms+1) * (1-worst_z**2))
    assert (octaves+1) * remainder < Fraction(1, 2**precision)
    log2 = log_lower(worst_z, terms)
    logfrac = [log_lower(Fraction(j, 256-j), terms) for j in range(64)]
    C2 = 128 * 2**532
    cuts, scaled_caps = [], []
    for index in range(octaves*64 + 1):
        k, j = divmod(index, 64)
        if index:
            target = (k*log2 + logfrac[j]) * 2**precision
            u = target.numerator // target.denominator + 2**(precision-13)
            cuts.append(math.isqrt(C2 * u*u) // 2**precision)
        if index != octaves*64:
            scaled_caps.append((128-j) << (octaves-k))
    assert all(a < b for a,b in zip(cuts, cuts[1:]))
    return cuts, scaled_caps


def sqrt_upper(x, places=40):
    n = x.numerator << (2*places)
    root = math.isqrt(n // x.denominator)
    return Fraction(root + (root*root*x.denominator < n), 1 << places)


def certified_energy_counts(tickets, energy_units, norm_units, cap_max):
    kappa = Fraction(63, 62)
    eta = Fraction(1, 2**24)
    scale = kappa * (1+eta) * sum(tickets)
    total_energy = sum(t*e for t,e in zip(tickets, energy_units))
    total_code_energy = sum(t*s*s for t,s in zip(tickets, norm_units))
    # Both lower squared RMSs below are in units of a^2.
    mlo2 = total_energy / scale
    clo2 = total_code_energy / (128**2 * K*K * scale)
    def count(lower2):
        if lower2 < 1:
            return None
        ratio_upper = sqrt_upper(Fraction(cap_max, 128)**2 / lower2)
        return ordinary_count(ratio_upper, Fraction(499, 10000))
    return count(mlo2), count(clo2)
