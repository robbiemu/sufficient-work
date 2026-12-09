"""Outward first-entry Bennett test for the actual FP32 vector and original population."""
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as F
from functools import lru_cache
import math
import numpy as np
import kv_cert_intervals as iv
from replay_stop import poisson_lower, poisson_upper


def frac(x):
    return F(float(x))


def float_up(x):
    val = float(x)
    return math.nextafter(val, math.inf) if frac(val) < x else val


def ln_bounds(x):
    # Decimal.ln is correctly rounded to nearest. The directed input quotients
    # and one Decimal predecessor/successor enclose the log of the rational.
    assert x > 0
    n, d = Decimal(x.numerator), Decimal(x.denominator)
    lo, hi = Context(prec=70, rounding=ROUND_FLOOR), Context(prec=70, rounding=ROUND_CEILING)
    return F(lo.next_minus(lo.ln(lo.divide(n, d)))), F(hi.next_plus(hi.ln(hi.divide(n, d))))


@lru_cache(maxsize=2)
def logs(bonus):
    eta = F(1, 20) * (F(1, 1610) + (F(9, 320) if bonus else 0))
    return tuple(float_up(ln_bounds(n / eta)[1]) for n in (6, 12, 4))


def certified_outer(x, mu, width):
    # x, mu and width are exact binary64 words. Test a sufficient inequality.
    fx, fm = frac(x), frac(mu)
    return fm - fx + fx * ln_bounds(fx / fm)[0] >= frac(width)


@lru_cache(maxsize=2048)
def poisson_out(x, width, upper):
    assert x >= 0 and width > 0 and math.isfinite(x)
    if x == 0:
        return width if upper else 0.
    # These ordinary FP64 solves are proposals only. The returned side of
    # the exact sublevel interval must satisfy the rational/log test above.
    if upper:
        mu = max(x, poisson_upper(x, width)) * (1 + 2. ** -37)
        while not certified_outer(x, mu, width):
            mu *= 2
            assert math.isfinite(mu)
        return mu
    mu = max(0., min(x, poisson_lower(x, width)) * (1 - 2. ** -37))
    while mu > 0 and not certified_outer(x, mu, width):
        mu *= .5
    return mu


def exponent_lower(radius, variance, bound):
    r, s, b = map(frac, (radius, variance, bound))
    y = b * r / s
    return s / (b * b) * ((1 + y) * ln_bounds(1 + y)[0] - y)


def bennett_radius(variance, bound, width):
    if variance == 0 or bound == 0:
        return 0.
    def proposal(r):
        y = bound * r / variance
        return variance / (bound * bound) * ((1 + y) * math.log1p(y) - y)
    lo, hi = 0., math.sqrt(2 * width * variance) + bound * width
    while proposal(hi) < width:
        hi *= 2
    for _ in range(43):
        mid = (lo + hi) / 2
        if proposal(mid) < width:
            lo = mid
        else:
            hi = mid
    hi *= 1 + 2. ** -37
    while exponent_lower(hi, variance, bound) < frac(width):
        hi *= 1.0625
        assert math.isfinite(hi)
    return hi


def exact_grid(grid):
    # Certify against the real fourth power rather than presuming np.exp2 is rounded.
    lo, hi = grid.copy(), grid.copy()
    for j, t in enumerate(grid):
        target = F(1, 2 ** j)
        while frac(lo[j]) ** 4 > target:
            lo[j] = math.nextafter(lo[j], -math.inf)
        while frac(hi[j]) ** 4 < target:
            hi[j] = math.nextafter(hi[j], math.inf)
    return lo, hi


def pslo(a):
    return float(iv.positive_sum_bounds(a)[0])


def pshi(a):
    return float(iv.positive_sum_bounds(a)[1])


def positive_lo(a):
    return np.maximum(0., iv.down(a))


def vector_sum(wlo, whi, vlo, vhi):
    # A nonnegative closed coefficient interval times a signed value interval.
    low = iv.down(vlo * np.where(vlo >= 0, wlo[:, None], whi[:, None]))
    high = iv.up(vhi * np.where(vhi >= 0, whi[:, None], wlo[:, None]))
    return iv.sum_bounds(low, axis=0)[0], iv.sum_bounds(high, axis=0)[1]


def box_norm(lo, hi):
    return iv.norm_bounds(np.maximum(np.abs(lo), np.abs(hi)))[1]


def upper_ratio(lhs, d, q):
    # d*q need not be representable. Check the proposed lower root as a rational.
    target = frac(d) * frac(q)
    root = math.sqrt(float(target))
    while frac(root) ** 2 > target:
        root = math.nextafter(root, 0.)
    return float_up(frac(lhs) / frac(root))


def check(j, grid, vmax, known_w, known_v, light_v, first_level, mark, out32, anchor):
    """All operands are paid or public. known_v is exact suffix then exact heavies."""
    tlo, thi = (end[j] for end in grid)
    whlo, whhi = known_w
    dslo, dshi = pslo(whlo), pshi(whhi)
    assert dslo > 0 and vmax > 0  # narrower pilot domain; production returns Unavailable here
    if anchor is None:
        if frac(dslo) >= 20 * frac(thi):
            anchor = j
        else:
            assert frac(dshi) < 20 * frac(tlo), "indeterminate deterministic anchor"
    bonus = anchor is not None and j < anchor + 32
    lg, two, vec = logs(bonus)
    nlo, nhi = vector_sum(whlo, whhi, known_v, known_v)
    clo = iv.down(nlo / np.where(nlo >= 0, dshi, dslo))
    chi = iv.up(nhi / np.where(nhi >= 0, dslo, dshi))
    # The center is the exact N_H/D_H, fixed by the input and level.
    ccap = float(box_norm(clo, chi))
    R = float(iv.up(vmax + ccap))
    k = len(light_v)
    mu_lo = poisson_out(float(k), two, False)
    mu_hi = poisson_out(float(k), two, True)
    # Lower-bound the actual mark in a correctly rounded oracle delivery,
    # even when the observed binary64 word is greater than the real mark.
    l = positive_lo(grid[0][first_level] * positive_lo(mark))
    assert l.shape == (k,)
    dlo = float(positive_lo(dslo + max(pslo(l), positive_lo(tlo * mu_lo))))
    dhi = float(iv.up(dshi + iv.up(thi * mu_hi)))
    alo, ahi = float(positive_lo(dslo + positive_lo(tlo * k))), float(iv.up(dshi + iv.up(thi * k)))
    evknown = positive_lo(iv.norm_bounds(known_v)[0] ** 2)
    evlight = positive_lo(iv.norm_bounds(light_v)[0] ** 2)
    qh = pslo(positive_lo(whlo * evknown))
    v2lo, v2hi = positive_lo(vmax * vmax), iv.up(vmax * vmax)
    assert v2lo > 0
    x_energy = float(positive_lo(pslo(evlight) / v2hi))
    q_lc = positive_lo(positive_lo(tlo * v2lo) * poisson_out(x_energy, lg, False))
    qlo = float(positive_lo(qh + max(pslo(positive_lo(l * evlight)), q_lc)))
    assert dlo > 0 and dhi >= dlo and qlo > 0
    dist = box_norm(iv.down(light_v - chi), iv.up(light_v - clo))
    r2lo, r2hi = positive_lo(R * R), iv.up(R * R)
    assert r2lo > 0
    one_minus = np.minimum(1., iv.up(1. - positive_lo(l / thi)))
    assert np.all(one_minus >= 0)
    obs = pshi(iv.up(one_minus * iv.up(dist ** 2)))
    x_var = min(float(k), float(iv.up(obs / r2lo)))
    mu_var = min(mu_hi, poisson_out(x_var, lg, True))
    variance = float(iv.up(iv.up(iv.up(thi * thi) * r2hi) * mu_var))
    bound = float(iv.up(thi * R))
    b = bennett_radius(variance, bound, vec)
    x = out32.astype(np.float64)
    assert out32.dtype == np.float32 and np.all(np.isfinite(x))
    vals = np.concatenate((known_v, light_v))
    wl = np.concatenate((whlo, np.full(k, tlo)))
    wu = np.concatenate((whhi, np.full(k, thi)))
    # Directly enclose the numerator residual of the actual emitted words.
    reslo, reshi = vector_sum(wl, wu, iv.down(vals - x), iv.up(vals - x))
    rx = float(box_norm(reslo, reshi))
    xc = float(box_norm(iv.down(x - chi), iv.up(x - clo)))
    endpoints = []
    for d in (dlo, dhi):
        gap = iv.up(max(abs(alo - d), abs(ahi - d)))
        lhs = float(iv.up(iv.up(rx + b) + iv.up(gap * xc)))
        passed = frac(lhs) ** 2 <= frac(d) * frac(qlo) / 400
        endpoints.append(dict(D=d, penalty_upper=float(iv.up(gap * xc)), lhs_upper=lhs,
                              ratio_upper=upper_ratio(lhs, d, qlo), passed=passed))
    rec = dict(level=j, anchor=anchor, bonus=bonus, tau=[float(tlo), float(thi)],
               known_rows=len(whlo), light_rows=k, D_H=[dslo, dshi], A=[alo, ahi],
               Q_lower=qlo, R=R, observed_variance_stat_upper=x_var, poisson_count=[mu_lo, mu_hi],
               variance_upper=variance, increment_upper=bound, exponent_required_upper=vec,
               bennett_radius_upper=b, output_center_distance_upper=xc, arithmetic_residual_upper=rx,
               endpoints=endpoints, passed=all(e["passed"] for e in endpoints))
    return rec, anchor
