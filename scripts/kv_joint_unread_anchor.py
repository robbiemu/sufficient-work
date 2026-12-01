"""Causal one-template, anchor-weighted moment bounds on an immutable prefill prefix."""

import numpy as np
from kv_cert_intervals import (
    down,
    exp_bounds,
    positive_sum_bounds,
    scores,
    sqrt_upper,
    up,
)
from kv_joint_unread import (
    EPS,
    FLOOR,
    PAGE,
    SCALE,
    WIDTH,
    mul,
    norm,
    power_half,
    raw_blocks,
)
from kv_region_tree import round_bf16
from replay_kv_decoder_certificates import rounded_residual
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_refined_key_scan import TARGET, bf16_words

HEADER = np.dtype(
    [
        ("kc", "<u2", WIDTH),
        ("vc", "<u2", WIDTH),
        ("kw", "<f2", WIDTH),
        ("e", "<i2"),
        ("pivot", "<f8"),
        ("zl", "<f8"),
        ("zh", "<f8"),
        ("kg", "<f8"),
        ("vg", "<f8"),
        ("kr", "<f8"),
        ("sv", "<f8"),
    ]
)


def divide_interval(left, right, lo, hi):
    return (down(left / np.where(left >= 0, hi, lo)), up(right / np.where(right >= 0, lo, hi)))


def pack_weighted(anchor, k, v):
    """One chronological pass. Each 128-row reduction depends only on this block and prior state."""
    a = anchor.reshape(-1, WIDTH)
    size = len(a)
    pivot = np.full(size, -np.inf)
    zl, zh = np.zeros(size), np.zeros(size)
    low, high = np.zeros((size, 4 * WIDTH)), np.zeros((size, 4 * WIDTH))
    min_k, max_k = np.full(WIDTH, np.inf), np.full(WIDTH, -np.inf)
    peak_k = 0.0
    for left in range(0, len(k), PAGE):
        x, y = k[left : left + PAGE], v[left : left + PAGE]
        l, h = scores(a, x)
        new = np.maximum(pivot, h.max(axis=1))
        scale_l, scale_h = exp_bounds(down(pivot - new), up(pivot - new))
        wl, wh = exp_bounds(down(l - new[:, None]), up(h - new[:, None]))
        sl, sh = positive_sum_bounds(wl)[0], positive_sum_bounds(wh)[1]
        # Squared finite BF16 inputs fit exactly in normal binary64.
        feat = np.column_stack((x, y, x * x, y * y))
        num = wl @ feat
        err = up(
            mul(up(up(sh - sl) + mul(32 * (len(x) + 8) * EPS, sh))[:, None], np.abs(feat).max(axis=0)) + FLOOR
        )
        slv, shv = scale_l[:, None], scale_h[:, None]
        low = down(down(low * np.where(low >= 0.0, slv, shv)) + down(num - err))
        high = up(up(high * np.where(high >= 0.0, shv, slv)) + up(num + err))
        zl = np.maximum(0.0, down(down(zl * scale_l) + sl))
        zh = up(up(zh * scale_h) + sh)
        pivot = new
        min_k = np.minimum(min_k, x.min(axis=0))
        max_k = np.maximum(max_k, x.max(axis=0))
        peak_k = max(peak_k, float(norm(x).max()))
    state = np.zeros(size, HEADER)
    state["pivot"], state["zl"], state["zh"] = pivot, zl, zh
    valid = (zl > 0.0) & np.isfinite(zh)
    state["zl"][~valid] = 0.0
    if not np.any(valid):
        return state.tobytes()
    # Each anchor normalizes its own moments. A column with an unusable
    # partition cannot suppress other heads, slots, or independently priced banks.
    l, h = divide_interval(low[valid], high[valid], zl[valid, None], zh[valid, None])
    lc, lv, _, _ = np.split(l, 4, axis=1)
    hc, hv, kk, vv = np.split(h, 4, axis=1)

    def centered(lo, hi, square):
        c = round_bf16(0.5 * lo + 0.5 * hi)
        c = np.where(np.isfinite(c), c, 0.0)
        rad = norm(np.maximum(up(c - lo), up(hi - c)))
        # The subtraction uses a lower bound on 2*c*true weighted mean.
        product = down((2.0 * c) * np.where(c >= 0.0, lo, hi))
        var = np.maximum(0.0, up(up(square - product) + c * c))
        return c, rad, var

    kc, kg, kvar = centered(lc, hc, kk)
    vc, vg, vvar = centered(lv, hv, vv)
    state["kc"][valid], state["vc"][valid] = bf16_words(kc), bf16_words(vc)
    state["kg"][valid], state["vg"][valid] = kg, vg
    state["kw"][valid], state["e"][valid], _ = power_half(sqrt_upper(kvar), upper=True)
    state["sv"][valid] = sqrt_upper(positive_sum_bounds(vvar)[1])
    box = norm(np.maximum(up(np.abs(min_k - kc)), up(np.abs(max_k - kc))))
    state["kr"][valid] = np.minimum(box, up(peak_k + norm(kc)))
    return state.tobytes()


def try_anchor(q, anchor, header, tail_k, tail_v, cap):
    """Check all six heads from a packed historical column and the causal local block."""
    if np.any(header["zl"] <= 0):
        return None
    with np.errstate(over="ignore", invalid="ignore", under="ignore", divide="ignore"):
        kc, vc = expand_bf16(header["kc"]), expand_bf16(header["vc"])
        dx = q - anchor
        dabs = np.where(dx == 0.0, 0.0, up(np.abs(dx)))
        derr = np.where(dx == 0.0, 0.0, up(np.maximum(dx - down(dx), up(dx) - dx)))
        qnorm = mul(norm(dabs), SCALE)
        beta = mul(qnorm, header["kg"])
        T = mul(qnorm, header["kr"])
        if np.any(T > 300.0):
            return None
        dh = mul(mul(norm(derr), SCALE), norm(kc))
        dl, du = scores(dx, kc)
        dl, du = down(dl.diagonal() - dh), up(du.diagonal() + dh)
        cl, cu = down(header["pivot"] + dl), up(header["pivot"] + du)
        tail_upper = scores(q, tail_k)[1].max(axis=1)
        pivot = np.maximum(cu, tail_upper)
        el, eh = exp_bounds(down(cl - pivot), up(cu - pivot))
        Hl = np.maximum(0.0, down(header["zl"] * el))
        Hh = mul(header["zh"], eh)
        hm = 0.5 * Hl + 0.5 * Hh
        rms = np.ldexp(header["kw"].astype(np.float64), header["e"][:, None])
        sd = np.minimum(T, mul(positive_sum_bounds(mul(dabs, rms))[1], SCALE))
        eminus = exp_bounds(-beta, -beta)[0]
        etop = exp_bounds(T, T)[1]
        zlo = np.maximum(0.0, down(Hl * eminus))
        zhi = mul(Hh, np.minimum(etop, up(up(1.0 + beta) + mul(0.5, mul(etop, mul(sd, sd))))))
        numerr = mul(Hh, up(header["vg"] + mul(mul(etop, sd), header["sv"])))
        z, zl, zh, y, err = raw_blocks(q, tail_k[None], tail_v[None], pivot)
        z, zl, zh, y, err = (z[:, 0], zl[:, 0], zh[:, 0], y[:, 0], err[:, 0])
        den = hm + z
        denlo = np.maximum(0.0, down(zlo + zl))
        if np.any(denlo <= 0) or not np.isfinite(zhi).all():
            return None
        prod = hm[:, None] * vc
        num = y + prod
        x = num / den[:, None]
        # Explicitly enclose the two additions and the product in the point.
        add = norm(np.maximum(up(num - down(y + down(prod))), up(up(y + up(prod)) - num)))
        derr = up(up(np.maximum(z - zl, zh - z)) + up(np.maximum(den - down(hm + z), up(hm + z) - den)))
        rad = np.maximum(up(hm - zlo), up(zhi - hm))
        error = up(
            up(up(rounded_residual(num, den, x) + add) + up(err + numerr))
            + up(mul(derr, norm(x)) + mul(rad, norm(np.where(vc == x, 0.0, up(np.abs(vc - x))))))
        )
        upper = up(up(error / denlo) / cap[0])
        if np.any(~np.isfinite(upper)) or not np.all(upper <= TARGET):
            return None
        return x, upper, T, sd
