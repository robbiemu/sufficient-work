"""Packed page means, eight rows of key/value covariance, and a directed Taylor certificate."""

from dataclasses import dataclass

import numpy as np
from kv_cert_intervals import (
    _inverse_sqrt_bounds,
    distance_upper,
    down,
    exp_bounds,
    norm_bounds,
    positive_sum_bounds,
    scores,
    sqrt_upper,
    sum_bounds,
    up,
)
from kv_region_tree import round_bf16
from replay_kv_compact_weight_scan import dense_retry
from replay_kv_decoder_certificates import rounded_residual
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_refined_key_scan import TARGET, bf16_words, line_bytes

PAGE = WIDTH = 128
RANK = 8
EPS = np.finfo(np.float64).eps
FLOOR = 2.0**-500
SCALE = _inverse_sqrt_bounds(WIDTH)[1]
BASE = np.dtype(
    [
        ("k", "<u2", WIDTH),
        ("v", "<u2", WIDTH),
        ("w", "<f2", WIDTH),
        ("e", "<i2"),
        ("kr", "<f8"),
        ("vr", "<f8"),
        ("r", "<f8"),
        ("ell", "<f8"),
        ("ks", "<f8"),
        ("vs", "<f8"),
        ("vrad", "<f8"),
    ]
)
MIXED = np.dtype([("c", "<f2", (RANK, WIDTH)), ("e", "<i2"), ("err", "<f8")])


def mul(a, b):
    """Upper bound on a product of nonnegative endpoints, preserving exact zero."""
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        return np.where((np.asarray(a) == 0) | (np.asarray(b) == 0), 0.0, up(a * b))


def norm(x):
    return norm_bounds(x)[1]


def power_half(x, *, upper=False):
    axes = tuple(range(1, x.ndim))
    e = np.frexp(np.abs(x).max(axis=axes))[1].astype("<i2")
    ex = e.reshape((-1,) + (1,) * len(axes))
    small = np.ldexp(x, -ex)
    code = small.astype("<f2")
    if upper:
        code = np.where(code.astype(np.float64) < small, np.nextafter(code, np.float16(np.inf)), code)
    return code, e, np.ldexp(code.astype(np.float64), ex)


def center(x):
    point = round_bf16(x.mean(axis=1))
    point = np.where(np.isfinite(point), point, 0.0)
    lo, hi = sum_bounds(x, axis=1)
    # PAGE is a power of two; all finite BF16 mean coordinates are well inside binary64.
    r = np.maximum(up(point - down(lo / PAGE)), up(up(hi / PAGE) - point))
    identical = np.all(x == point[:, None, :], axis=1)
    return bf16_words(point), point, norm(np.where(identical, 0.0, r))


def sigma(x, original_peak):
    """Upper bound on ||X||op/sqrt(PAGE), allowing rounding in supplied differences.

    The packed case supplies a whitened dimensionless key matrix, formed by one
    subtraction and one division per coordinate. The value case has only the
    subtraction. Centering rows at the exact mean can only decrease ||X||op.
    """
    gram = x.transpose(0, 2, 1) @ x / PAGE
    row_sum = positive_sum_bounds(np.abs(gram), axis=2)[1].max(axis=1)
    # Every nonzero BF16 difference is >=2^-133, and the smallest possible
    # ratio of such a difference to a packed nonzero width is >2^-264.
    # Each entry of X'X/PAGE therefore has absolute error below this guard,
    # including the rounded construction of X, any normal dot and division.
    guard = up(mul(32.0 * (PAGE + 8) * EPS, mul(original_peak, original_peak)) + FLOOR)
    return np.where(original_peak == 0.0, 0.0, sqrt_upper(up(row_sum + mul(WIDTH, guard))))


def seal(key_words, value_words, dims):
    """Seal full chronological pages. The last partial page is always opened raw."""
    count = len(key_words) // PAGE
    if len(value_words) != len(key_words) or np.unique(dims).size != RANK:
        raise ValueError("invalid page stream or mixed-coordinate dictionary")
    base, joint = np.zeros(count, BASE), np.zeros(count, MIXED)
    for left in range(0, count, 16):
        right = min(left + 16, count)
        sl = slice(left, right)

        def decoded(words):
            return expand_bf16(words[left * PAGE : right * PAGE]).reshape(-1, PAGE, WIDTH)

        k, v = decoded(key_words), decoded(value_words)
        base["k"][sl], kc, kg = center(k)
        base["v"][sl], vc, vg = center(v)
        x, y = k - kc[:, None, :], v - vc[:, None, :]
        ax = np.where(x == 0.0, 0.0, up(np.abs(x)))
        ay = np.where(y == 0.0, 0.0, up(np.abs(y)))
        w, e, widths = power_half(ax.max(axis=1), upper=True)
        normalized = np.divide(x, widths[:, None, :], out=np.zeros_like(x), where=widths[:, None, :] != 0.0)
        # Pointwise outward quotient for the enclosure of the whitened row radii.
        high = np.zeros_like(normalized)
        np.divide(ax, widths[:, None, :], out=high, where=widths[:, None, :] != 0.0)
        high = np.where(ax == 0.0, 0.0, up(high))
        base["w"][sl], base["e"][sl] = w, e
        base["kr"][sl], base["vr"][sl] = kg, vg
        base["r"][sl], base["vrad"][sl] = norm(ax).max(axis=1), norm(ay).max(axis=1)
        base["ell"][sl] = norm(high).max(axis=1)
        kp, vp = ax.max(axis=(1, 2)), ay.max(axis=(1, 2))
        base["ks"][sl], base["vs"][sl] = sigma(normalized, high.max(axis=(1, 2))), sigma(y, vp)
        c = x[:, :, dims].transpose(0, 2, 1) @ y / PAGE
        codes, exponent, stored = power_half(c)
        entry = up(mul(32.0 * (PAGE + 8) * EPS, mul(kp, vp)) + FLOOR)
        error = norm(np.where(c == stored, 0.0, up(np.abs(c - stored))).reshape(right - left, -1))
        # The rank-one difference between the two exact and the two stored
        # centers has Frobenius norm at most kg*vg.
        err = up(up(error + mul(np.sqrt(RANK * WIDTH), entry)) + mul(kg, vg))
        joint["c"][sl], joint["e"][sl], joint["err"][sl] = codes, exponent, err
    return base.tobytes(), joint.tobytes()


@dataclass
class Blocks:
    mass: np.ndarray
    low: np.ndarray
    high: np.ndarray
    numerator: np.ndarray
    num_error: np.ndarray
    remainder: np.ndarray
    value_center: np.ndarray
    value_radius: np.ndarray

    def replace(self, indexes, raw):
        self.mass[:, indexes], self.low[:, indexes], self.high[:, indexes] = raw[:3]
        self.numerator[:, indexes], self.num_error[:, indexes] = raw[3:]
        self.remainder[:, indexes] = 0.0


def geometry(q, base):
    k, v = expand_bf16(base["k"]), expand_bf16(base["v"])
    widths = np.ldexp(base["w"].astype(np.float64), base["e"][:, None])
    qn = mul(norm(q), SCALE)[:, None]
    qwidth = mul(np.abs(q)[:, None, :], widths[None, :, :])
    wnorm = mul(norm(qwidth), SCALE)
    lo, hi = scores(q, k)
    dg = mul(qn, base["kr"])
    mu_lo, mu_hi = down(lo - dg), up(hi + dg)
    ray = np.minimum(mul(qn, base["r"]), mul(wnorm, base["ell"]))
    ray = np.minimum(ray, mul(positive_sum_bounds(qwidth)[1], SCALE))
    t = up(ray + dg)
    sd = np.minimum(t, mul(wnorm, base["ks"]))
    return mu_lo, mu_hi, t, sd, qwidth, v


def proposal(q, base, joint, dims, geo, pivot):
    ml, mh, t, sd, qw, v = geo
    wl, wh = exp_bounds(down(ml - pivot[:, None]), up(mh - pivot[:, None]))
    lo, hi = np.maximum(0.0, down(PAGE * wl)), mul(PAGE, wh)
    mass = 0.5 * lo + 0.5 * hi
    mr = np.maximum(up(mass - lo), up(hi - mass))
    # For true mean-centered t_i, E[exp(t_i)-1-t_i] <= kappa(t) E[t_i^2],
    # kappa(a) = integral_0^1 (1-u) exp(u*a) du; it increases with a.
    # Evaluate kappa(t)/exp(t) to avoid overflow. E exp(t_i)-1 <= exp(t).
    neg = -t
    em = exp_bounds(neg, neg)[0]
    numerator = np.maximum(0.0, up(1.0 - np.maximum(0.0, down(down(1.0 + t) * em))))
    tsq = np.maximum(0.0, down(t * t))
    factor = np.minimum(0.5, np.divide(numerator, tsq, out=np.full_like(t, np.inf), where=tsq > 0))
    factor = np.minimum(0.5, up(factor))
    maxlog = up(up(mh + t) - pivot[:, None])
    top = exp_bounds(maxlog, maxlog)[1]
    rem = mul(mul(PAGE, top), np.minimum(1.0, mul(factor, mul(sd, sd))))
    baseerr = np.broadcast_to(base["vr"], sd.shape).copy()
    a = np.broadcast_to(v, (*sd.shape, WIDTH)).copy()
    if joint is None:
        baseerr = up(baseerr + mul(sd, base["vs"]))
    else:
        mixed = np.ldexp(joint["c"].astype(np.float64), joint["e"][:, None, None])
        scales = mixed.transpose(0, 2, 1).reshape(-1, RANK)
        cl, ch = scores(q[:, dims], scales)
        # sqrt(8)/sqrt(128) = 1/4 exactly.
        cl = down(cl.reshape(a.shape) * 0.25)
        ch = up(ch.reshape(a.shape) * 0.25)
        mid = 0.5 * cl + 0.5 * ch
        a = v + mid
        arrerr = norm(np.maximum(up(a - down(v + cl)), up(up(v + ch) - a)))
        other = qw.copy()
        other[:, :, dims] = 0.0
        lost_sd = mul(mul(norm(other), SCALE), base["ks"])
        mix_loss = mul(mul(norm(q[:, dims])[:, None], SCALE), joint["err"])
        baseerr = up(up(baseerr + mul(lost_sd, base["vs"])) + up(mix_loss + arrerr))
    magnitude = norm(a)
    num = mul(hi, baseerr)
    num = up(num + mul(mr, magnitude))
    prod = mass[..., None] * a
    num = up(num + up(mul(4 * EPS, mul(mass, magnitude)) + FLOOR))
    return Blocks(mass, lo, hi, prod, num, rem, v, base["vrad"])


def raw_blocks(q, keys, values, pivot):
    """Evaluate only the explicitly requested (pages,rows,width) arrays."""
    p, b, d = keys.shape
    lo, hi = scores(q, keys.reshape(-1, d))
    lo, hi = exp_bounds(down(lo - pivot[:, None]), up(hi - pivot[:, None]))
    lo, hi = lo.reshape(len(q), p, b), hi.reshape(len(q), p, b)
    zlo, zhi = positive_sum_bounds(lo)[0], positive_sum_bounds(hi)[1]
    z = lo.sum(axis=2)
    y = (lo.transpose(1, 0, 2) @ values).transpose(1, 0, 2)
    cap = norm(values).max(axis=1)
    numeric = up(mul(cap, up(up(zhi - zlo) + mul(32 * (b + 8) * EPS, zhi))) + FLOOR)
    return z, zlo, zhi, y, numeric


def eval_blocks(b, cap, target=TARGET):
    """Return a rounded vector and an upper radius, normalized by the original Vmax.

    Divide the affine error and positive remainder together. For a threshold e
    it suffices that A + sum rmax*max(D-e*Vlo,0) <= e*Vlo*Zlo.
    """
    cl, cu = cap
    z = b.mass.sum(axis=1)
    zl = positive_sum_bounds(b.low)[0]
    if (
        not np.all((z > 0.0) & (zl > 0.0))
        or not np.isfinite(z).all()
        or not np.isfinite(b.numerator).all()
        or not np.isfinite(b.high).all()
    ):
        return None
    num = b.numerator.sum(axis=1)
    x = num / z[:, None]
    if not np.isfinite(x).all():
        return None
    xl = norm(x)
    nlo, nhi = sum_bounds(b.numerator, axis=1)
    numerical = norm(np.maximum(up(num - nlo), up(nhi - num)))
    zu = positive_sum_bounds(b.high)[1]
    zr = np.maximum(up(z - zl), up(zu - z))
    A = up(
        up(up(rounded_residual(num, z, x) + numerical) + mul(zr, xl)) + positive_sum_bounds(b.num_error)[1]
    )
    D = np.minimum(
        up(cu + xl)[:, None], up(distance_upper(b.value_center[None, :, :], x[:, None, :]) + b.value_radius)
    )

    def passes(e):
        allowed = np.maximum(0.0, down(e * cl))
        eft = mul(b.remainder, np.maximum(0.0, up(D - allowed[:, None])))
        lhs = up(A + positive_sum_bounds(eft)[1])
        return lhs <= down(allowed * zl)

    upper = np.full(len(x), target)
    if not np.all(passes(upper)):
        return None
    lower = np.zeros_like(upper)
    for _ in range(28):
        middle = 0.5 * (lower + upper)
        ok = passes(middle)
        upper, lower = np.where(ok, middle, upper), np.where(ok, lower, middle)
    return x, upper


def read_policy(q, kw, vw, base_bytes, joint_bytes, dim_bytes, cap_bytes):
    """Header-first cold access model. Sealed raw payloads enter only at an open.

    kw/vw contain n historical pairs and one local pair; dim_bytes and each
    metadata buffer are separately cache-line aligned. The common shift may
    be chosen from any already-visible information.
    """
    n = len(kw) - 1
    pages, tail = divmod(n, PAGE)
    cap = tuple(np.frombuffer(cap_bytes, "<f8"))
    dims = None if joint_bytes is None else np.frombuffer(dim_bytes, "u1").astype(int)
    base = np.frombuffer(base_bytes, dtype=BASE, count=pages)
    joint = None if joint_bytes is None else np.frombuffer(joint_bytes, dtype=MIXED, count=pages)
    charged = [len(cap_bytes), pages * BASE.itemsize]
    if joint is not None:
        charged.extend((pages * MIXED.itemsize, len(dim_bytes)))
    raw_read = tail * 4 * WIDTH
    opened = []
    attempts = retry = 0

    def ledger():
        return dict(
            pages=pages,
            opened_pages=len(opened),
            tail_rows=tail,
            raw_rows=(n if retry else tail + len(opened) * PAGE if raw_read else 0),
            raw_payload_bytes=raw_read,
            metadata_bytes=sum(charged),
            backing_bytes=raw_read + sum(charged),
            cold64=raw_read + sum(line_bytes(m, 64) for m in charged),
            cold128=raw_read + sum(line_bytes(m, 128) for m in charged),
            exact_retries=retry,
            certificate_evaluations=attempts,
        )

    if cap[1] == 0.0:
        raw_read = 0
        charged[:] = [len(cap_bytes)]
        return np.zeros_like(q), np.zeros(len(q)), ledger()
    tk, tv = (expand_bf16(w[pages * PAGE :]) for w in (kw, vw))
    last = scores(q, tk)[1].max(axis=1)
    with np.errstate(over="ignore", invalid="ignore", under="ignore"):
        if pages:
            geo = geometry(q, base)
            # Pivot at observed centers and the tail. If a geometric upper
            # exponential overflows, make the explicitly charged dense retry.
            pivot = np.maximum(last, geo[1].max(axis=1))
            b = proposal(q, base, joint, dims, geo, pivot)
            del geo
        else:
            pivot = last
            h = len(q)
            empty = np.empty((h, 0))
            b = Blocks(
                empty, empty, empty, np.empty((h, 0, WIDTH)), empty, empty, np.empty((0, WIDTH)), np.empty(0)
            )
        if np.isfinite(b.remainder).all() and np.isfinite(b.numerator).all():
            raw = raw_blocks(q, tk[None], tv[None], pivot)
            b = Blocks(
                *(
                    np.concatenate((table, column), axis=1)
                    for table, column in zip(
                        (b.mass, b.low, b.high, b.numerator, b.num_error), raw, strict=True
                    )
                ),
                np.c_[b.remainder, np.zeros(len(q))],
                np.vstack((b.value_center, tv[-1])),
                np.r_[b.value_radius, 0.0],
            )
            if np.isfinite(b.high).all():
                # Stable shared priority uses only the synopsis and exact tail.
                ratio = (b.remainder[:, :pages] + b.high[:, :pages]) / np.maximum(
                    b.low.sum(axis=1)[:, None], np.finfo(float).tiny
                )
                order = np.argsort(-ratio.max(axis=0), kind="stable")
                for start in range(0, pages + 4, 4):
                    # A necessary condition for this certificate at the target:
                    # D >= min(Vcap_hi, stored page value radius) for every x.
                    du = positive_sum_bounds(b.high)[1]
                    allowed = mul(TARGET, cap[0])
                    min_d = np.minimum(cap[1], b.value_radius)
                    unavoidable = np.maximum(0.0, down(min_d - allowed))
                    with np.errstate(under="ignore"):
                        lower = np.maximum(0.0, down(b.remainder * unavoidable))
                    if np.all(positive_sum_bounds(lower)[0] <= mul(allowed, du)):
                        attempts += 1
                        ans = eval_blocks(b, cap)
                        if ans is not None:
                            return *ans, ledger()
                    idx = order[start : start + 4]
                    if not len(idx):
                        break
                    raw_read += len(idx) * PAGE * 4 * WIDTH
                    opened.extend(idx.tolist())
                    offsets = idx[:, None] * PAGE + np.arange(PAGE)
                    raw = raw_blocks(q, expand_bf16(kw[offsets]), expand_bf16(vw[offsets]), pivot)
                    b.replace(idx, raw)
                    if not np.isfinite(raw[2]).all() or not np.isfinite(raw[3]).all():
                        break
    retry = 1
    # Existing exact-integer fallback explicitly charges two more full
    # historical key passes and one more full historical value pass.
    raw_read += n * 6 * WIDTH
    x, safe = dense_retry(q, expand_bf16(kw), expand_bf16(vw), *cap)
    if not safe:
        raise ArithmeticError("exact integer fallback failed the frozen tolerance")
    return x, np.full(len(q), TARGET), ledger()
