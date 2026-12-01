"""RefineKV Eq. 4 on BF16 histories with a shared, per-head certified stop.

Chronological prompt blocks may end in a short block. Suffix tokens through
the query are exact. The ranking uses ordinary floats and never certifies an
output. A separate outward enclosure covers the true centroid, the full
softmax, and the binary64 vector actually emitted by this replay.
"""

from dataclasses import dataclass
from math import ceil, sqrt

import numpy as np

from kv_cert_intervals import (
    box_scores, down, exp_bounds, norm_bounds, positive_sum_bounds, scores,
    sum_bounds, up,
)
from replay_kv_decoder_certificates import bound_retained, reduction_slack
from kv_cert_reference import dense_reference_bounds, reference_error_bounds


PAGE = 32
# A plane for each of these binary64 quantities, per head and block.
MA, MT, RA, RB, ALO, AHI, TLO, RA_HI, RB_HI, MEAN_ERR = range(10)
MASS_UNIT = 1 << 1074
WIDE = (MT, RA, TLO, RA_HI)
# Neighbors bracketing log(2); the directed fixture verifies this independently.
LN2_LO = float.fromhex("0x1.62e42fefa39efp-1")
LN2_HI = np.nextafter(LN2_LO, np.inf)


class CoefficientRangeError(ArithmeticError):
    """The finite coefficient path needs charged full-precision completion."""


def exact_sum(x, extra_exponent=None, wide_indices=WIDE):
    """Sum binary64 nonnegative planes exactly into transient fixed-point totals."""
    x = np.asarray(x, dtype=np.float64)
    if np.any(x < 0) or not np.isfinite(x).all():
        raise ArithmeticError("unsupported nonfinite or negative mass plane")
    bits = x.view(np.uint64)
    exponent = (bits >> 52) & 2047
    significand = (bits & ((1 << 52) - 1)) | ((exponent != 0).astype(np.uint64) << 52)
    shift = np.maximum(exponent, 1).astype(np.int16) - 1
    if extra_exponent is not None:
        shift = shift.astype(np.int32)
        shift[list(wide_indices)] += extra_exponent
    return (significand.astype(object) << shift.astype(object)).sum(axis=-1)


def rounded(total, direction=None):
    # Integer division by this common power of two is correctly rounded by
    # CPython. Preserve exact zero, including when the unopened set is empty.
    try:
        x = np.array(total / MASS_UNIT, dtype=np.float64)
    except OverflowError as exc:
        raise CoefficientRangeError("aggregate exceeds binary64") from exc
    if not np.isfinite(x).all():
        raise CoefficientRangeError("aggregate exceeds binary64")
    return x if direction is None else np.where(total == 0, 0., direction(x))


def pages(x, n, fill=0.):
    count = ceil(n / PAGE)
    return np.pad(x[:n], ((0, count * PAGE - n), (0, 0)),
                  constant_values=fill).reshape(count, PAGE, x.shape[1])


def centroid(blocks, counts):
    point = (blocks.sum(axis=1) / counts[:, None]).astype(np.float32).astype(np.float64)
    lo, hi = sum_bounds(blocks, axis=1)
    radius = np.maximum(up(point - down(lo / counts[:, None])),
                        up(up(hi / counts[:, None]) - point))
    return point, norm_bounds(radius)[1]


@dataclass
class Header:
    counts: np.ndarray
    key: np.ndarray
    value: np.ndarray
    key_error: np.ndarray
    value_error: np.ndarray
    minimum: np.ndarray
    maximum: np.ndarray
    value_lo: np.ndarray
    value_hi: np.ndarray

    @classmethod
    def build(cls, keys, values, n):
        if not 0 < n < len(keys) or keys.shape != values.shape:
            raise ValueError("a nonempty prefill and at least one exact suffix row are required")
        if not np.isfinite(keys).all() or not np.isfinite(values).all():
            raise ValueError("nonfinite BF16 data")
        counts = np.minimum(PAGE, n - np.arange(0, n, PAGE))
        k, v = pages(keys, n), pages(values, n)
        ck, ek = centroid(k, counts)
        cv, ev = centroid(v, counts)
        # Padding contributes zero to sums and norms; exclude it from extrema.
        lo, hi = k.min(axis=1), k.max(axis=1)
        lo[-1], hi[-1] = k[-1, :counts[-1]].min(axis=0), k[-1, :counts[-1]].max(axis=0)
        v_lo, v_hi = norm_bounds(v)
        return cls(counts, ck, cv, ek, ev, lo, hi, v_lo.max(axis=1), v_hi.max(axis=1))


def nominal_geometry(header, q, ids, mean_scores=None):
    """Paper's box variant, with FP32 mean K and exact BF16 box corners."""
    key, low, high = header.key[ids], header.minimum[ids], header.maximum[ids]
    scale = 1 / sqrt(q.shape[1])
    pos, neg = np.maximum(q, 0.), np.minimum(q, 0.)
    s = (q @ key.T) * scale if mean_scores is None else mean_scores
    lower = (pos @ low.T + neg @ high.T) * scale
    upper = (pos @ high.T + neg @ low.T) * scale
    return s, np.maximum(0., np.maximum(upper - s, s - lower))


def direct_risk(a, delta, opened, value_cap, page_cap):
    """Fresh evaluation of published normalized Eq. 4, with opened singleton mass."""
    z = a.sum(axis=1) + opened
    p = a / z[:, None]
    with np.errstate(divide="ignore"):
        logc = np.logaddexp(delta, -delta) - np.log(2.)
        logcm1 = delta + 2 * np.log(-np.expm1(-delta)) - np.log(2.)
        normalizer = np.logaddexp(np.logaddexp.reduce(np.log(p) + logc, axis=1),
                                  np.log(opened / z))
        return (value_cap * np.exp(np.log(p) + logcm1 - normalizer[:, None])
                + p * page_cap * np.tanh(delta / 2.))


def weight_interval(lo, hi, shift):
    return exp_bounds(down(lo - shift), up(hi - shift))


def make_terms(header, q, suffix_keys, vmax):
    """The four ordinary ranking planes and six independent certificate planes."""
    s, delta = nominal_geometry(header, q, slice(None))
    score_lo, score_hi = scores(q, header.key)
    qnorm = norm_bounds(q)[1][:, None]
    # A downward lower endpoint for sqrt(d) suffices in this upper product.
    eta = up(up(qnorm * header.key_error) / down(sqrt(q.shape[1])))
    score_lo, score_hi = down(score_lo - eta), up(score_hi + eta)
    low_corner, high_corner = box_scores(q, header.minimum, header.maximum)
    delta_hi = np.maximum(0., np.maximum(up(high_corner[1] - score_lo),
                                         up(score_hi - low_corner[0])))
    shift = np.maximum(score_hi.max(axis=1), scores(q, suffix_keys)[1].max(axis=1))[:, None]
    a = header.counts * np.exp(s - shift)
    # Store the four cosh-related planes as mantissa times 2^e. This shared
    # exponent belongs to the coefficient representation, not the logit shift.
    # The same score shift applies to original rows and representatives.
    exponent = np.floor(delta_hi / LN2_LO)
    if not np.isfinite(exponent).all() or np.any(exponent > 65535):
        raise CoefficientRangeError("box exponent exceeds uint16")
    exponent = exponent.astype(np.int32)
    unit = np.ldexp(np.ones_like(delta), -exponent)
    offset = exponent * LN2_LO
    positive_exp = np.exp(delta - offset)
    c = .5 * (positive_exp + np.exp(-delta - offset))
    t = a * c
    # Subtracting one from rounded cosh(delta) loses small positive margins.
    scaled_margin = .5 * positive_exp * np.square(np.expm1(-delta))
    ra = vmax * a * scaled_margin
    rb = a * header.value_hi * np.tanh(delta / 2.)
    al, ah = weight_interval(score_lo, score_hi, shift)
    al, ah = np.maximum(0., down(al * header.counts)), up(ah * header.counts)
    off_lo, off_hi = down(exponent * LN2_LO), up(exponent * LN2_HI)
    cl, ch = exp_bounds(down(delta_hi - off_hi), up(delta_hi - off_lo))
    nl, nh = exp_bounds(down(-delta_hi - off_hi), up(-delta_hi - off_lo))
    cl, ch = np.maximum(unit, down(.5 * down(cl + nl))), up(.5 * up(ch + nh))
    tl = np.maximum(0., down(al * cl))
    rau = up(up(vmax * ah) * np.maximum(0., up(ch - unit)))
    nl = exp_bounds(-delta_hi, -delta_hi)[0]
    tanh_hi = np.minimum(1., up(up(1. - nl) / down(1. + nl)))
    rbu = up(up(ah * header.value_hi) * tanh_hi)
    mean_error = up(ah * header.value_error)
    coeff = np.array([a, t, ra, rb, al, ah, tl, rau, rbu, mean_error])
    if (not np.isfinite(coeff).all() or (a < al).any() or (a > ah).any()
            or np.any(a <= 0)):
        raise CoefficientRangeError("unrepresentable shifted centroid coefficient")
    return coeff, shift, exponent


@dataclass
class OpenBlocks:
    mass: np.ndarray   # nominal, lower and upper, shaped (3, heads, blocks)
    num: np.ndarray    # nominal weighted values in (blocks, heads, width)


def raw_blocks(q, k, v, shift):
    """Raw BF16 expansion. Offline evaluation amortizes this across policies."""
    sl, sh = scores(q, k)
    lo, hi = weight_interval(sl, sh, shift)
    with np.errstate(over="ignore"):
        point = np.clip(np.exp((q @ k.T) / sqrt(q.shape[1]) - shift), lo, hi)
    n, d = v.shape
    def blocked(w):
        return np.pad(w, ((0, 0), (0, -n % PAGE))).reshape(len(q), -1, PAGE)
    pl, pu, p = map(blocked, (lo, hi, point))
    # A page can overflow at the common shift. Inspect that condition only if
    # the reader later opens it, then account for that read and precision retry.
    with np.errstate(invalid="ignore", over="ignore"):
        zl, zh = positive_sum_bounds(pl)[0], positive_sum_bounds(pu)[1]
        z = p.sum(axis=-1)
        num = p.transpose(1, 0, 2) @ pages(v, n)
    return OpenBlocks(np.stack((z, zl, zh)), num)


def dense64(q, k, v):
    """Independent dense traversal uses ordinary softmax over individual rows."""
    logits = q @ k.T / sqrt(q.shape[1])
    weights = np.exp(logits - logits.max(axis=1, keepdims=True))
    return (weights / weights.sum(axis=1, keepdims=True)) @ v


class Reader:
    def __init__(self, data, mode):
        self.data, self.mode = data, mode
        self.closed = np.ones(data.npages, dtype=bool)
        if data.range_failure is None:
            self.remaining = data.initial.copy()
            self.open_mass = exact_sum(data.suffix.mass)
            self.open_num = data.suffix.num.sum(axis=0)
        self.reads = 0
        self.words = 10 if mode in ("two", "four", "every") else 7
        # The two initial sorting planes must survive the reduction for T,Z
        # even in the fixed-order controls. They can be discarded after ranking.
        self.active = [MA, ALO, AHI, TLO, RA_HI, RB_HI, MEAN_ERR]
        if self.words == 10:
            self.active.append(MT)
        self.wide_active = [i for i, field in enumerate(self.active) if field in WIDE]
        self.ledger = {
            # Global prompt norm endpoints are available before the header scan.
            "header_bytes": 16 + data.npages * (8 * data.width + 34),
            "raw_bf16_bytes": data.suffix_rows * data.width * 4,
            "coefficient_write_bytes": (max(self.words, 9) * 8 + 2) * data.heads * data.npages,
            "coefficient_read_bytes": 0, "center_read_bytes": 0,
            "selection_bytes": 0, "rankings": 0, "expansion_batches": 0,
            "global_checks": 0, "candidate_passes": 0,
        }
        self.ranks = []

    def expand(self, ids, *, fallback=False):
        if not len(ids):
            return
        if not self.closed[ids].all() or len(np.unique(ids)) != len(ids):
            raise AssertionError("shared pages must be read exactly once")
        d = self.data
        self.reads += int(d.header.counts[ids].sum())
        self.ledger["raw_bf16_bytes"] += 4 * d.width * int(d.header.counts[ids].sum())
        # Seven lanes remove the closed-page terms used by output and stop.
        # Mixed rankings also update nominal T. A and B are only ranking inputs.
        lanes = 8 if self.words == 10 else 7
        self.ledger["coefficient_read_bytes"] += (lanes * 8 + 2) * d.heads * len(ids)
        if self.mode.startswith("tau"):
            self.ledger["selection_bytes"] += d.npages if fallback else 0
        else:
            self.ledger["selection_bytes"] += 5 * len(ids)  # read u32 ID, write masked byte
        self.ledger["expansion_batches"] += 1
        raw_mass, raw_num = d.raw.mass[:, :, ids], d.raw.num[ids]
        if not np.isfinite(raw_mass).all() or not np.isfinite(raw_num).all():
            raise CoefficientRangeError("unrepresentable expanded weight at the shared shift")
        opened_terms = d.coeff[np.ix_(self.active, np.arange(d.heads), ids)]
        self.remaining[self.active] -= exact_sum(opened_terms, d.exponent[:, ids], self.wide_active)
        self.open_mass += exact_sum(raw_mass)
        with np.errstate(over="ignore", invalid="ignore"):
            self.open_num += raw_num.sum(axis=0)
        if not np.isfinite(self.open_num).all():
            raise CoefficientRangeError("aggregate value numerator exceeds binary64")
        self.closed[ids] = False

    def rank(self, initial=False):
        d = self.data
        ids = np.flatnonzero(self.closed)
        # Published selection scores prompt blocks once. The exact local suffix
        # joins the output, all acceptance checks and subsequent mixed rankings.
        prompt_only = initial and self.mode.startswith("tau")
        opened = 0 if prompt_only else self.open_mass[0]
        z = rounded(self.remaining[MA] + opened)
        total = self.remaining[MT] + opened
        scale = np.array([max(0, int(s).bit_length() - 1075) for s in total])
        t = np.array([int(s) / (MASS_UNIT << int(e)) for s, e in zip(total, scale)])
        value_cap = d.header.value_hi.max() if prompt_only else d.vhi
        first = np.ldexp(d.coeff[RA][:, ids] / t[:, None], d.exponent[:, ids] - scale[:, None])
        risk = (first * (value_cap / d.vhi)
                + d.coeff[RB][:, ids] / z[:, None])
        score = risk.max(axis=0)
        order = np.empty(0, dtype=int) if prompt_only else ids[np.lexsort((ids, -score))]
        # Audit independently recomputes geometry from the headers and evaluates
        # Eq. 4 in its normalized form, using direct positive sums of all blocks.
        # This extra pass is an offline check and is billed separately below.
        s, delta = nominal_geometry(d.header, d.q, ids)
        a = np.exp(s - d.shift) * d.header.counts[ids]
        o = np.zeros(d.heads) if prompt_only else (
            d.suffix.mass[0].sum(axis=-1) + d.raw.mass[0][:, ~self.closed].sum(axis=-1))
        risk_ref = direct_risk(a, delta, o, value_cap, d.header.value_hi[ids])
        if not np.allclose(risk, risk_ref, rtol=5e-11, atol=1e-200):
            raise AssertionError("cached scores disagree with fresh normalized Eq. 4")
        order_ref = np.empty(0, dtype=int) if prompt_only else ids[np.lexsort((ids, -risk_ref.max(axis=0)))]
        threshold_diff = sum(np.count_nonzero((score > tau) != (risk_ref.max(axis=0) > tau))
                             for tau in (.01, .1))
        self.ranks.append({
            "at": int((~self.closed).sum()), "remaining": len(ids),
            "direct_order_disagreements": int(np.count_nonzero(order != order_ref)),
            "direct_threshold_disagreements": int(threshold_diff),
            "max_direct_abs": float(np.max(np.abs(risk - risk_ref))),
        })
        self.ledger["coefficient_read_bytes"] += (2 * 8 + 2) * d.heads * len(ids)
        # One-shot needs only a threshold mask (one byte to write and read).
        # Other modes need a compact mask visit, (score, ID) output and sorted-ID handoff.
        # Internal sort traffic and implementation-dependent launches are unpriced.
        self.ledger["selection_bytes"] += 2 * d.npages if prompt_only else d.npages + 16 * len(ids)
        self.ledger["rankings"] += 1
        return order, ids[score > {"tau01": .01, "tau10": .1}.get(self.mode, np.inf)]

    def bounds(self):
        r = self.remaining
        zl = rounded(r[ALO] + self.open_mass[1], down)
        zh = rounded(r[AHI] + self.open_mass[2], up)
        tl = r[TLO] + self.open_mass[1]
        if np.any(zl <= 0) or np.any(tl <= 0):
            raise CoefficientRangeError("underflowed mixed-state denominator")
        # Ratio of arbitrary-width integers, rounded to binary64 just once.
        risk = up(2. * up(up(np.array(r[RA_HI] / tl, dtype=np.float64))
                           + up(rounded(r[RB_HI], up) / zl)))
        return zl, zh, risk

    def candidate(self, charge=True):
        d, ids = self.data, np.flatnonzero(self.closed)
        zl, zh, risk = self.bounds()
        # Both the nominal and the exact representative masses are inside the
        # same tokenwise intervals. Summing their widths bounds the weighted
        # numerator discrepancy, even with the nominal weight inside a box.
        with np.errstate(over="ignore", invalid="ignore"):
            num = self.open_num + d.coeff[MA][:, ids] @ d.header.value[ids]
        if not np.isfinite(num).all():
            raise CoefficientRangeError("mixed value numerator exceeds binary64")
        den = rounded(self.remaining[MA] + self.open_mass[0])
        b = bound_retained(num, den, zl, zh, d.represented_cap, *d.slack)
        residual = up(b.residual_upper + rounded(self.remaining[MEAN_ERR], up))
        bound = up(up(risk + up(residual / zl)) / d.vlo)
        error = np.linalg.norm(b.output - d.dense, axis=1) / d.vscale
        if np.any(error > bound + 1e-12):
            raise AssertionError("dense diagnostic exceeds the issued upper bound")
        if d.reference is not None:
            _, directed = reference_error_bounds(b.output, d.reference)
            if np.any(directed > bound):
                raise AssertionError("independent integer/Decimal dense enclosure exceeds the bound")
            d.directed_candidates += 1
        if charge:
            self.ledger["center_read_bytes"] += 4 * d.width * len(ids)
            self.ledger["coefficient_read_bytes"] += 8 * d.heads * len(ids)
            self.ledger["candidate_passes"] += 1
        return b.output, bound, error

    def can_stop(self):
        self.ledger["global_checks"] += 1
        return np.all(up(self.bounds()[2] / self.data.vlo) <= down(.05))

    def report(self, output, bound, error):
        d = self.data
        bill = sum(v for k, v in self.ledger.items() if k.endswith("_bytes"))
        # At most 2^25 positive terms, each <2^1024 in units of 2^-1074.
        # Ceiling((2098+25)/8)=266, with each unsigned accumulator padded to 272.
        # Charge the seven global bounds/masses plus nominal a and T for reranks,
        # a running output numerator, two full (score, ID) sort buffers and mask.
        narrow = 8
        wide = 3 if self.words == 10 else 2
        wide_bytes = 16 * ceil((2098 + 25 + int(d.exponent.max())) / 128)
        total_bytes = (narrow * 272 + wide * wide_bytes) * d.heads + 8 * d.heads * d.width
        indexing = 1 if self.mode.startswith("tau") else 25
        state_bytes = ((max(9, self.words) * 8 + 2) * d.heads * d.npages
                       + total_bytes + indexing * d.npages)
        return {"opened_blocks": int((~self.closed).sum()), "opened_prompt_rows": self.reads,
                "max_bound": float(max(bound)), "max_dense_error": float(max(error)),
                "issued_per_head": bound.tolist(), "error_per_head": error.tolist(),
                "traffic_bytes": bill, "state_bytes": state_bytes, "resident_totals_bytes": total_bytes,
                "spill_bytes_if_totals_reload_each_batch": 2 * total_bytes * self.ledger["expansion_batches"],
                "ledger": self.ledger,
                "ranks": self.ranks}


class Group:
    def __init__(self, header, q, k, v, prefix, reference=None):
        self.header, self.q = header, q
        self.npages, self.width, self.heads = len(header.counts), v.shape[1], len(q)
        self.suffix_rows = len(k) - prefix
        vl, vh = norm_bounds(v[prefix:])
        self.vlo = max(header.value_lo.max(), vl.max())
        self.vhi = max(header.value_hi.max(), vh.max())
        if self.vlo <= 0 or len(k) >= 2 ** 25 or not 0 < self.suffix_rows <= PAGE:
            raise ValueError("replay requires positive value scale, short exact suffix and <2^25 rows")
        self.vscale = np.linalg.norm(v, axis=1).max()
        self.represented_cap = up(self.vhi + header.value_error.max())
        self.keys, self.values = k, v  # offline backing for hard precision completion
        self.reference, self.directed_candidates = reference, 0
        self.range_failure = None
        try:
            self.coeff, self.shift, self.exponent = make_terms(header, q, k[prefix:], self.vhi)
        except CoefficientRangeError as exc:
            self.range_failure = str(exc)
            self.exponent = np.zeros(1, dtype=int)
            return
        self.initial = exact_sum(self.coeff, self.exponent)
        self.suffix = raw_blocks(q, k[prefix:], v[prefix:], self.shift)
        if not np.isfinite(self.suffix.mass).all() or not np.isfinite(self.suffix.num).all():
            self.range_failure = "unrepresentable exact suffix at the shared shift"
            return
        self.raw = raw_blocks(q, k[:prefix], v[:prefix], self.shift)
        # Allow one batch addition per prompt block and two extra layer sums.
        self.slack = reduction_slack(len(k) + 4 * self.npages + 8, self.npages, self.width)
        self.dense = dense64(q, k, v)
        # Audit only: paper's unrounded mean-score definition evaluated from
        # individual logits in ordinary binary64, independently of FP32 K means.
        rows = (q @ k[:prefix].T) / sqrt(q.shape[1])
        mean = np.pad(rows, ((0,0),(0,-prefix % PAGE))).reshape(self.heads,-1,PAGE).sum(axis=-1) / header.counts
        s, delta = nominal_geometry(header, q, slice(None), mean_scores=mean)
        cap = np.pad(np.linalg.norm(v[:prefix], axis=1), (0,-prefix % PAGE)).reshape(-1,PAGE).max(axis=1)
        self.unrounded_risk = direct_risk(header.counts*np.exp(s-self.shift), delta,
                                           np.zeros(self.heads), cap.max(), cap).max(axis=0)

    def run(self, mode):
        r = Reader(self, mode)
        if self.range_failure is not None:
            return self.precision_completion(r, self.range_failure)
        try:
            return self.run_in_range(r, mode)
        except CoefficientRangeError as exc:
            if hasattr(r, "accepted_before_diagnostic"):
                result, output, diagnostics = r.accepted_before_diagnostic
                result.update(one_shot=None, prefix_checks=diagnostics, skipped_prefix_checks=str(exc))
                return result, output
            return self.precision_completion(r, str(exc))

    def precision_completion(self, reader, reason):
        # Including prior shared reads, reread the complete causal BF16 input.
        # The exact reference uses a new pivot; it does not reuse the overflowing
        # coefficient planes or assume that dense binary64 attention is accurate.
        ref = self.reference or dense_reference_bounds(self.q, self.keys, self.values)
        output = .5 * ref.lower + .5 * ref.upper
        _, bound = reference_error_bounds(output, ref)
        if np.any(bound > down(.05)) or not np.isfinite(bound).all():
            raise ArithmeticError("directed dense precision completion did not certify")
        dense_bytes = len(self.keys) * self.width * 4
        reader.ledger["raw_bf16_bytes"] += dense_bytes
        reader.ledger["global_checks"] += 1
        reader.closed[:] = False
        reader.reads = int(self.header.counts.sum())
        result = reader.report(output, bound, bound)
        result.update(precision_completion=reason, completion_materialized_raw_bytes=dense_bytes,
                      one_shot=None, prefix_checks={})
        return result, output

    def run_in_range(self, r, mode):
        order, selected = r.rank(initial=True)
        before, diagnostics, stopped = None, {}, None
        if mode.startswith("tau"):
            r.expand(selected)
            output, bound, err = r.candidate()
            r.ledger["global_checks"] += 1
            ideal = np.flatnonzero(self.unrounded_risk > (.01 if mode == "tau01" else .1))
            before = {"opened_blocks": len(selected), "opened_prompt_rows": r.reads,
                      "raw_mean_mask_disagreements": len(set(selected) ^ set(ideal)),
                      "bound": float(max(bound)), "error": float(max(err)),
                      "traffic_bytes": sum(v for k, v in r.ledger.items() if k.endswith("_bytes"))}
            if np.any(bound > down(.05)):
                r.expand(np.flatnonzero(r.closed), fallback=True)
                output, bound, err = r.candidate()
                r.ledger["global_checks"] += 1
        else:
            # All policies visit the same cumulative count grid, even for short
            # tails. Ranking caps count the initial pass. Every = each batch.
            checkpoints = [ceil(i * self.npages / 32) for i in range(33)]
            refresh = {"fixed": set(), "two": {16}, "four": {8, 16, 24},
                       "every": set(range(1, 32))}[mode]
            for i, opened in enumerate(checkpoints):
                if i:
                    add = opened - checkpoints[i - 1]
                    r.expand(order[:add])
                    order = order[add:]
                if i in (8, 16, 24, 29):
                    _, b, e = r.candidate(charge=False)
                    total = sum(v for k, v in r.ledger.items() if k.endswith("_bytes"))
                    diagnostics[str(i)] = {
                        "opened_blocks": opened, "opened_prompt_rows": r.reads,
                        "raw_bf16_bytes": r.ledger["raw_bf16_bytes"],
                        "traffic_bytes_if_emit": total + (4 * self.width + 8 * self.heads) * r.closed.sum().item(),
                        "bound": float(max(b)), "error": float(max(e)),
                    }
                if stopped is None and r.can_stop():
                    output, bound, err = r.candidate()
                    if np.all(bound <= down(.05)):
                        stopped = r.report(output, bound, err)
                        stopped["ledger"] = dict(r.ledger)
                        stopped["ranks"] = [dict(item) for item in r.ranks]
                        r.accepted_before_diagnostic = stopped, output, diagnostics
                if stopped is not None and i >= 29:
                    break
                if i in refresh and len(order):
                    new, _ = r.rank()
                    take = checkpoints[i + 1] - opened
                    r.ranks[-1].update({
                        "next_winner_changed": bool(new[0] != order[0]),
                        "next_batch_replacements": len(set(new[:take]) - set(order[:take])),
                        "order_positions_changed": int(np.count_nonzero(order != new)),
                    })
                    order = new
            if stopped is None:
                raise CoefficientRangeError("full expansion requires a new precision pass")
        if np.any(bound > down(.05)) or not np.isfinite(bound).all():
            raise CoefficientRangeError("full expansion requires a new precision pass")
        result = stopped if stopped is not None else r.report(output, bound, err)
        result.update(one_shot=before, prefix_checks=diagnostics)
        return result, output
