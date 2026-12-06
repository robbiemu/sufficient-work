"""Experimental query scaling and tighter key bounds for the K10/V6 producer."""

from inspect import getclosurevars

import triton
import triton.language as tl

from fixed_reader import EXPSCALE, HEADS, SCALE, FixedReader, _packed, _suffix
from parallel_reader import ParallelReader


_packed_step = getclosurevars(_packed.fn).nonlocals["packed_step"]
_helpers = getclosurevars(_packed_step.fn).nonlocals
_exp_weight = _helpers["exp_weight"]
_from_mma_rows = _helpers["from_mma_rows"]
_guard_original = _helpers["page_guard"]
_pair_even_odd = _helpers["pair_even_odd"]
_pairwise64 = _helpers["pairwise64"]
_query_radius = _helpers["query_radius"]
_round_i32 = _helpers["round_i32"]
_signed_planes = _helpers["signed_planes"]


@triton.jit
def _guard(Geometry, tile, q_factor, residual_factor, projected, w, ideal_w,
           G: tl.constexpr, SLOPE: tl.constexpr, WIDER: tl.constexpr):
    page = tile * 4 + tl.arange(0, 4)
    key_max = tl.load(Geometry + page)
    rk_row = tl.load(Geometry + 4 * G + page)
    rk_op = tl.load(Geometry + 5 * G + page)
    rv_row = tl.load(Geometry + 6 * G + page)
    rv_op = tl.load(Geometry + 7 * G + page)
    code_row = tl.load(Geometry + 8 * G + page)
    code_op = tl.load(Geometry + 9 * G + page)
    value_row = tl.load(Geometry + 2 * G + page)
    value_op = tl.load(Geometry + 3 * G + page)

    key_row = q_factor[:, None] * rk_row[None, :]
    key_op = q_factor[:, None] * rk_op[None, :]
    if SLOPE:
        scaled_row = tl.load(Geometry + 10 * G + page)
        scaled_op = tl.load(Geometry + 11 * G + page)
        key_row = tl.minimum(key_row, projected[:, None] * scaled_row[None, :])
        key_op = tl.minimum(key_op, projected[:, None] * scaled_op[None, :])

    score = 0.00000095367431640625 * q_factor[:, None] * key_max[None, :]
    pad = 8.271806125530277e-25
    inflate = 1.00006103515625
    d = inflate * (key_row + residual_factor[:, None] * code_row[None, :] + score + pad)
    D = inflate * (key_op + residual_factor[:, None] * code_op[None, :] + 5.656854249492381 * score + pad)
    if WIDER:
        limit = 2.
        dh = tl.minimum(d, limit)
        quadratic = tl.where(dh <= 1., .25, .3333333432674408)
    else:
        limit = 1.
        dh = tl.minimum(d, limit)
        quadratic = .25
    f = 1. + dh * (.5 + quadratic * dh)
    F = dh * f

    weights = w.reshape((8, 4, 32))
    differences = tl.abs(w - ideal_w).reshape((8, 4, 32))
    m = tl.sum(weights, 2)
    er = (1. + F) * (1.0001220703125 * tl.sum(differences, 2)
                     + 0.0001220703125 * m + 2.710505431213761e-20)
    moment = tl.sqrt_rn(tl.sum(weights * weights, 2) + 1.504632769052528e-36)
    high = tl.max(weights, 2)
    bb = tl.minimum(m * F, f * D * moment)
    av = tl.minimum(m * rv_row[None, :], moment * rv_op[None, :])
    ak = tl.minimum(bb * value_row[None, :], tl.minimum(value_op[None, :] * F * moment,
                                                       value_op[None, :] * f * D * high))
    aa = (av + ak + value_row[None, :] * er + 2.7755575615628914e-17) * 1.00048828125
    bb = (bb + er + 2.7755575615628914e-17) * 1.00048828125
    unsafe = tl.sum((d > limit).to(tl.int32), 1) > 0
    return (tl.where(unsafe, float("inf"), tl.sum(aa, 1)),
            tl.where(unsafe, float("inf"), tl.sum(bb, 1)))


@triton.jit
def _produce(Q, KHigh, Shared, KeyMid, KeyStep, ValMid, ValStep, Geometry, Pivots, Mass,
             Num, NumNorm, BoundA, BoundB, Opened, DotTape, WeightTape, NumTape,
             T: tl.constexpr, G: tl.constexpr, SCALE: tl.constexpr, ES: tl.constexpr,
             RECIPROCAL: tl.constexpr, SLOPE: tl.constexpr, WIDER: tl.constexpr, RECORD: tl.constexpr):
    tile = tl.program_id(0)
    i = tl.arange(0, 128)
    j = tl.arange(0, 128)
    h = tl.arange(0, 8)
    mask = h < 6
    q = tl.load(Q + h[:, None] * 128 + j[None, :], mask[:, None], 0).to(tl.float32)
    km = tl.load(KeyMid + tile * 128 + j).to(tl.float32)
    ks = tl.load(KeyStep + tile * 128 + j).to(tl.float32)
    effective_q = q * ks[None, :]
    step = tl.maximum(tl.max(tl.abs(effective_q), 1) * (1. / 32512.), 8.271806125530277e-25)
    if RECIPROCAL:
        q_code = effective_q * tl.div_rn(1., step)[:, None]
    else:
        q_code = tl.div_rn(effective_q, step[:, None])
    qi = _round_i32(tl.minimum(tl.maximum(q_code, -32512.), 32512.))
    qrows = _signed_planes(qi, 128)
    cell = (tile * 128 + i[:, None]) * 128 + j[None, :]
    kh = tl.load(KHigh + cell)
    shared = tl.load(Shared + cell)
    high = tl.dot(qrows, tl.trans(kh), out_dtype=tl.int32)
    low = tl.dot(qrows, tl.trans((shared & 3).to(tl.int8)), out_dtype=tl.int32)
    dots = _from_mma_rows(4 * high + low, 128)
    bias = _pairwise64(_pair_even_odd(q * km[None, :], 8, 64), 8)
    score = tl.fma(step[:, None], dots.to(tl.float32), bias[:, None]) * SCALE
    pivot = tl.max(score, 1)
    ideal_w = _exp_weight(score - pivot[:, None], ES) * 32512.
    wi = _round_i32(tl.minimum(tl.maximum(ideal_w, 0.), 32512.))
    mass = tl.sum(wi, 1).to(tl.float32)
    vc = (shared.to(tl.int16) >> 2).to(tl.int8)
    int_num = _from_mma_rows(tl.dot(_signed_planes(wi, 128), vc, out_dtype=tl.int32), 128)
    vm = tl.load(ValMid + tile * 128 + j).to(tl.float32)
    vs = tl.load(ValStep + tile * 128 + j).to(tl.float32)
    num = tl.fma(int_num.to(tl.float32), vs[None, :], mass[:, None] * vm[None, :])

    q_factor = _query_radius(tl.sum(q * q, 1), SCALE)
    residual = tl.fma(-step[:, None], qi.to(tl.float32), effective_q)
    residual_factor = _query_radius(tl.sum(residual * residual, 1), SCALE)
    if SLOPE or WIDER:
        projected = tl.full((8,), 0., tl.float32)
        if SLOPE:
            floor = 5.820766091346741e-11
            p = tl.where(ks[None, :] >= floor, effective_q, q * floor)
            projected = _query_radius(tl.sum(p * p, 1), SCALE)
        aa, bb = _guard(Geometry, tile, q_factor, residual_factor, projected,
                        wi.to(tl.float32), ideal_w, G, SLOPE, WIDER)
    else:
        aa, bb = _guard_original(Geometry, tile, q_factor, residual_factor, wi.to(tl.float32),
                                 ideal_w, 8, G, False, True)
    nn = tl.sqrt_rn(tl.sum(num * num, 1) + 7.703719777548943e-34) * 1.00048828125

    at = h * T + tile
    tl.store(Pivots + at, pivot, mask)
    tl.store(Mass + at, mass, mask)
    tl.store(Num + at[:, None] * 128 + j[None, :], num, mask[:, None])
    tl.store(NumNorm + at, nn, mask)
    tl.store(BoundA + at, aa, mask)
    tl.store(BoundB + at, bb, mask)
    tl.store(Opened + tile, 0)
    if RECORD:
        tl.store(DotTape + at[:, None] * 128 + i[None, :], dots, mask[:, None])
        tl.store(WeightTape + at[:, None] * 128 + i[None, :], wi, mask[:, None])
        tl.store(NumTape + at[:, None] * 128 + j[None, :], int_num, mask[:, None])


class _PackedVariant:
    """Compile a reciprocal, slope guard or wider guard only when requested.

    With `slope=True`, geometry rows 10 and 11 hold the respective outward
    row and operator norm bounds of the key residual divided channel-wise by
    max(key slope, 2**-34). The operator field is clamped by eight times
    its row field. The inherited first ten fields retain their meanings.
    """

    def __init__(self, capture, *, reciprocal=False, slope=False, wider=False, **kwargs):
        if slope and capture.metadata.shape[0] < 12:
            raise ValueError("slope variant requires two outward-bounded geometry fields")
        super().__init__(capture, **kwargs)
        self.packed_options = (reciprocal, slope, wider)

    def _launch_producers(self, record=False):
        if not any(self.packed_options):
            return super()._launch_producers(record)
        t, p, g = self.tiles, self.sealed_tiles, self.pages
        packed = _produce[(p,)](
            self.q, self._key_hi, self._shared, self._km, self._ks, self._vm, self._vs, self.geometry,
            self._mx, self._z, self._num, self._norm, self._a, self._b, self._opened, *self._tape,
            t, g, SCALE, EXPSCALE, *self.packed_options, record,
            num_warps=self.warps, num_stages=1, enable_fp_fusion=False,
        )
        suffix = None
        if t > p:
            suffix = _suffix[(HEADS, t - p)](
                *self._restore_args, self.rows, p, t, g, SCALE, EXPSCALE, True, True,
                num_warps=self.raw_warps, num_stages=1, enable_fp_fusion=False,
            )
        return packed, suffix


class PackedVariantReader(_PackedVariant, ParallelReader):
    """Run the optional packed guard with a frozen parallel repair schedule."""


class PackedVariantSequentialReader(_PackedVariant, FixedReader):
    """Run the optional packed guard with fixed or refreshed sequential checks."""
