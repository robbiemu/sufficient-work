"""Seal consecutive 128-row live BF16 tiles in the reader's current stream."""

import torch
import triton
import triton.language as tl

from fixed_reader import _compact_word_admitted


@triton.jit
def _rint(x):
    return tl.inline_asm_elementwise(
        "cvt.rni.f32.f32 $0, $1;", "=f,f", [x], dtype=tl.float32, is_pure=True, pack=1,
    )


@triton.jit
def _codec(words, HALF: tl.constexpr):
    admitted = _compact_word_admitted(words)
    x = tl.where(admitted, words.to(tl.float32), 0.)
    low, high = tl.min(x, 0), tl.max(x, 0)
    mu = (low + high) * 0.5 + (high - low) * (0.5 / (2 * HALF - 1))
    mu = mu.to(tl.bfloat16, fp_downcast_rounding="rtne").to(tl.float32)
    slope = tl.maximum((mu - low) * (1. / HALF), (high - mu) * (1. / (HALF - 1)))
    slope = slope.to(tl.bfloat16, fp_downcast_rounding="rtne").to(tl.float32)
    mu = _rint(mu * (2. ** 34)) * (2. ** -34)
    slope = _rint(slope * (2. ** 34)) * (2. ** -34)
    good = (tl.abs(mu) <= 65536.) & (slope >= 0.) & (slope <= 131072. / HALF)
    mu, slope = tl.where(good, mu, 0.), tl.where(good, slope, 0.)
    divisor = tl.where(slope == 0., 1., slope)
    quotient = tl.div_rn(x - mu[None, :], divisor[None, :])
    code = tl.minimum(HALF - 1, tl.maximum(-HALF, _rint(quotient))).to(tl.int32)
    bad = (tl.max((~admitted).to(tl.int32), 0) != 0) | ~good
    return mu, slope, code, bad


@triton.jit(do_not_specialize=["Start"])
def _pack(K, V, KM, KS, VM, VS, High, Shared, Scales, Start, C: tl.constexpr):
    tile = Start + tl.program_id(0) // (128 // C)
    col = tl.program_id(0) % (128 // C) * C + tl.arange(0, C)
    at = tile * 16384 + tl.arange(0, 128)[:, None] * 128 + col[None, :]
    km, ks, kc, bad_k = _codec(tl.load(K + at), 512)
    vm, vs, vc, bad_v = _codec(tl.load(V + at), 32)
    header = tile * 128 + col
    tl.store(KM + header, km)
    tl.store(KS + header, ks)
    tl.store(VM + header, vm)
    tl.store(VS + header, vs)
    tl.store(High + at, kc >> 2)
    tl.store(Shared + at, vc * 4 + (kc & 3))
    if tl.max((bad_k | bad_v).to(tl.int32), 0) != 0:
        tl.atomic_max(Scales, float("inf"), sem="relaxed")


@triton.jit
def _residual_interval(x, mu, product):
    # Each directed subtraction encloses the translated difference, including
    # exact cancellations in the presence of a large common offset.
    return tl.inline_asm_elementwise(
        """{
            .reg .f32 l, h;
            sub.rm.f32 l, $2, $3;
            sub.rp.f32 h, $2, $3;
            sub.rm.f32 l, l, $4;
            sub.rp.f32 h, h, $4;
            mov.f32 $0, l;
            mov.f32 $1, h;
        }""", "=f,=f,f,f,f", [x, mu, product],
        dtype=(tl.float32, tl.float32), is_pure=True, pack=1,
    )


@triton.jit
def _upper(squared):
    return tl.sqrt_rn(squared) * (1. + 2. ** -15)


@triton.jit
def _peak_squared(x):
    return tl.max(tl.sum(x * x, 1), 0)


@triton.jit
def _gram(x):
    # Normalize by an exact power of two. Two signed bytes represent each
    # fixed-point entry. All three MMA contractions are exact integers.
    peak = tl.max(tl.max(tl.abs(x), 1), 0)
    exponent = tl.where(peak == 0., 127, peak.to(tl.int32, bitcast=True) >> 23)
    scale = (exponent << 23).to(tl.float32, bitcast=True)
    multiplier = ((254 + 13 - exponent) << 23).to(tl.float32, bitcast=True)
    q = _rint(x * multiplier).to(tl.int32)
    hi = (q + 128) >> 8
    lo = (q - 256 * hi).to(tl.int8)
    hi = hi.to(tl.int8)
    hh = tl.dot(hi, tl.trans(hi), out_dtype=tl.int32)
    hl = tl.dot(hi, tl.trans(lo), out_dtype=tl.int32)
    ll = tl.dot(lo, tl.trans(lo), out_dtype=tl.int32)
    top = 256 * hh + hl + tl.trans(hl)
    gram = top.to(tl.float32) * (2. ** -18) + ll.to(tl.float32) * (2. ** -26)
    return gram, scale


@triton.jit
def _lift(operator, scale):
    # Inner radius covers narrowing the Gram, outer radius quantizing x.
    return scale * ((tl.sqrt_rn(operator + 2. ** -8) + 2. ** -8) * (1. + 2. ** -20))


@triton.jit
def _spectral(x):
    g, s1 = _gram(x)
    g, s2 = _gram(g)
    g, s3 = _gram(g)
    g, s4 = _gram(g)
    end = _upper(tl.sum(tl.sum(g * g, 1), 0))
    return _lift(_lift(_lift(_lift(end, s4), s3), s2), s1)


@triton.jit(do_not_specialize=["Start"])
def _measure(K, V, KM, KS, VM, VS, High, Shared, Geometry, Scales, Start,
             G: tl.constexpr, TIGHT: tl.constexpr):
    # One block per page and operator pair: V, E_K, E_V, C_K, E_K / w.
    page = Start * 4 + tl.program_id(0) // 5
    pair = tl.program_id(0) % 5
    col = tl.arange(0, 128)
    at = page * 4096 + tl.arange(0, 32)[:, None] * 128 + col[None, :]
    header = page // 4 * 128 + col
    shared = tl.load(Shared + at).to(tl.int32)
    if (pair == 0) | (pair == 2):
        mu = tl.load(VM + header).to(tl.float32)
        slope = tl.load(VS + header).to(tl.float32)
        c = (shared >> 2).to(tl.float32)
        words = tl.load(V + at)
    else:
        mu = tl.load(KM + header).to(tl.float32)
        slope = tl.load(KS + header).to(tl.float32)
        c = (4 * tl.load(High + at).to(tl.int32) + (shared & 3)).to(tl.float32)
        words = tl.load(K + at)
    x = tl.where(_compact_word_admitted(words), words.to(tl.float32), 0.)
    product = c * slope[None, :]
    width_peak = tl.full((), 0., tl.float32)
    if pair == 0:
        p = mu[None, :] + product
        upper = _upper(_peak_squared(p))
        affine = (_upper(tl.sum(mu * mu, 0)) + 32. * _upper(tl.sum(slope * slope, 0))) / 128.
        peak = _peak_squared(x)
        lower = tl.sqrt_rn(peak) * (1. - 2. ** -15)
        tau = (lower * 0.05) * (1. + 2. ** -20)
        tl.atomic_max(Scales, tl.maximum(tl.maximum(upper, affine), _upper(peak)), sem="relaxed")
        tl.atomic_max(Scales + 1, lower, sem="relaxed")
        tl.atomic_max(Scales + 2, tau, sem="relaxed")
        matrix = x
    elif pair == 3:
        p = mu[None, :] + product
        proxy = _upper(tl.maximum(_peak_squared(p), tl.sum(mu * mu, 0)))
        tl.store(Geometry + page, proxy)
        tl.store(Geometry + G + page, _upper(_peak_squared(x)))
        matrix = c
    else:
        lo, hi = _residual_interval(x, mu[None, :], product)
        matrix = tl.where(tl.abs(lo) > tl.abs(hi), lo, hi)
        width = hi - lo
        if pair == 4:
            inverse = tl.div_rn(1., tl.maximum(slope, 2. ** -34))
            matrix = matrix * inverse[None, :]
            width = width * inverse[None, :]
        if TIGHT:
            width_peak = tl.max(tl.max(width, 1), 0)
    squared = tl.sum(matrix * matrix, 1)
    row = _upper(tl.max(squared, 0))
    frobenius = _upper(tl.sum(squared, 0))
    operator = tl.minimum(frobenius, 8. * row)
    if TIGHT:
        pad = 64. * width_peak + frobenius * (2. ** -22)
        operator = tl.minimum(operator, (_spectral(matrix) + pad) * (1. + 2. ** -19))
    field = Geometry + (2 + 2 * pair) * G + page
    tl.store(field, row)
    tl.store(field + G, operator)


@triton.jit
def _at(Position, Args, Geometry, Scales, CAPACITY: tl.constexpr, PAGES: tl.constexpr,
        PACK: tl.constexpr, TIGHT: tl.constexpr):
    row = tl.load(Position)
    if (row >= 0) & (row < CAPACITY) & ((row & 127) == 127):
        if PACK:
            _pack(*Args, Scales, row // 128, 8)
        else:
            _measure(*Args, Geometry, Scales, row // 128, PAGES, TIGHT)


def _args(reader):
    return (reader.k, reader.v, reader._km, reader._ks, reader._vm, reader._vs,
            reader._key_hi, reader._shared)


def promote_at(reader, position, *, tight=False):
    """Seal only if the validated, zero-based CUDA position ends a tile.

    The caller keeps the position unchanged through both kernels and
    independently rejects invalid appends. Negative positions are no-ops.
    """
    if (position.numel() != 1 or position.dtype != torch.int32
            or position.device != reader.k.device or not position.is_cuda):
        raise ValueError("expected an int32 CUDA position on the reader's device")
    capacity = min(reader.k.shape[0], reader.v.shape[0], 128 * reader.tiles)
    args = (position, _args(reader), reader.geometry, reader.scales, capacity, reader.pages)
    with torch.cuda.device(reader.k.device):
        _at[(16,)](*args, True, False, num_warps=4, enable_fp_fusion=False)
        _at[(20,)](*args, False, tight, num_warps=4, enable_fp_fusion=False)


def promote(reader, tile, count=1, *, tight=False):
    """Install seals for [tile, tile + count) without changing the live lengths.

    The caller provides resident, contiguous storage and already-written raw
    rows. Serialize writes, promotion, publication and reads on the same CUDA
    stream. Set tight=True to add four INT8 Gram powers per operator.
    See promotion-contract.md for the admissible state and bounds.
    """
    if (not isinstance(tile, int) or not isinstance(count, int) or count < 0
            or not 0 <= tile <= tile + count <= reader.tiles <= 512
            or reader.pages != 4 * reader.tiles
            or (tile + count) * 128 > min(reader.k.shape[0], reader.v.shape[0])):
        raise ValueError("expected consecutive complete tiles inside the reader capacity")
    if not count:
        return
    args = _args(reader)
    with torch.cuda.device(reader.k.device):
        _pack[(count * 16,)](*args, reader.scales, tile, 8, num_warps=4, enable_fp_fusion=False)
        _measure[(count * 20,)](*args, reader.geometry, reader.scales, tile, reader.pages, tight,
                               num_warps=4, enable_fp_fusion=False)
