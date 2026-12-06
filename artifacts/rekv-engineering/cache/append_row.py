"""Append the current BF16 pair and update certified metadata for its open tile."""

import torch
import triton
import triton.language as tl

from fixed_reader import _compact_word_admitted


@triton.jit
def _append(Current, K, V, Geometry, Scales, ROW: tl.constexpr, PAGES: tl.constexpr):
    coord = tl.arange(0, 128)
    keys = tl.load(Current + coord)
    values = tl.load(Current + 128 + coord)
    tl.store(K + ROW * 128 + coord, keys)
    tl.store(V + ROW * 128 + coord, values)

    admitted = _compact_word_admitted(keys) & _compact_word_admitted(values)
    valid = tl.sum((~admitted).to(tl.int32), 0) == 0
    if valid:
        key_f32 = keys.to(tl.float32)
        val_f32 = values.to(tl.float32)
        key_norm = tl.sqrt_rn(tl.sum(key_f32 * key_f32, 0))
        val_norm = tl.sqrt_rn(tl.sum(val_f32 * val_f32, 0))
        key_upper = key_norm * (1. + 0.00006103515625)
        val_upper = val_norm * (1. + 0.00006103515625)
        val_lower = val_norm * (1. - 0.00006103515625)
        page = ROW // 32
        key_page = tl.maximum(tl.load(Geometry + PAGES + page), key_upper)
        val_page = tl.maximum(tl.load(Geometry + 2 * PAGES + page), val_upper)
        u = tl.maximum(tl.load(Scales), val_upper)
        vs = tl.maximum(tl.load(Scales + 1), val_lower)
        tau_up = (vs * 0.05) * (1. + 0.00000095367431640625)
        tl.store(Geometry + page, key_page)
        tl.store(Geometry + PAGES + page, key_page)
        tl.store(Geometry + 2 * PAGES + page, val_page)
        tl.store(Geometry + 3 * PAGES + page, 8. * val_page)
        tl.store(Scales, u)
        tl.store(Scales + 1, vs)
        tl.store(Scales + 2, tau_up)
    else:
        # Preserve raw backing for the checked dense path. An infinite U
        # rejects the compact guard until this seal is rebuilt.
        tl.store(Scales, float("inf"))


def make_append(reader, current):
    """Bind an append to the last visible row of a prepared fixed-capacity view.

    Initially the open-page fields and scales cover all preceding rows and
    the sealed proxies. Use the reader's stream. Repeating the same staged
    input is safe for graph timing and keeps its upper bounds unchanged.
    """
    if (current.shape != (2, 128) or current.dtype != torch.bfloat16
            or current.device != reader.q.device or not current.is_contiguous()
            or reader.rows <= 128 * reader.sealed_tiles):
        raise ValueError("expected a staged CUDA BF16 pair for an unsealed row")

    def launch():
        return _append[(1,)](current, reader.k, reader.v, reader.geometry, reader.scales,
                             reader.rows - 1, reader.pages, num_warps=4,
                             enable_fp_fusion=False)

    return launch
