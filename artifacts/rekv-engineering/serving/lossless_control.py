"""Graphable attention with a word-exact lossless prefix and a raw suffix."""

from pathlib import Path
import sys

import numpy as np
import torch
import triton
import triton.language as tl

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "controls"))

from exponent_codec import pack_pair
from packed_exact import HEADS, LOG2_E, PACKED_TILE_ROWS, SCORE_SCALE, WIDTH, _merge_splits, _split_kv, _unpack_tile


PACKED_BITS = 3


@triton.jit
def _visible_rows(Position, START: tl.constexpr, CAPACITY: tl.constexpr):
    row = tl.load(Position)
    return tl.where((row >= START) & (row < CAPACITY), row + 1, 0).to(tl.int32)


@triton.jit
def _append_suffix(Key, Value, K, V, Position, START: tl.constexpr,
                   CAPACITY: tl.constexpr, PREFIX: tl.constexpr):
    n = _visible_rows(Position, START, CAPACITY)
    if n > 0:
        c = tl.arange(0, 128)
        index = (n - 1 - PREFIX) * 128 + c
        tl.store(K + index, tl.load(Key + c))
        tl.store(V + index, tl.load(Value + c))


@triton.jit
def _split_visible(Q, K, V, KStream, KDir, VStream, VDir, Pivot, Mass, Num, Position,
                   START: tl.constexpr, CAPACITY: tl.constexpr, P: tl.constexpr,
                   R: tl.constexpr, BITS: tl.constexpr, SCALE: tl.constexpr, E: tl.constexpr):
    n = _visible_rows(Position, START, CAPACITY)
    tiles = tl.cdiv(n, R)
    if tl.program_id(0) < tiles:
        _split_kv(Q, K, V, KStream, KDir, VStream, VDir, Pivot, Mass, Num,
                  n, P, tiles, R, BITS, SCALE, E)


@triton.jit
def _merge_visible(Pivot, Mass, Num, Out, Position, START: tl.constexpr,
                   CAPACITY: tl.constexpr, R: tl.constexpr, BLOCK: tl.constexpr, E: tl.constexpr):
    n = _visible_rows(Position, START, CAPACITY)
    if n > 0:
        _merge_splits(Pivot, Mass, Num, Out, tl.cdiv(n, R), BLOCK, 8, E)
    else:
        h = tl.program_id(0)
        c = tl.program_id(1) * 8 + tl.arange(0, 8)
        tl.store(Out + h * 128 + c, float("nan"))


class LosslessGroup:
    """One growing BF16 cache with all complete prefill records packed once.

    Supply successive absolute positions in a CUDA integer scalar. Keep the
    inputs and reusable output on one ordered stream. Eager calls and graph
    replays read the same position tensor. An out-of-range position returns
    NaNs and leaves the cache intact.
    """

    def __init__(self, k, v, capacity):
        if (not isinstance(capacity, int) or not 1 <= capacity <= 65536
                or k.ndim != 2 or k.shape[1] != WIDTH or len(k) > capacity
                or v.shape != k.shape or not k.is_cuda or v.device != k.device
                or k.dtype != torch.bfloat16 or v.dtype != torch.bfloat16):
            raise ValueError("expected CUDA BF16 [n,128] K/V and 1 <= capacity <= 65536")
        self.device = k.device
        self.initial_rows, self.capacity = len(k), capacity
        self.records = len(k) // PACKED_TILE_ROWS
        self.prefix_rows = self.records * PACKED_TILE_ROWS

        words = [x.detach().cpu().contiguous().view(torch.int16).numpy().view(np.uint16) for x in (k, v)]
        if len(k) == self.prefix_rows:
            # The fixed-position codec reserves a raw row after the packed prefix.
            # Its placeholder here is discarded, since all prefill rows are immutable.
            words = [np.pad(x, ((0, 1), (0, 0))) for x in words]
        packed = pack_pair(*words, self.prefix_rows, PACKED_TILE_ROWS, PACKED_BITS)

        def upload(part, operand):
            suffix = operand.new_empty((capacity - self.prefix_rows, WIDTH))
            suffix[:len(operand) - self.prefix_rows].copy_(operand[self.prefix_rows:])
            return torch.from_numpy(part.stream).to(self.device), torch.from_numpy(part.directory).to(self.device), suffix

        self.k_stream, self.k_dir, self.k_suffix = upload(packed[0], k)
        self.v_stream, self.v_dir, self.v_suffix = upload(packed[1], v)
        if len(k):
            decoded = [x.new_empty(x.shape) for x in (k, v)]
            with torch.cuda.device(self.device):
                _unpack_tile[(triton.cdiv(len(k), PACKED_TILE_ROWS), 2)](
                    self.k_stream, self.k_dir, self.k_suffix, self.v_stream, self.v_dir, self.v_suffix,
                    *decoded, len(k), self.records, PACKED_TILE_ROWS, PACKED_BITS, num_warps=4,
                )
            if any(not torch.equal(x.view(torch.int16), original.contiguous().view(torch.int16))
                   for x, original in zip(decoded, (k, v))):
                raise ArithmeticError("GPU lossless prefix or raw suffix changed BF16 words")

        self.tiles = triton.cdiv(capacity, PACKED_TILE_ROWS)
        self.block = triton.next_power_of_2(self.tiles)
        split_heads = HEADS * self.tiles
        self._scratch = tuple(k.new_empty(shape, dtype=torch.float32) for shape in
                              ((split_heads,), (split_heads,), (split_heads, WIDTH)))
        self.out = k.new_empty((HEADS, WIDTH))

    def step(self, q, k_row, v_row, position, graphed):
        if any(x.shape != shape or x.dtype != torch.bfloat16 or x.device != self.device
               or not x.is_contiguous()
               for x, shape in ((q, (HEADS, WIDTH)), (k_row, (WIDTH,)), (v_row, (WIDTH,)))):
            raise ValueError("expected contiguous CUDA BF16 query and current KV rows")
        if (position.device != self.device or position.numel() != 1
                or position.dtype not in (torch.int32, torch.int64)):
            raise ValueError("expected a CUDA integer position on the group's device")
        bounds = self.initial_rows, self.capacity
        with torch.cuda.device(self.device):
            _append_suffix[(1,)](k_row, v_row, self.k_suffix, self.v_suffix, position,
                                 *bounds, self.prefix_rows, num_warps=1)
            _split_visible[(self.tiles,)](
                q, self.k_suffix, self.v_suffix, self.k_stream, self.k_dir, self.v_stream, self.v_dir,
                *self._scratch, position, *bounds, self.records, PACKED_TILE_ROWS, PACKED_BITS,
                SCORE_SCALE, LOG2_E, num_warps=4, num_stages=1,
            )
            _merge_visible[(HEADS, WIDTH // 8)](
                *self._scratch, self.out, position, *bounds, PACKED_TILE_ROWS, self.block, LOG2_E,
                num_warps=4,
            )
        return self.out
