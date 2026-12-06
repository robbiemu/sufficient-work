"""Resident grouped BF16 attention controls for one decoder position."""

import math

import numpy as np
import torch
from torch.nn.functional import scaled_dot_product_attention
import triton
import triton.language as tl

from exponent_codec import WIDTH, pack_pair, unpack_operand

HEADS = 6
PACKED_TILE_ROWS = 64
RAW_TILE_ROWS = 128
SCORE_SCALE = WIDTH ** -.5
LOG2_E = math.log2(math.e)


@triton.jit
def _read_packed(
    Stream, Directory, Suffix, tile, r, c,
    N: tl.constexpr, P: tl.constexpr, R: tl.constexpr, BITS: tl.constexpr,
):
    if tile < P:
        offset = tl.multiple_of(tl.load(Directory + 2 * tile), 128)
        bias = tl.load(Directory + 2 * tile + 1)
        base = Stream + offset
        if bias >= 0:
            words = R * 128
            groups = words // 32
            group = r[:, None] * 4 + c[None, :] // 32
            lane = c[None, :] % 32
            levels = tl.cast(base + words, tl.pointer_type(tl.uint32))
            code = tl.full((R, 128), 0, tl.uint32)
            escape_mask = tl.full((R, 128), 0xffffffff, tl.uint32)
            for p in tl.static_range(BITS):
                plane = tl.load(levels + p * groups + group)
                code |= ((plane >> lane) & 1) << p
                escape_mask &= plane
            is_escape = code == ((1 << BITS) - 1)
            base_prefix = base + words + 4 * BITS * groups
            prefix = tl.load(tl.cast(base_prefix, tl.pointer_type(tl.uint16)) + group)
            lower_lanes = (tl.full((), 1, tl.uint32) << lane) - 1
            before = escape_mask & lower_lanes
            rank = tl.inline_asm_elementwise(
                "popc.b32 $0, $1;", "=r,r", [before], dtype=tl.uint32, is_pure=True, pack=1,
            )
            exponent = tl.load(base_prefix + 2 * groups + prefix + rank, is_escape, 0)
            exponent = tl.where(is_escape, exponent, bias + code).to(tl.uint16)
            sm = tl.load(base + r[:, None] * 128 + c[None, :]).to(tl.uint16)
            word = (sm & 127) | ((sm & 128) << 8) | (exponent << 7)
            result = word.to(tl.uint16).to(tl.bfloat16, bitcast=True)
        else:
            raw = tl.cast(base, tl.pointer_type(tl.bfloat16))
            result = tl.load(raw + r[:, None] * 128 + c[None, :])
    else:
        index = tile * R + r
        tail_index = (tile - P) * R + r
        result = tl.load(Suffix + tail_index[:, None] * 128 + c[None, :],
                         (index < N)[:, None], 0)
    return result


@triton.jit
def _read_raw(Operand, row, c, N: tl.constexpr):
    return tl.load(Operand + row[:, None] * 128 + c[None, :], (row < N)[:, None], 0)


@triton.jit
def _split_kv(
    Q, K, V, KStream, KDir, VStream, VDir, Mx, Mass, Num,
    N: tl.constexpr, P: tl.constexpr, T: tl.constexpr, R: tl.constexpr,
    BITS: tl.constexpr, SCALE: tl.constexpr, EXP_SCALE: tl.constexpr,
):
    tile = tl.program_id(0)
    r = tl.arange(0, R)
    row = tile * R + r
    c = tl.arange(0, 128)
    h = tl.arange(0, 16)
    q = tl.load(Q + h[:, None] * 128 + c[None, :], (h < 6)[:, None], 0)

    if BITS:
        k = _read_packed(KStream, KDir, K, tile, r, c, N, P, R, BITS)
    else:
        k = _read_raw(K, row, c, N)
    scores = tl.dot(q, tl.trans(k), out_dtype=tl.float32)
    scores = tl.where(row[None, :] < N, scores * SCALE, -float("inf"))
    mx = tl.max(scores, axis=1)
    weights = tl.exp2((scores - mx[:, None]) * EXP_SCALE)
    mass = tl.sum(weights, axis=1)
    weights_bf16 = weights.to(tl.bfloat16)

    if BITS:
        v = _read_packed(VStream, VDir, V, tile, r, c, N, P, R, BITS)
    else:
        v = _read_raw(V, row, c, N)
    num = tl.dot(weights_bf16, v, out_dtype=tl.float32)
    at = h * T + tile
    tl.store(Mx + at, mx, h < 6)
    tl.store(Mass + at, mass, h < 6)
    tl.store(Num + at[:, None] * 128 + c[None, :], num, (h < 6)[:, None])


@triton.jit
def _merge_splits(
    Mx, Mass, Num, Y,
    T: tl.constexpr, RT: tl.constexpr, CHANS: tl.constexpr, EXP_SCALE: tl.constexpr,
):
    head = tl.program_id(0)
    chan = tl.program_id(1) * CHANS + tl.arange(0, CHANS)
    tile = tl.arange(0, RT)
    at = head * T + tile
    m = tl.load(Mx + at, tile < T, -float("inf"))
    top = tl.max(m, axis=0)
    scale = tl.exp2((m - top) * EXP_SCALE)
    mass = tl.load(Mass + at, tile < T, 0)
    num = tl.load(Num + at[:, None] * 128 + chan[None, :], (tile < T)[:, None], 0)
    z = tl.sum(scale * mass, axis=0)
    total = tl.sum(scale[:, None] * num, axis=0)
    tl.store(Y + head * 128 + chan, total / z)


@triton.jit
def _unpack_tile(
    KStream, KDir, KSuffix, VStream, VDir, VSuffix, KDecoded, VDecoded,
    N: tl.constexpr, P: tl.constexpr, R: tl.constexpr, BITS: tl.constexpr,
):
    tile = tl.program_id(0)
    r = tl.arange(0, R)
    c = tl.arange(0, 128)
    if tl.program_id(1) == 0:
        word = _read_packed(KStream, KDir, KSuffix, tile, r, c, N, P, R, BITS)
        out = KDecoded
    else:
        word = _read_packed(VStream, VDir, VSuffix, tile, r, c, N, P, R, BITS)
        out = VDecoded
    row = tile * R + r
    tl.store(out + row[:, None] * 128 + c[None, :], word, (row < N)[:, None])


@triton.jit
def _append_pair(Source, K, V, BEFORE: tl.constexpr):
    c = tl.arange(0, 128)
    k = tl.load(Source + c)
    v = tl.load(Source + 128 + c)
    tl.store(K + BEFORE * 128 + c, k)
    tl.store(V + BEFORE * 128 + c, v)


def device_bf16(word_array, device):
    data = np.ascontiguousarray(word_array).view(np.int16)
    return torch.from_numpy(data).view(torch.bfloat16).to(device)


def bf16_words(tensor):
    if tensor.dtype != torch.bfloat16 or tensor.numel() != HEADS * WIDTH:
        raise ValueError("expected one BF16 vector for each of six query heads")
    return tensor.reshape(HEADS, WIDTH).view(torch.int16).cpu().numpy().view(np.uint16).copy()


class Controls:
    """Allocate resident buffers once. Use a forced Flash SDPA context for native calls."""

    def __init__(self, q, k, v, sealed_rows, packed_bits, tile_rows, raw_tile_rows, warps, dense_tensors):
        if (q.shape != (HEADS, WIDTH) or q.dtype != np.uint16 or k.shape != v.shape or
                k.ndim != 2 or k.shape[1] != WIDTH or len(k) < 1 or
                k.dtype != np.uint16 or v.dtype != np.uint16 or not 0 <= sealed_rows <= len(k)):
            raise ValueError("expected one BF16 grouped query and two matching token-major caches")
        if raw_tile_rows not in (64, 128, 256) or warps not in (4, 8):
            raise ValueError("unsupported split-K launch layout")
        self.words = (q, k, v)
        self.rows = len(k)
        self.bits = packed_bits
        self.tile_rows = tile_rows
        self.raw_tile_rows = raw_tile_rows
        self.warps = warps
        self.tiles = triton.cdiv(self.rows, tile_rows)
        self.raw_tiles = triton.cdiv(self.rows, raw_tile_rows)
        # The live append is always distinct from sealed storage.
        self.packed = pack_pair(k, v, min(sealed_rows, self.rows - 1), tile_rows, packed_bits)
        self.records = len(self.packed[0].directory)
        if dense_tensors is None:
            device = torch.device("cuda")
            dense_tensors = tuple(device_bf16(x, device) for x in self.words)
        self.q, self.k, self.v = dense_tensors
        device = self.q.device
        if device.type != "cuda" or any(
            t.dtype != torch.bfloat16 or t.device != device or t.shape != w.shape or not t.is_contiguous()
            for t, w in zip(dense_tensors, self.words)
        ):
            raise ValueError("expected shared contiguous CUDA BF16 tensors matching capture geometry")

        def upload(operand):
            return (
                torch.from_numpy(operand.stream).to(device),
                torch.from_numpy(operand.directory).to(device),
                device_bf16(operand.suffix, device),
            )
        self.k_stream, self.k_dir, self.k_suffix = upload(self.packed[0])
        self.v_stream, self.v_dir, self.v_suffix = upload(self.packed[1])
        self.current = device_bf16(np.stack((k[-1], v[-1])), device)
        self.k_decoded, self.v_decoded = (torch.empty_like(x) for x in (self.k, self.v))
        self.q4 = self.q[None, :, None, :]
        self.k4 = self.k[None, None, :, :]
        self.v4 = self.v[None, None, :, :]
        self.k_decoded4 = self.k_decoded[None, None, :, :]
        self.v_decoded4 = self.v_decoded[None, None, :, :]

        shape = (HEADS, max(self.tiles, self.raw_tiles))
        f32 = dict(device=device, dtype=torch.float32)
        self.mx = torch.empty(shape, **f32)
        self.mass = torch.empty(shape, **f32)
        self.num = torch.empty((*shape, WIDTH), **f32)
        self.out = torch.empty_like(self.q)

    def flash(self):
        return scaled_dot_product_attention(self.q4, self.k4, self.v4, dropout_p=0.,
                                            is_causal=False, enable_gqa=True)

    def append(self):
        _append_pair[(1,)](self.current, self.k, self.v, self.rows - 1, num_warps=1)

    def append_packed(self):
        _append_pair[(1,)](self.current, self.k_suffix, self.v_suffix,
                           self.rows - self.records * self.tile_rows - 1, num_warps=1)

    def _split(self, packed, tile_rows, tiles):
        k, v = (self.k_suffix, self.v_suffix) if packed else (self.k, self.v)
        _split_kv[(tiles,)](
            self.q, k, v, self.k_stream, self.k_dir, self.v_stream, self.v_dir,
            self.mx, self.mass, self.num, self.rows, self.records, tiles,
            tile_rows, self.bits if packed else 0, SCORE_SCALE, LOG2_E,
            num_warps=self.warps, num_stages=1,
        )
        channels = 8
        _merge_splits[(HEADS, WIDTH // channels)](
            self.mx, self.mass, self.num, self.out,
            tiles, triton.next_power_of_2(tiles), channels, LOG2_E, num_warps=4,
        )
        return self.out

    def split_raw(self):
        return self._split(False, self.raw_tile_rows, self.raw_tiles)

    def packed_fused(self):
        return self._split(True, self.tile_rows, self.tiles)

    def unpack(self):
        _unpack_tile[(self.tiles, 2)](
            self.k_stream, self.k_dir, self.k_suffix, self.v_stream, self.v_dir, self.v_suffix,
            self.k_decoded, self.v_decoded, self.rows, self.records, self.tile_rows, self.bits,
            num_warps=self.warps,
        )

    def packed_flash(self):
        self.unpack()
        return scaled_dot_product_attention(self.q4, self.k_decoded4, self.v_decoded4,
                                            dropout_p=0., is_causal=False, enable_gqa=True)

    def calls(self, include_append=False):
        arms = {
            "flash": (self.flash, self.append),
            "split_raw": (self.split_raw, self.append),
            "packed_fused": (self.packed_fused, self.append_packed),
            "packed_flash": (self.packed_flash, self.append_packed),
        }

        def with_append(read, append):
            def step():
                append()
                return read()
            return step

        return {name: with_append(*pair) if include_append else pair[0] for name, pair in arms.items()}

    def verify_words(self):
        q, k, v = self.words
        for target in ((self.k, self.v), (self.k_suffix, self.v_suffix)):
            for dest, source in zip(target, self.current):
                dest[-1].view(torch.int16).copy_(~source.view(torch.int16))
        self.append()
        self.append_packed()
        self.unpack()
        for want, original, decoded, packed in zip((k, v), (self.k, self.v),
                                                  (self.k_decoded, self.v_decoded), self.packed):
            if not np.array_equal(want, unpack_operand(packed)):
                raise ArithmeticError("host packed K/V changed BF16 input words")
            gpu = decoded.view(torch.int16).cpu().numpy().view(np.uint16)
            if not np.array_equal(want, gpu) or not torch.equal(
                    decoded.view(torch.int16), original.view(torch.int16)):
                raise ArithmeticError("GPU packed K/V changed BF16 input words")
        if not np.array_equal(q, bf16_words(self.q)):
            raise ArithmeticError("GPU control changed BF16 query words")
        words = {name: bf16_words(call()) for name, call in self.calls().items()}
        if not np.array_equal(words["flash"], words["packed_flash"]):
            raise ArithmeticError("word-exact decode followed by Flash differs from resident Flash")
        matched = (words["split_raw"] if self.tile_rows == self.raw_tile_rows else
                   bf16_words(self._split(False, self.tile_rows, self.tiles)))
        self.matched_raw_word_differences = int(np.count_nonzero(words["packed_fused"] != matched))
        return words

    def ledger(self):
        kv_bytes = 4 * self.rows * WIDTH
        packed = dict(zip(("k", "v"), (part.ledger() for part in self.packed)))
        packed_bytes = sum(x["resident_bytes"] for x in packed.values())

        def split_workspace(tiles, tile_rows, operand_bytes):
            temporary = HEADS * tiles * (2 + WIDTH) * 4
            # Each channel block rereads the scalar mass and pivot operands.
            logical_reads = HEADS * tiles * (2 * (WIDTH // 8) + WIDTH) * 4
            return {
                "rows_per_split": tile_rows,
                "represented_kv_read_bytes": operand_bytes,
                "split_workspace_write_bytes": temporary,
                "split_workspace_read_bytes_one_read_per_operand": temporary,
                "split_workspace_logical_read_bytes": logical_reads,
            }

        return {
            "rows": self.rows,
            "query_heads": HEADS,
            "kv_heads": 1,
            "width": WIDTH,
            "packed_prefix_rows": self.records * self.tile_rows,
            "raw_suffix_rows": self.rows - self.records * self.tile_rows,
            "query_bytes": self.q.numel() * self.q.element_size(),
            "return_bytes": self.out.numel() * self.out.element_size(),
            "append_pair_read_bytes": 4 * WIDTH,
            "append_pair_write_bytes": 4 * WIDTH,
            "full_raw_kv_bytes": kv_bytes,
            "packed_format": packed,
            "packed_resident_kv_bytes": packed_bytes,
            "packed_to_raw_resident_kv_ratio": packed_bytes / kv_bytes,
            "split_raw": split_workspace(self.raw_tiles, self.raw_tile_rows, kv_bytes),
            "packed_fused": split_workspace(self.tiles, self.tile_rows, packed_bytes),
            "packed_flash": {
                "represented_kv_read_bytes": packed_bytes,
                "raw_scratch_write_bytes": kv_bytes,
                "native_flash_raw_scratch_read_bytes_one_read": kv_bytes,
            },
            "measured_dram_bytes": None,
        }


def make_controls(q_words, k_words, v_words, sealed_rows, *, dense_tensors=None,
                  packed_bits=3, tile_rows=PACKED_TILE_ROWS, raw_tile_rows=RAW_TILE_ROWS, warps=4):
    return Controls(q_words, k_words, v_words, sealed_rows, packed_bits, tile_rows,
                    raw_tile_rows, warps, dense_tensors)
