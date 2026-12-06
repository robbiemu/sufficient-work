"""One growing BF16 KV group with eight-way repair and checked dense completion."""

from pathlib import Path
import sys

import torch
import triton
import triton.language as tl

HERE = Path(__file__).resolve().parent
for path in (HERE, HERE.parent / "device", HERE.parent / "arithmetic"):
    sys.path.insert(0, str(path))

from dense_limited import _tile as _dense_tile
from dense_triton import _merge as _dense_merge
from fixed_reader import EXPSCALE, HEADS, PASS, SCALE, WIDTH, _check, _compact_word_admitted, _merge, _suffix
from packed_variants import _produce
from parallel_reader import _restore_wave
from promotion import promote, promote_at


@triton.jit(do_not_specialize=["row", "stop"])
def _raw_page(Key, Value, K, V, Geometry, Scales, Cursor, row, stop,
              G: tl.constexpr, APPEND: tl.constexpr):
    """Initialize one raw page per CTA, or add one pair to its current page."""
    col = tl.arange(0, 128)
    page = row // 32 + tl.program_id(0)
    if APPEND:
        key, val = tl.load(Key + col), tl.load(Value + col)
        tl.store(K + row * 128 + col, key)
        tl.store(V + row * 128 + col, val)
        keys, values = key[None, :], val[None, :]
    else:
        i = page * 32 + tl.arange(0, 32)
        at = i[:, None] * 128 + col[None, :]
        keys = tl.load(K + at, i[:, None] < stop, 0.)
        values = tl.load(V + at, i[:, None] < stop, 0.)

    valid = _compact_word_admitted(keys) & _compact_word_admitted(values)
    bad = tl.max(tl.max((~valid).to(tl.int32), 1), 0) != 0
    k = tl.where(valid, keys.to(tl.float32), 0.)
    v = tl.where(valid, values.to(tl.float32), 0.)
    # Same outward margins and operator bound as cache/append_row.py.
    kn = tl.max(tl.sqrt_rn(tl.sum(k * k, 1)), 0)
    vn = tl.max(tl.sqrt_rn(tl.sum(v * v, 1)), 0)
    ku = kn * (1. + 0.00006103515625)
    vu = vn * (1. + 0.00006103515625)
    vl = vn * (1. - 0.00006103515625)
    u = tl.where(bad, float("inf"), vu)
    tau = (vl * 0.05) * (1. + 0.00000095367431640625)
    if APPEND:
        ku = tl.maximum(ku, tl.load(Geometry + G + page))
        vu = tl.maximum(vu, tl.load(Geometry + 2 * G + page))
        tl.store(Scales, tl.maximum(tl.load(Scales), u))
        tl.store(Scales + 1, tl.maximum(tl.load(Scales + 1), vl))
        tl.store(Scales + 2, tl.maximum(tl.load(Scales + 2), tau))
        tl.store(Cursor, row + 1)
    else:
        tl.atomic_max(Scales, u)
        tl.atomic_max(Scales + 1, vl)
        tl.atomic_max(Scales + 2, tau)
    tl.store(Geometry + page, ku)
    tl.store(Geometry + G + page, ku)
    tl.store(Geometry + 2 * G + page, vu)
    tl.store(Geometry + 3 * G + page, 8. * vu)


@triton.jit
def _reject_compact(Plan, Selected, Initial, Compact, Checks):
    h = tl.arange(0, 8)
    tl.store(Initial + h, float("inf"), h < 6)
    tl.store(Compact + h, float("inf"), h < 6)
    tl.store(Plan + h, -1)
    tl.store(Selected + h, -1)
    tl.store(Checks, 0)


@triton.jit(do_not_specialize=["delay", "prefix"])
def _append_at(Key, Value, K, V, Geometry, Scales, Cursor, Position, Active, Status,
               delay, prefix, CAPACITY: tl.constexpr, G: tl.constexpr):
    position = tl.load(Position)
    if (position >= 0) & (position < CAPACITY) & (position == tl.load(Cursor)):
        row = position.to(tl.int32)
        _raw_page(Key, Value, K, V, Geometry, Scales, Cursor, row, 0, G, True)
        due = tl.maximum(-1, row - delay)
        sealed = tl.where(prefix < 0, (due + 1) // 128, prefix)
        tl.store(Active, row + 1)
        tl.store(Active + 1, sealed)
        tl.store(Active + 2, due)
    else:
        # Every subsequent graph kernel skips the sentinel. The cache and
        # cursor are unchanged, so the next in-order append can recover.
        tl.store(Active, 0)
        tl.store(Active + 1, 0)
        tl.store(Active + 2, -1)
        Out, Pressure, Initial, Compact, Plan, Selected, Checks, Need = Status
        i = tl.arange(0, 1024)
        h = tl.arange(0, 8)
        tl.store(Out + i, float("nan"), i < 6 * 128)
        tl.store(Pressure + h, float("inf"), h < 6)
        tl.store(Need + h, 0, h < 6)
        _reject_compact(Plan, Selected, Initial, Compact, Checks)


@triton.jit
def _visible(N, P, DEVICE: tl.constexpr):
    if DEVICE:
        rows, sealed = tl.load(N), tl.load(N + 1)
    else:
        rows, sealed = N, P
    return rows, sealed, tl.cdiv(rows, 128)


# Scratch uses a contiguous [6, visible_tiles, ...] prefix of each capacity
# buffer. Geometry alone keeps its capacity stride. The frozen helpers see
# the actual row and tile counts, including during CUDA graph replay.
@triton.jit(do_not_specialize=["N", "P"])
def _packed(Q, Args, N, P, DEVICE: tl.constexpr,
            G: tl.constexpr, S: tl.constexpr, E: tl.constexpr):
    rows, sealed, tiles = _visible(N, P, DEVICE)
    if (not DEVICE) | (tl.program_id(0) < sealed):
        _produce(Q, *Args, tiles, G, S, E, True, True, True, False)


@triton.jit(do_not_specialize=["N", "P"])
def _raw(Q, Args, Plan, Selected, N, P, DEVICE: tl.constexpr, G: tl.constexpr,
         S: tl.constexpr, E: tl.constexpr, WAVE: tl.constexpr):
    rows, sealed, tiles = _visible(N, P, DEVICE)
    if WAVE:
        # An invalid device position also clears Selected.
        _restore_wave(Q, *Args, Plan, Selected, rows, tiles, G, 0, S, E)
    else:
        if (not DEVICE) | (tl.program_id(1) < tiles - sealed):
            _suffix(Q, *Args, rows, sealed, tiles, G, S, E, True, True)


@triton.jit(do_not_specialize=["N", "P"])
def _guard(Q, Args, N, P, DEVICE: tl.constexpr, BT: tl.constexpr,
           INITIAL: tl.constexpr):
    rows, sealed, tiles = _visible(N, P, DEVICE)
    if (not DEVICE) | (rows > 0):
        if INITIAL:
            # Admission failures leave U infinite. Do not rank potentially
            # nonfinite raw statistics. The broad branch rechecks the words.
            Scales, Plan, Selected = Args[5], Args[6], Args[7]
            Initial, Compact, Checks = Args[9], Args[10], Args[13]
            if tl.load(Scales) < float("inf"):
                _check(Q, *Args, tiles, BT, sealed, 8, 8, True, False)
            else:
                _reject_compact(Plan, Selected, Initial, Compact, Checks)
        else:
            _check(Q, *Args, tiles, BT, sealed, 8, 8, False, False)


@triton.jit(do_not_specialize=["N"])
def _finish(Args, N, DEVICE: tl.constexpr, BT: tl.constexpr):
    rows, sealed, tiles = _visible(N, 0, DEVICE)
    if (not DEVICE) | (rows > 0):
        _merge(*Args, tiles, BT, 8)


@triton.jit(do_not_specialize=["N"])
def _complete(Q, K, V, Out, Pressure, Args, N, DEVICE: tl.constexpr,
              BT: tl.constexpr, MERGE: tl.constexpr):
    rows, sealed, tiles = _visible(N, 0, DEVICE)
    if (not DEVICE) | (rows > 0):
        d = tl.cdiv(rows, 64)
        if MERGE:
            _dense_merge(Out, Pressure, *Args, d, BT)
        else:
            _dense_tile(Q, K, V, Pressure, *Args, rows, d, False)


class GrowingGroup:
    """Start with CUDA BF16 [n,128] K/V and reserve space for future rows.

    Keep each group and its inputs on one ordered stream. After construction
    the backing is private and append-only. A tile is sealed before reading
    the row promotion_delay positions after its final row. Delay zero seals
    immediately. Delay d leaves at most 127+d rows raw. Set promotion=False
    to freeze the initial prefix. In that mode initial_tiles=0 leaves all
    rows raw. Scheduling parameters must remain fixed for the group's lifetime.

    Read methods borrow contiguous CUDA BF16 inputs, which must be disjoint
    from the group's writable buffers. They return reusable (out, pressure)
    buffers. Consume only heads with
    0 <= pressure <= PASS. An unsupported head is NaN with infinite pressure.
    selected >= 0 marks repairs and need != 0 marks checked dense completions.
    The caller must consume or copy these buffers before the next read.
    """

    def __init__(self, k, v, *, capacity, promotion=True, initial_tiles=None, tight=True,
                 promotion_delay=0):
        if (not isinstance(capacity, int) or not 1 <= capacity <= 65536
                or k.ndim != 2 or k.shape[1] != WIDTH or len(k) > capacity or v.shape != k.shape
                or not k.is_cuda or v.device != k.device
                or k.dtype != torch.bfloat16 or v.dtype != torch.bfloat16):
            raise ValueError("expected CUDA BF16 [n,128] K/V and 1 <= capacity <= 65536")
        if not isinstance(promotion_delay, int) or not 0 <= promotion_delay <= 127:
            raise ValueError("expected a promotion delay of 0 to 127 rows")
        full = max(0, len(k) - promotion_delay) // 128
        if initial_tiles is None:
            initial_tiles = full
        if (not isinstance(initial_tiles, int) or not 0 <= initial_tiles <= full
                or (promotion and initial_tiles != full)):
            raise ValueError("a shorter initial sealed prefix requires promotion=False")
        self.device = k.device
        self.capacity, self.rows = capacity, len(k)
        self.tiles = t = triton.cdiv(capacity, 128)
        self.pages = 4 * t
        self.promotion, self.tight = promotion, tight
        self.promotion_delay = promotion_delay
        self.sealed_tiles = initial_tiles
        self._prefix = -1 if promotion else initial_tiles
        self._bt = triton.next_power_of_2(t)
        self._device_position = False

        def empty(shape, dtype=torch.float32):
            return torch.empty(shape, device=k.device, dtype=dtype)

        self.k, self.v = (empty((capacity, WIDTH), torch.bfloat16) for _ in range(2))
        self.k[:self.rows].copy_(k)
        self.v[:self.rows].copy_(v)
        self._km, self._ks, self._vm, self._vs = (empty((t, WIDTH), torch.bfloat16) for _ in range(4))
        self._key_hi, self._shared = (empty((t, 128, WIDTH), torch.int8) for _ in range(2))
        self.geometry = empty((12, self.pages)).zero_()
        self.scales = empty(3).zero_()
        self.out = empty((HEADS, WIDTH), torch.bfloat16)
        self.initial_pressure, self.compact_pressure, self.pressure = (empty(HEADS) for _ in range(3))
        self.selected, self.plan = (empty(8, torch.int32) for _ in range(2))
        self.checks = empty((), torch.int32)
        self.need = empty(HEADS, torch.int32)
        self.cursor = empty((), torch.int32).fill_(self.rows)
        # Active row count, active sealed count and zero-based promotion
        # position. Adjacent words let the CUDA graph use one length buffer.
        self._active = empty(3, torch.int32)
        self._promotion_row = self._active[2]
        self._status = (self.out, self.pressure, self.initial_pressure, self.compact_pressure,
                        self.plan, self.selected, self.checks, self.need)

        mx, z, norm, a, b, factor = (empty(HEADS * t) for _ in range(6))
        num = empty((HEADS * t, WIDTH))
        opened, admitted = empty(t, torch.int32), empty(HEADS, torch.int32)
        denom = empty(HEADS)
        stats = (mx, z, num, norm, a, b, opened)
        self._packed = (self._key_hi, self._shared, self._km, self._ks, self._vm, self._vs,
                        self.geometry, *stats, opened, opened, opened)  # Tape disabled.
        self._raw = (self.k, self.v, self.geometry, *stats)
        self._guard = (mx, z, norm, a, b, self.scales, self.plan, self.selected, admitted,
                       self.initial_pressure, self.compact_pressure, factor, denom, self.checks)
        self._finish = (num, factor, denom, self.compact_pressure, self.pressure, self.out)
        d = HEADS * triton.cdiv(capacity, 64)
        self._dense = (self.need, empty(d, torch.int32), empty(d, torch.float64),
                       empty(d), empty((d, WIDTH)))
        with torch.cuda.device(self.device):
            if initial_tiles:
                promote(self, 0, initial_tiles, tight=tight)
            start = initial_tiles * 128
            if start < self.rows:
                _raw_page[(triton.cdiv(self.rows - start, 32),)](
                    self.k, self.v, self.k, self.v, self.geometry, self.scales, self.cursor,
                    start, self.rows, self.pages, False, num_warps=4, enable_fp_fusion=False)

    def _validate(self, x, shape):
        if (x.device != self.device or x.dtype != torch.bfloat16 or x.shape != shape
                or not x.is_contiguous()):
            raise ValueError(f"expected contiguous BF16 {shape} on {self.device}")

    def _append(self, k_row, v_row):
        if self._device_position:
            raise RuntimeError("position is device-managed after append_and_enqueue_at")
        self._validate(k_row, (WIDTH,))
        self._validate(v_row, (WIDTH,))
        if self.rows == self.capacity:
            raise ValueError("KV capacity exhausted")
        _raw_page[(1,)](k_row, v_row, self.k, self.v, self.geometry, self.scales, self.cursor,
                        self.rows, 0, self.pages, True, num_warps=4, enable_fp_fusion=False)
        self.rows += 1
        if self.promotion and self.rows == (self.sealed_tiles + 1) * 128 + self.promotion_delay:
            promote(self, self.sealed_tiles, tight=self.tight)
            self.sealed_tiles += 1

    def append(self, k_row, v_row):
        """Queue a single [128] pair and any due promotion."""
        with torch.cuda.device(self.device):
            self._append(k_row, v_row)

    def _enqueue(self, q):
        device = self._device_position
        if device:
            n = self.capacity
            if self.promotion:
                p = max(0, n - self.promotion_delay) // 128
                suffix = min(self.tiles, triton.cdiv(127 + self.promotion_delay, 128))
            else:
                p = self.sealed_tiles
                suffix = self.tiles - p
            length = self._active
        else:
            n, p = self.rows, self.sealed_tiles
            if n == 0:
                raise ValueError("no visible KV rows")
            suffix = triton.cdiv(n, 128) - p
            length = n
        live = (length, p, device)
        if p:
            _packed[(p,)](q, self._packed, *live, self.pages, SCALE, EXPSCALE,
                          num_warps=4, num_stages=1, enable_fp_fusion=False)
        raw = (q, self._raw, self.plan, self.selected, *live, self.pages, SCALE, EXPSCALE)
        if suffix:
            _raw[(HEADS, suffix)](*raw, False, num_warps=8, num_stages=1, enable_fp_fusion=False)
        _guard[(1,)](q, self._guard, *live, self._bt, True, num_warps=4, enable_fp_fusion=False)
        if p:
            _raw[(HEADS, 8)](*raw, True, num_warps=8, num_stages=1, enable_fp_fusion=False)
            _guard[(1,)](q, self._guard, *live, self._bt, False, num_warps=4, enable_fp_fusion=False)
        _finish[(HEADS, 16)](self._finish, length, device, self._bt, num_warps=4, enable_fp_fusion=False)

        # Revalidate every visible word on failing heads. No immutable-K/V
        # premise or host key bound survives an append.
        dense = (q, self.k, self.v, self.out, self.pressure, self._dense, length, device, 2 * self._bt)
        _complete[(HEADS, min(triton.cdiv(n, 64), 64))](
            *dense, False, num_warps=8, enable_fp_fusion=False)
        _complete[(HEADS, 16)](*dense, True, num_warps=4, enable_fp_fusion=False)
        return self.out, self.pressure

    def enqueue(self, q):
        """Read the current visible sequence with a [6,128] query."""
        if self._device_position:
            raise RuntimeError("position is device-managed after append_and_enqueue_at")
        self._validate(q, (HEADS, WIDTH))
        with torch.cuda.device(self.device):
            return self._enqueue(q)

    def append_and_enqueue(self, q, k_row, v_row):
        """Append the current row, then read through that row inclusive."""
        self._validate(q, (HEADS, WIDTH))
        with torch.cuda.device(self.device):
            self._append(k_row, v_row)
            return self._enqueue(q)

    def append_and_enqueue_at(self, q, k_row, v_row, position):
        """Switch to graph-safe appends at an absolute zero-based device position.

        position must be a CUDA int32/int64 scalar equal to cursor and below
        capacity. Invalid positions poison this read and leave the cache intact.
        After switching, cursor holds the visible row count on the device.
        rows and sealed_tiles retain their host values from before the switch.
        Capture once and replay with new inputs, including on seal boundaries.
        """
        self._validate(q, (HEADS, WIDTH))
        self._validate(k_row, (WIDTH,))
        self._validate(v_row, (WIDTH,))
        if (position.device != self.device or position.numel() != 1
                or position.dtype not in (torch.int32, torch.int64)):
            raise ValueError("expected one CUDA integer position on the group's device")
        self._device_position = True
        with torch.cuda.device(self.device):
            _append_at[(1,)](
                k_row, v_row, self.k, self.v, self.geometry, self.scales, self.cursor,
                position, self._active, self._status, self.promotion_delay, self._prefix,
                self.capacity, self.pages,
                num_warps=4, enable_fp_fusion=False)
            if self.promotion and self.capacity >= 128 + self.promotion_delay:
                promote_at(self, self._promotion_row, tight=self.tight)
            return self._enqueue(q)
