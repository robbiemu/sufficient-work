"""Resident fixed K10/V6 signed-INT8 attention with guarded exact completion."""

from inspect import getclosurevars
from pathlib import Path
import sys

import torch
import triton
import triton.language as tl


_ARTIFACTS = Path(__file__).resolve().parents[2]
_SPARK = _ARTIFACTS / "rekv-solve" / "spark"
for _path in (_SPARK / "integer", _SPARK, _ARTIFACTS.parent / "scripts"):
    sys.path.insert(0, str(_path))

import integer_timing_graph as _inherited
from integer_timing_graph import EXPSCALE, HEADS, PASS, SCALE, WIDTH


# Its CLI ordinarily supplies this module global before compiling annotations.
_inherited.tl = tl
_packed, _suffix, _select_and_repair, _finish = _inherited.make_kernels(triton, tl)
# Use the proved producer helpers from the pinned historical implementation.
_raw_step = getclosurevars(_suffix.fn).nonlocals["raw_step"]
_exp_weight = getclosurevars(_finish.fn).nonlocals["exp_weight"]


@triton.jit
def _pressure(A, B, Zoom, Z, NumNorm, U, VS, TAU):
    bad_a = A == float("inf")
    bad_b = B == float("inf")
    wa = tl.sum(Zoom * tl.where(bad_a, 0., A), 1)
    wb = tl.sum(Zoom * tl.where(bad_b, 0., B), 1)
    z = tl.sum(Zoom * Z, 1)
    n = (1. + 0.001953125) * tl.sum(Zoom * NumNorm, 1)
    ratio = tl.div_rn(n, tl.where(z > 0., z, 1.))
    coefficient = (1. + 0.0078125) * ratio + TAU
    bad = (tl.sum((bad_a | bad_b).to(tl.int32), 1) > 0) | (z <= 0.)
    a = ((1. + 0.001953125) * wa + 0.0009765625 * U * z
         + (0.00390625 * (1. + 0.0078125)) * n + 6.462348535570529e-27)
    b = (1. + 0.001953125) * wb + 0.0009765625 * z + 2.524354896707238e-29
    denom = tl.where((VS >= 5.820766091346741e-11) & (z > 0.), VS * z, 1.)
    bound = tl.div_rn(a + coefficient * b, denom) * (1. + 0.00048828125)
    pressure = tl.where(bad | (VS < 5.820766091346741e-11), float("inf"), bound)
    return tl.where(U == 0., 0., pressure), z, coefficient


@triton.jit
def _compact_word_admitted(x):
    bits = x.to(tl.uint16, bitcast=True).to(tl.int32) & 32767
    exponent = bits >> 7
    # The unit of a normal BF16 word with exponent field e is 2**(e - 134).
    # For the 2**-55 lattice the lowest 79 - e fraction bits must be zero.
    mask = (1 << tl.minimum(7, tl.maximum(79 - exponent, 0))) - 1
    on_grid = (bits == 0) | ((exponent >= 72) & ((bits & mask) == 0))
    return (bits <= (143 << 7)) & on_grid


@triton.jit
def _admit(Q, h, real):
    c = tl.arange(0, 128)
    q = tl.load(Q + h[:, None] * 128 + c[None, :], real[:, None], 0.)
    return (tl.sum((~_compact_word_admitted(q)).to(tl.int32), 1) == 0) & real


@triton.jit
def _check(Q, Pivots, Mass, NumNorm, BoundA, BoundB, Scales, Plan, Selected,
           Admitted, InitialPressure, CompactPressure, Factor, Denominator, Checks,
           T: tl.constexpr, BT: tl.constexpr, SEALED: tl.constexpr, BUDGET: tl.constexpr,
           ORDER_WIDTH: tl.constexpr, INITIAL: tl.constexpr, REFRESH: tl.constexpr):
    if INITIAL:
        step = 0
        run = tl.full((), True, tl.int1)
    else:
        step = tl.load(Checks)
        run = tl.load(Selected + step - 1, (step > 0) & (step <= BUDGET), -1) >= 0
    if run:
        h = tl.arange(0, 8)
        real = h < 6
        t = tl.arange(0, BT)
        at = h[:, None] * T + t[None, :]
        valid = real[:, None] & (t[None, :] < T)
        mx = tl.load(Pivots + at, valid, -float("inf"))
        z = tl.load(Mass + at, valid, 0.)
        nn = tl.load(NumNorm + at, valid, 0.)
        a = tl.load(BoundA + at, valid, 0.)
        b = tl.load(BoundB + at, valid, 0.)
        pivot = tl.max(mx, 1)
        zoom = _exp_weight(tl.where(valid, mx - pivot[:, None], -float("inf")), 1.4426950408889634)
        u, vs, tau = tl.load(Scales), tl.load(Scales + 1), tl.load(Scales + 2)
        pressure, denominator, coefficient = _pressure(a, b, zoom, z, nn, u, vs, tau)
        if INITIAL:
            admitted = _admit(Q, h, real)
            tl.store(Admitted + h, admitted.to(tl.int32), real)
            tl.store(InitialPressure + h, tl.where(admitted, pressure, float("inf")), real)
            if BUDGET:
                order_at = tl.arange(0, ORDER_WIDTH)
                tl.store(Selected + order_at, -1, (order_at > 0) & (order_at < BUDGET))
                if REFRESH:
                    tl.store(Plan + order_at, -1, (order_at > 0) & (order_at < BUDGET))
        else:
            admitted = tl.load(Admitted + h, real, 0) != 0
        needs = admitted & ~((pressure >= 0.) & (pressure <= 0.04999999701976776))
        tl.store(CompactPressure + h, tl.where(admitted, pressure, float("inf")), real)
        tl.store(Factor + at, zoom, valid)
        tl.store(Denominator + h, denominator, real)
        tl.store(Checks, step + 1)

        if step < BUDGET:
            if tl.sum(needs.to(tl.int32), 0) > 0:
                if INITIAL or REFRESH:
                    finite = (a != float("inf")) & (b != float("inf"))
                    total = tl.where(real & (denominator > 0.), denominator, 1.)
                    a = tl.where(finite, a, 0.)
                    b = tl.where(finite, b, 0.)
                    partial = tl.div_rn(zoom * (a + coefficient[:, None] * b), total[:, None])
                    rank = tl.max(tl.where(valid & needs[:, None],
                                           tl.where(finite, partial, 1.0e30), 0.), 0)
                    closed = t < SEALED
                    if REFRESH:
                        for i in tl.range(step):
                            closed = closed & (t != tl.load(Selected + i))
                        best = tl.argmax(tl.where(closed, rank, -1.), 0)
                        tile = tl.where(step < SEALED, best, -1)
                        tl.store(Plan + step, tile)
                        tl.store(Selected + step, tile)
                    else:
                        # The frozen order sees only initial compact statistics.
                        for i in tl.range(BUDGET):
                            best = tl.argmax(tl.where(closed, rank, -1.), 0)
                            tile = tl.where(i < SEALED, best, -1)
                            tl.store(Plan + i, tile)
                            if i == 0:
                                tl.store(Selected, tile)
                            closed = closed & (t != best)
                else:
                    tl.store(Selected + step, tl.load(Plan + step))
            elif INITIAL:
                order_at = tl.arange(0, ORDER_WIDTH)
                if REFRESH:
                    tl.store(Plan, -1)
                else:
                    tl.store(Plan + order_at, -1, order_at < BUDGET)
                tl.store(Selected, -1)


@triton.jit
def _restore(Q, K, V, Geometry, Pivots, Mass, Num, NumNorm, BoundA, BoundB, Opened,
             Selected, Checks, N: tl.constexpr, T: tl.constexpr, G: tl.constexpr,
             BUDGET: tl.constexpr, SCALE: tl.constexpr, ES: tl.constexpr):
    h = tl.program_id(0)
    step = tl.load(Checks) - 1
    tile = tl.load(Selected + step, (step >= 0) & (step < BUDGET), -1)
    if tile >= 0:
        _raw_step(Q, K, V, Geometry, Pivots, Mass, Num, NumNorm, BoundA, BoundB, Opened,
                  h, tile, h * T + tile, N, G, SCALE, ES, True, True, False)


@triton.jit
def _merge(Num, Factor, Denominator, CompactPressure, Pressure, Out,
           T: tl.constexpr, BT: tl.constexpr, BC: tl.constexpr):
    h, group = tl.program_id(0), tl.program_id(1)
    p = tl.load(CompactPressure + h)
    c = group * BC + tl.arange(0, BC)
    if (p >= 0.) & (p <= 0.04999999701976776):
        t = tl.arange(0, BT)
        at = h * T + t
        w = tl.load(Factor + at, t < T, 0.)
        n = tl.load(Num + at[:, None] * 128 + c[None, :], t[:, None] < T, 0.)
        den = tl.load(Denominator + h)
        y = tl.div_rn(tl.sum(w[:, None] * n, 0), den)
        tl.store(Out + h * 128 + c, y.to(tl.bfloat16, fp_downcast_rounding="rtne"))
    else:
        tl.store(Out + h * 128 + c, float("nan"))
    if group == 0:
        tl.store(Pressure + h, p)


class FixedReader:
    """Prepare one resident, fixed-shape group from a validated integer Capture.

    A launch updates resident BF16 `out` and FP32 `pressure`. Consume heads
    with pressures in [0, PASS]. `compact_pressure` preserves the final mixed
    check, and `initial_pressure`, `selected`, `plan`, and `checks` expose
    the runtime decisions for audits. Keep the input tensors, pressure and
    scratch on one ordered stream and immutable throughout each launch.
    """

    def __init__(self, capture, *, budget=4, fallback=True, warps=4, raw_warps=8,
                 finish_width=8, ordering="initial", device=None):
        if (capture.bits != 10 or not 0 <= budget <= 32 or warps not in (4, 8)
                or raw_warps not in (4, 8) or finish_width not in (4, 8, 16, 32)):
            raise ValueError("expected K10/V6, budget 0–32 and a supported block layout")
        if ordering not in ("initial", "refresh"):
            raise ValueError("expected initial or refresh ordering")
        self.device = torch.device(device or "cuda")
        self.rows, self.sealed_tiles, self.tiles = capture.rows, capture.sealed_tiles, capture.tiles
        self.pages = capture.total_pages
        self.budget = budget
        self.ordering = ordering
        self.warps, self.raw_warps, self.finish_width = warps, raw_warps, finish_width
        self.bt = triton.next_power_of_2(self.tiles)
        self.order_width = triton.next_power_of_2(max(1, budget))

        def source(words):
            return torch.from_numpy(words.view("int16")).view(torch.bfloat16).contiguous().to(self.device)

        def empty(shape, dtype=torch.float32):
            return torch.empty(shape, device=self.device, dtype=dtype)

        self.q, self.k, self.v = map(source, (capture.q, capture.k, capture.v))
        self._km, self._ks, self._vm, self._vs = map(source, (capture.km, capture.ks, capture.vm, capture.vs))
        self._key_hi, self._shared, self.geometry = (
            torch.from_numpy(x).to(self.device) for x in (capture.key_high, capture.shared, capture.metadata)
        )
        self.scales = torch.tensor((capture.uscale, capture.vscale, capture.tol),
                                   device=self.device, dtype=torch.float32)
        shape = (HEADS, self.tiles)
        self._mx, self._z, self._norm, self._a, self._b, self._factor = [empty(shape) for _ in range(6)]
        self._num = empty((*shape, WIDTH))
        self._opened = empty(self.tiles, torch.int32)
        self._denominator = empty(HEADS)
        self._admitted = empty(HEADS, torch.int32)
        self._select_store, self._plan_store = [empty(max(1, budget), torch.int32) for _ in range(2)]
        self.selected, self.plan = self._select_store[:budget], self._plan_store[:budget]
        self.checks = empty((), torch.int32)
        self.initial_pressure, self.compact_pressure, self.pressure = [empty(HEADS) for _ in range(3)]
        self.out = empty((HEADS, WIDTH), torch.bfloat16)
        self._unused_tape = empty(1, torch.int32)
        self._restore_args = (self.q, self.k, self.v, self.geometry, self._mx, self._z, self._num,
                              self._norm, self._a, self._b, self._opened)
        self._check_args = (self.q, self._mx, self._z, self._norm, self._a, self._b, self.scales,
                            self._plan_store, self._select_store, self._admitted, self.initial_pressure,
                            self.compact_pressure, self._factor, self._denominator, self.checks)
        self.fallback = None
        if fallback:
            sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "arithmetic"))
            from dense_triton import make_dense

            self.fallback = make_dense(self.q, self.k, self.v, self.out, self.pressure)

    def _launch_producers(self, record=False):
        t, p, g = self.tiles, self.sealed_tiles, self.pages
        packed = _packed[(p,)](
            self.q, self._key_hi, self._shared, self._km, self._ks, self._vm, self._vs, self.geometry,
            self._mx, self._z, self._num, self._norm, self._a, self._b, self._opened, *self._tape,
            t, g, 4, 2, SCALE, EXPSCALE, True, True, record, num_warps=self.warps,
            num_stages=1, enable_fp_fusion=False,
        )
        suffix = None
        if t > p:
            suffix = _suffix[(HEADS, t - p)](
                *self._restore_args, self.rows, p, t, g, SCALE, EXPSCALE, True, True,
                num_warps=self.raw_warps, num_stages=1, enable_fp_fusion=False,
            )
        return packed, suffix

    def _launch_check(self, initial):
        return _check[(1,)](
            *self._check_args, self.tiles, self.bt, self.sealed_tiles, self.budget, self.order_width,
            initial, self.ordering == "refresh", num_warps=4, enable_fp_fusion=False,
        )

    def _launch_restore(self):
        return _restore[(HEADS,)](
            *self._restore_args, self._select_store, self.checks, self.rows, self.tiles, self.pages,
            self.budget, SCALE, EXPSCALE, num_warps=self.raw_warps, num_stages=1, enable_fp_fusion=False,
        )

    def _launch_merge(self):
        return _merge[(HEADS, WIDTH // self.finish_width)](
            self._num, self._factor, self._denominator, self.compact_pressure, self.pressure,
            self.out, self.tiles, self.bt, self.finish_width, num_warps=4, enable_fp_fusion=False,
        )

    def launch_compact(self, *, inspect=False, record=False):
        packed, suffix = self._launch_producers(record)
        initial = self._launch_check(True)
        for _ in range(self.budget):
            restore = self._launch_restore()
            check = self._launch_check(False)
        merge = self._launch_merge()
        if inspect:
            kernels = {"packed": packed, "suffix": suffix, "initial_check": initial, "merge": merge}
            if self.budget:
                kernels.update(restore=restore, check=check)
            return {name: k for name, k in kernels.items() if k is not None}
        return self.out

    @property
    def _tape(self):
        return getattr(self, "integer_tape", (self._unused_tape,) * 3)

    def record_integer_tape(self):
        shape = (HEADS, self.tiles, WIDTH)
        self.integer_tape = tuple(torch.empty(shape, device=self.device, dtype=torch.int32) for _ in range(3))
        return self.launch_compact(record=True)

    def launch(self, *, inspect=False):
        result = self.launch_compact(inspect=inspect)
        if self.fallback is not None:
            compiled = self.fallback()
            if inspect:
                if isinstance(compiled, tuple):
                    tile, merge = compiled
                    result.update(fallback_tile=tile, fallback_merge=merge)
                else:
                    result["fallback"] = compiled
        return result
