"""Gated dense fallback for one KV group. See proof.md for the arithmetic contract."""
import torch
import triton
import triton.language as tl


@triton.jit
def _exp(shift):
    # The difference was taken in FP64, even for FP32 scores.
    x = shift.to(tl.float32)
    a = x * 1.4426950216293335
    w = tl.inline_asm_elementwise(
        "ex2.approx.f32 $0, $1;", "=f,f", [a],
        dtype=tl.float32, is_pure=True, pack=1)
    return tl.where(x < -80., 0., tl.minimum(tl.maximum(w, 0.), 1.))


@triton.jit
def _peak(x):
    # Integer comparison catches NaN, infinity and BF16 subnormals.
    mag = x.to(tl.uint16, bitcast=True).to(tl.int32) & 32767
    return tl.max(tl.reshape(mag, (mag.numel,)), 0)


@triton.jit
def _tree(x):
    # Depth at most 15 + 7 even with sequential sums on either axis.
    return tl.sum(tl.sum(tl.reshape(x, (64, 8, 16)), 2), 1)


@triton.jit
def _tile(Q, K, V, P, Need, Peak, Pivot, Mass, Num, N, T, FORCE: tl.constexpr):
    h, t = tl.program_id(0), tl.program_id(1)
    if FORCE:
        run = tl.full((), 1, tl.int1)
    else:
        p = tl.load(P + h)
        run = ~((p >= 0.) & (p <= 0.04999999701976776))
    # Snapshot the decision before the second launch overwrites P.
    if t == 0:
        tl.store(Need + h, run.to(tl.int32))
    if run:
        c = tl.arange(0, 128)
        row = t * 64 + tl.arange(0, 64)
        idx = row[:, None] * 128 + c[None, :]
        qb = tl.load(Q + h * 128 + c)
        kb = tl.load(K + idx, row[:, None] < N, 0.)
        pq, pk = _peak(qb), _peak(kb)
        q, k = qb.to(tl.float32), kb.to(tl.float32)
        mq = (pq << 16).to(tl.float32, bitcast=True)
        mk = (pk << 16).to(tl.float32, bitcast=True)
        if mq * mk <= 128.:
            score = (_tree(q[None, :] * k) * 0.0883883461356163).to(tl.float64)
        else:
            scale = tl.full((), 0x3fb6a09e667f3bcd, tl.int64).to(tl.float64, bitcast=True)
            score = tl.sum(q[None, :].to(tl.float64) * k.to(tl.float64), 1) * scale
        score = tl.where(row < N, score, -float("inf"))
        pivot = tl.max(score, 0)
        w = _exp(score - pivot)
        vb = tl.load(V + idx, row[:, None] < N, 0.)
        peak = _peak(vb)
        at = h * T + t
        tl.store(Peak + at, tl.where(tl.maximum(pq, pk) > (143 << 7), 32767, peak))
        tl.store(Pivot + at, pivot)
        tl.store(Mass + at, tl.sum(w, 0))
        tl.store(Num + at * 128 + c, tl.sum(w[:, None] * vb.to(tl.float32), 0))


@triton.jit
def _merge(Out, P, Need, Peak, Pivot, Mass, Num, T, BT: tl.constexpr):
    h, group = tl.program_id(0), tl.program_id(1)
    if tl.load(Need + h) != 0:
        t = tl.arange(0, BT)
        at = h * T + t
        peak = tl.max(tl.load(Peak + at, t < T, 0), 0)
        ok = (peak == 0) | ((peak >= (27 << 7)) & (peak <= (227 << 7)))
        c = group * 8 + tl.arange(0, 8)
        if ok:
            pivot = tl.load(Pivot + at, t < T, -float("inf"))
            factor = _exp(pivot - tl.max(pivot, 0))
            mass = tl.load(Mass + at, t < T, 0.)
            num = tl.load(Num + at[:, None] * 128 + c[None, :], t[:, None] < T, 0.)
            y = tl.div_rn(tl.sum(factor[:, None] * num, 0), tl.sum(factor * mass, 0))
            tl.store(Out + h * 128 + c, y.to(tl.bfloat16, fp_downcast_rounding="rtne"))
        else:
            tl.store(Out + h * 128 + c, float("nan"))
        if group == 0:
            tl.store(P + h, tl.where(ok, tl.where(peak == 0, 0., 1. / 128.), float("inf")))


def make_dense(q, k, v, out, pressure, *, force=False):
    """Allocate scratch once. launch() returns compiled kernels and updates out/pressure.

    Unless forced, each call requires freshly certified fast outputs or failing
    pressures. Consume after both launches, only on a nonnegative passing
    pressure. Keep operands immutable through both launches. Use one stream.
    """
    h, n = q.size(0), k.size(0)
    if not (1 <= h <= 128 and 1 <= n <= 65536 and q.is_cuda
            and q.shape == out.shape == (h, 128)
            and k.shape == v.shape == (n, 128) and pressure.shape == (h,)
            and pressure.dtype == torch.float32
            and all(x.dtype == torch.bfloat16 for x in (q, k, v, out))
            and all(x.device == q.device and x.is_contiguous()
                    for x in (q, k, v, out, pressure))):
        raise ValueError("expected contiguous CUDA BF16 group and FP32 pressures")
    for a, others in ((out, (q, k, v, pressure)), (pressure, (q, k, v))):
        for b in others:
            if a.data_ptr() < b.data_ptr() + b.nbytes and b.data_ptr() < a.data_ptr() + a.nbytes:
                raise ValueError("overlapping output and input buffers")
    t = triton.cdiv(n, 64)

    def scratch(shape, dtype):
        return torch.empty(shape, dtype=dtype, device=q.device)

    state = (scratch(h, torch.int32), scratch((h, t), torch.int32),
             scratch((h, t), torch.float64), scratch((h, t), torch.float32),
             scratch((h, t, 128), torch.float32))

    def launch():
        tile = _tile[(h, t)](q, k, v, pressure, *state, n, t, force,
                             num_warps=8, enable_fp_fusion=False)
        merge = _merge[(h, 16)](out, pressure, *state, t, triton.next_power_of_2(t),
                                num_warps=4, enable_fp_fusion=False)
        return tile, merge

    return launch
