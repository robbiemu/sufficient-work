"""Limit the broad fallback's idle CTAs while preserving dense_triton arithmetic."""
from inspect import getclosurevars

import triton
import triton.language as tl
from dense_triton import make_dense, _merge, _exp, _peak, _tree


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
        for t in range(tl.program_id(1), T, tl.num_programs(1)):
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


def make_limited(q, k, v, out, pressure, *, force=False, blocks=64):
    if blocks < 1:
        raise ValueError("blocks must be positive")
    prepared = getclosurevars(make_dense(q, k, v, out, pressure, force=force)).nonlocals
    h, n, t, state = (prepared[key] for key in ("h", "n", "t", "state"))

    def launch():
        tile = _tile[(h, min(t, blocks))](q, k, v, pressure, *state, n, t, force,
                                          num_warps=8, enable_fp_fusion=False)
        merge = _merge[(h, 16)](out, pressure, *state, t, triton.next_power_of_2(t),
                                num_warps=4, enable_fp_fusion=False)
        return tile, merge

    return launch
