"""Optional scalar CUDA completion. Bind validated K/V once at construction."""
import ctypes as ct
import math

import torch
import triton
import triton.language as tl

from dense_limited import make_limited
from dense_triton import _exp


@triton.jit
def _finish(Out, P, Need, Pivot, Mass, Num, T, BT: tl.constexpr):
    h, group = tl.program_id(0), tl.program_id(1)
    run = tl.load(Need + h)
    if run != 0:
        c = group * 8 + tl.arange(0, 8)
        if run > 0:
            t = tl.arange(0, BT)
            at = h * T + t
            pivot = tl.load(Pivot + at, t < T, -float("inf"))
            w = _exp(pivot - tl.max(pivot, 0))
            z = tl.sum(w * tl.load(Mass + at, t < T, 0.), 0)
            num = tl.load(Num + at[:, None] * 128 + c[None, :], t[:, None] < T, 0.)
            y = tl.div_rn(tl.sum(w[:, None] * num, 0), z)
            tl.store(Out + h * 128 + c, y.to(tl.bfloat16, fp_downcast_rounding="rtne"))
        else:
            tl.store(Out + h * 128 + c, float("nan"))
        if group == 0:
            tl.store(P + h, tl.where(run > 0, 5. / 128., float("inf")))


def validate_kv(k, v):
    """One-time validation of a resident immutable group, outside graph capture."""
    kp, vp = (int((x.view(torch.int16) & 0x7fff).max().item()) for x in (k, v))
    if kp > 143 * 128 or not (vp == 0 or 27 * 128 <= vp <= 227 * 128):
        raise ValueError("K/V outside dense domain")
    return (1. + 2.**-16) * math.sqrt(k.double().square().sum(1).max().item())


def make_natural(q, k, v, out, pressure, *, library, force=False, key_bound=None,
                 broad=True, heads=None, blocks=512):
    """Bind fixed K/V and return a graph-capturable in-place closure.

    key_bound may be the maximum certified raw key row norm (integer
    Capture metadata[1].max()) from a seal validating ALL visible K and V,
    including the suffix. Otherwise validate at setup. Renew the bound
    and validate again whenever K or V changes. Q is checked at each read.
    broad=False leaves rejected heads poisoned for the caller to complete.
    """
    # This also checks shapes, dtypes and aliasing.
    large = make_limited(q, k, v, out, pressure, blocks=64)
    if not broad:
        large = None
    if q.size(0) != 6 or any(x.data_ptr() % 8 for x in (q, k, v)):
        raise ValueError("six heads and aligned BF16 buffers required")
    if heads is None:
        heads = 6 if force else 1
    if heads not in (1, 2, 6) or not 1 <= blocks <= 1024:
        raise ValueError("unsupported head count or grid limit")
    if key_bound is None:
        key_bound = validate_kv(k, v)
    key_bound = float(key_bound)
    if not 0 <= key_bound <= 2.**20:
        raise ValueError("invalid key row norm bound")
    limit = min(2.**32, 2.**37 / max(1., key_bound)**2) * (1. - 2.**-10)
    n = k.size(0)
    t = triton.cdiv(n, 64)
    state = (torch.empty(6, device=q.device, dtype=torch.int32),
             *(torch.empty(shape, device=q.device, dtype=torch.float32)
               for shape in ((6, t), (6, t), (6, t, 128))))
    kernel = ct.CDLL(str(library)).natural
    kernel.argtypes = [ct.c_void_p] * 8 + [
        ct.c_int, ct.c_int, ct.c_float, ct.c_int, ct.c_int, ct.c_void_p]
    kernel.restype = ct.c_int
    inputs = (q, k, v, pressure, *state)

    def launch():
        status = kernel(*(x.data_ptr() for x in inputs), n, min(t, blocks), limit,
                        int(force), heads, torch.cuda.current_stream(q.device).cuda_stream)
        if status:
            raise RuntimeError(f"CUDA natural fallback launch failed with status {status}")
        merge = _finish[(6, 16)](out, pressure, *state, t, triton.next_power_of_2(t),
                                 num_warps=4, enable_fp_fusion=False)
        if large is not None:
            large()
        return merge

    return launch
