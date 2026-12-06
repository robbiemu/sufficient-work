"""Edge cases for CPU enclosures and optional resident CUDA graph replays."""
import argparse
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np

from dense import checked_dense, decode, encode


def sample():
    q = np.zeros((6, 128))
    k = np.zeros((129, 128))
    v = np.ones_like(k)
    q[0, 0] = 2.**-133
    q[1, 0] = 1.
    q[2:, 0] = 65536.
    q[2:, 1] = 1.
    # FP32 alone loses the difference between otherwise huge equal pivots.
    k[64:, 0] = 65536.
    k[-1, 1] = 48.
    v[64:-1] = -1.
    v[:, 15] = 2.**-133
    return list(map(encode, (q, k, v)))


def cpu():
    q, k, v = sample()
    y, p = checked_dense(q, k, v)
    assert p.max() < 1/128 and decode(y)[2, 0] > 0.
    assert not checked_dense(q, k, v * 0)[1].any()
    with np.testing.assert_raises(ArithmeticError):
        checked_dense(q, k, v, np.zeros_like(q))
    with np.testing.assert_raises(ArithmeticError):
        checked_dense(q, k, v * 0, y)
    for code in (0x7f80, 0xff80, 0x7fff):
        k[0, 2] = code
        with np.testing.assert_raises(ValueError):
            checked_dense(q, k, v)
    # Exact integer shifts also handle extremes beyond the GPU domain.
    q, k, v = sample()
    q[2:, 0] = k[64:, 0] = 0x7f7f
    y, p = checked_dense(q, k, v)
    assert p.max() < 1/128 and decode(y)[2, 0] > 0.
    with np.testing.assert_raises(ValueError):
        checked_dense(q, k[:0], v[:0])
    v.fill(1)  # The smallest BF16 subnormal.
    assert np.all(checked_dense(q, k, v)[0] == 1)
    v[0] = 0
    with np.testing.assert_raises(ArithmeticError):
        checked_dense(q * 0, k[:2], v[:2])  # No representable return passes.
    print("CPU dense verifier passed")


def audit_ptx(kernel, required):
    ptx = kernel.asm["ptx"]
    ops = Counter(line.split()[0] for line in ptx.splitlines() if line.strip())
    assert not any("mma." in op or ".ftz" in op for op in ops)
    assert all(word in ptx for word in required)
    print(sha256(ptx.encode()).hexdigest(), {op: n for op, n in ops.items()
          if op.endswith(("f32", "f32x2", "f64", "bf16"))})


def cuda():
    import torch
    import triton
    from dense_triton import make_dense

    def tensor(x):
        return torch.from_numpy(x.view(np.int16)).view(torch.bfloat16).cuda()

    def words(x):
        return x.view(torch.int16).cpu().numpy().view(np.uint16)

    print(torch.cuda.get_device_name(), torch.__version__, triton.__version__)
    for file in ("dense_triton.py", "dense.py", "test_dense.py"):
        print(file, sha256(Path(__file__).with_name(file).read_bytes()).hexdigest())
    q, k, v = map(tensor, sample())
    y = torch.empty_like(q)
    p = torch.full((len(q),), float("inf"), device="cuda")
    launch = make_dense(q, k, v, y, p)
    tile, merge = launch()
    audit_ptx(tile, ("3FB6A09E667F3BCD", "3DB504F3", "ex2.approx.f32", "sub.rn.f64"))
    audit_ptx(merge, ("sub.rn.f64", "ex2.approx.f32", "div.rn.f32", "cvt.rn.bf16"))
    graph = torch.cuda.CUDAGraph()
    with torch.cuda.graph(graph):
        launch()

    def verify():
        _, error = checked_dense(*map(words, (q, k, v, y)))
        assert np.all(error <= p.cpu().numpy()) and p.max() <= 1/128
        print("checked upper", error.max())

    verify()
    previous = words(y).copy()
    y[0].fill_(13.)
    y[1:].fill_(float("nan"))
    p.copy_(torch.tensor([0.04999999701976776, .05, -1., float("nan"), float("inf"), -float("inf")]))
    graph.replay()
    assert (y[0] == 13.).all()  # Passing state preserved byte for byte.
    np.testing.assert_array_equal(words(y)[1:], previous[1:])
    assert (p[1:] == 1/128).all()
    for value in (2.**-100, 2.**100, 0.):
        v.fill_(value)
        p.fill_(float("inf"))
        graph.replay()
        verify()
    for z, x in ((v, 2.**101), (v, 2.**-101), (v, float("nan")),
                 (k, 2.**17), (k, float("inf"))):
        z[0, 0] = x
        p.fill_(float("inf"))
        graph.replay()
        assert torch.isposinf(p).all() and torch.isnan(y).all()
        z[0, 0] = 0.
    q[0, 0] = float("nan")
    p.fill_(float("inf"))
    graph.replay()
    assert torch.isposinf(p[0]) and torch.isnan(y[0]).all() and (p[1:] == 0.).all()
    with np.testing.assert_raises(ValueError):
        make_dense(q, k, v, q, p)
    rng = np.random.default_rng(2026)
    for n in (1, 64, 65536):
        q, k, v = (tensor(encode(rng.standard_normal(shape)))
                   for shape in ((1, 128), (n, 128), (n, 128)))
        y, p = torch.empty_like(q), torch.zeros(1, device="cuda")
        make_dense(q, k, v, y, p, force=True)()
        verify()
    print("CUDA dense fallback passed")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cuda", action="store_true")
    args = ap.parse_args()
    cpu()
    if args.cuda:
        cuda()
