"""Exercise gated FP32 and FP64 paths and rejected inputs on one CUDA graph."""
import sys
import numpy as np
import torch

from dense import checked_dense
from natural import make_natural
from test_dense import sample, audit_ptx

q, k, v = (torch.from_numpy(x.view(np.int16)).view(torch.bfloat16).cuda() for x in sample())
y = torch.empty_like(q)
p = torch.empty(6, device="cuda")
for h in (1, 2, 6):
    launch = make_natural(q, k, v, y, p, library=sys.argv[1], heads=h, blocks=1)
    p.fill_(float("inf"))
    merge = launch()
    audit_ptx(merge, ("ex2.approx.f32", "div.rn.f32", "cvt.rn.bf16"))
    assert (p[:2] == 5/128).all() and (p[2:] == 1/128).all()
    _, err = checked_dense(*sample(), y.view(torch.int16).cpu().numpy().view(np.uint16))
    assert np.all(err <= p.cpu().numpy())
    saved = y.clone()
    graph = torch.cuda.CUDAGraph()
    with torch.cuda.graph(graph):
        launch()
    p[1] = float("nan")
    q[1, 0] = float("inf")
    graph.replay()
    assert p[1] == float("inf") and torch.isnan(y[1]).all()
    q[1, 0] = 1.
    graph.replay()
    assert (y == saved).all()
v[0, 0] = float("nan")
with np.testing.assert_raises(ValueError):
    make_natural(q, k, v, y, p, library=sys.argv[1])
print("natural mixed dispatch checks passed")
