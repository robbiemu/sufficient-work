"""Audit a softmax range cap against a stored T1 trace; no GPU timings."""
import argparse
import json
import math
import numpy as np
import torch

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("trace")
p.add_argument("--device", default="cuda")
p.add_argument("--classes-kept", type=int, default=128)
p.add_argument("--cutoffs", type=float, nargs="+", default=[1270.9593505859375, 1637.8123779296875])
args = p.parse_args()
torch.set_num_threads(1)
torch.set_float32_matmul_precision("highest")
torch.backends.cuda.matmul.allow_tf32 = False
torch.use_deterministic_algorithms(True)
dev = torch.device(args.device)
with np.load(args.trace, allow_pickle=False) as s:
    def get(key):
        return torch.as_tensor(s[key], device=dev)
    w = get("W")
    b = get("b") if "b" in s else None
    def rows(key):
        h = get(key + "_h").contiguous()
        y = get(key + "_labels").long()
        d = torch.empty((len(h), len(w)), device=dev, dtype=h.dtype)
        for start in range(0, len(y), 128):
            stop = start + 128
            logits = h[start:stop] @ w.T
            if b is not None:
                logits.add_(b)
            block = torch.softmax(logits, dim=1)
            block.scatter_add_(1, y[start:stop, None], -torch.ones_like(block[:, :1]))
            d[start:stop] = block
        if b is not None:
            h = torch.cat((h, torch.ones_like(h[:, :1])), dim=1)
        return h.double(), d.double(), y
    vh, vd, _ = rows("validation")
    h, d, y = rows("candidate")
    del w
n, c = vd.shape
width = h.shape[1]
if not (0 < args.classes_kept < c and max(c, n, width, vh.numel()) < 1e7):
    raise ValueError("unsupported audit dimensions")
eps = 2**-53
def gamma(k):
    return k*eps/(1-k*eps)
def inflate(t):
    # The absolute floor covers underflow. The factor exceeds gamma_2m for all allowed norms.
    return t*(1+1e-8) + 1e-100
def norm(x, dim=None):
    return inflate(torch.linalg.vector_norm(x, dim=dim))
alpha = -d.gather(1, y[:, None]).flatten()
assert (alpha >= 0).all() and (d.lt(0).sum(dim=1) == alpha.gt(0)).all()
beta = inflate(d.clamp_min(0).sum(dim=1))
colnorm = norm(vd, dim=0)
order = torch.argsort(colnorm, descending=True)
k = args.classes_kept
a = h @ vh.T / n
an = norm(a, dim=1)
ea = gamma(2*width+8)*norm(vh)*norm(h, dim=1)/n
ez = inflate(colnorm.max()*(ea + gamma(2*n+8)*an))
top = (a @ vd[:, order[:k]]).amax(dim=1)
untested = inflate(an*colnorm[order[k:]].max())
M = torch.maximum(top, untested) + ez
zy = (a*vd[:,y].T).sum(dim=1)
bound = beta*M - alpha*(zy-ez)
bound = bound + inflate(16*eps*(beta*M + alpha*(zy.abs()+ez)))
scores = ((d @ vd.T)*a).sum(dim=1)
assert (scores <= bound).all()
print(json.dumps(dict(rows=len(h), classes_kept=k, max_bound=bound.max().item(),
    max_fp64_score=scores.max().item(), max_row_norm_product=(norm(d,dim=1)*norm(h,dim=1)).max().item(),
    cutoffs=args.cutoffs, certified_rejects=[(bound <= t).sum().item() for t in args.cutoffs])))
