#!/usr/bin/env python3
"""Two obstructions to treating FP64 agreement as a C2 certificate."""
from fractions import Fraction as F
import json

import numpy as np
import torch

from audit_tc_c2_directional import audit, lattice
from exact_tc_c2_directional import fallback
from replay_tc_c2_directional import bounds, dense_suffix, prepare, restart
from replay_tc_c2_packed import make_summary, screen


def exact_restart(x, raw, prefixes):
    """Slow rational completion for small instances, from the shared cut."""
    cols, scale = lattice(x.T)
    cols = [[F(z, scale) for z in a] for a in cols]
    lam = sum(z*z for a in cols for z in a)/(50*len(cols))
    weights, _ = lattice(raw)
    cut = min(map(len, prefixes))
    out = []
    for b, prefix in zip(weights, prefixes, strict=True):
        if len(prefix) == len(cols):
            out.append(prefix)
        else:
            peak = max(map(abs, b)) or 1
            out.append(fallback(cols, lam, [F(3*z, peak) for z in b], prefix[:cut]))
    return out


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    torch.set_num_threads(1)
    x = torch.zeros((2, 16), dtype=torch.float64)
    x[0, :4] = x.new_tensor([2, 4, 2, 2])
    x[1, 4:6] = x.new_tensor([24, 14])
    assert x.square().sum() == 50*x.shape[1]
    # Exact M=diag(9,773), first coordinate of the first solve is 2/9.
    trial = x[:, :2]/9
    lo, hi, residual = bounds(x, 1., trial)
    assert 9*F(float(trial[0, 0])) != 2
    assert torch.equal(lo, hi) and not residual.any()
    assert F(float(lo[0, 0])) != F(13, 9)
    # Distinct issue: two FP64 implementations can agree at the wrong tie.
    x = np.array([[3., 1.]], dtype=np.float32)
    raw = np.array([[169., 180.]], dtype=np.float32)
    prefixes, _ = screen(make_summary(x, 2), raw)
    assert prefixes == [[3]] and not audit(x, raw)["complete"]
    exact = exact_restart(x, raw, prefixes)
    assert 3 - 3*(3-F(169, 60))/F(11, 10) == F(5, 2)
    assert exact == [[3, 2]]
    xx = torch.tensor(x, dtype=torch.float64)
    w, lam, _ = prepare(xx, torch.tensor(raw, dtype=torch.float64))
    p = torch.tensor([[3, 0]], dtype=torch.int8)
    restarted = restart(xx, w, lam, p, torch.tensor([1]))
    dense = dense_suffix(xx, w, lam, p[:, :0])
    # Record platform behavior without requiring a rounding error on future builds.
    print(json.dumps(dict(torch=torch.__version__, false_singleton=float(lo[0, 0]),
                          true_entry="13/9", prefix=prefixes, exact=exact,
                          dense=dense.tolist(), restart=restarted.tolist()), indent=2))


if __name__ == "__main__":
    main()
