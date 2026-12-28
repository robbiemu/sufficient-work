"""Compare endpoint block contraction with explicit averages, masks and direct keys."""
from fractions import Fraction as F
from random import Random
from unittest.mock import patch

import torch
import night_mixture as capture
from night_score import Head


def contract(z):
    def explicit(v):
        return torch.bmm(v.residual.double()[:,:,None],v.h.double()[:,None,:]).flatten(1).mean(0)
    matrix = torch.stack([explicit(v) for v in z])
    with patch.object(capture,"poll",return_value=None):
        a = capture.gram(z)
    assert a == (matrix @ matrix.T).tolist()
    q,x,y = matrix.tolist()
    grid = []
    for i in range(65):
        u = [(64-i)*F(t)+i*F(v) for t,v in zip(x,y)]
        num = sum(F(t)*v for t,v in zip(q,u))
        den = sum(v*v for v in u)
        grid.append(num*abs(num)/den)
    return a,sorted(range(65),key=grid.__getitem__,reverse=True)


def main():
    torch.set_num_threads(1)
    torch.manual_seed(500)
    rng = Random(701)
    def branch():
        return [Head(torch.randint(-3,4,(n,4)),torch.randint(-4,5,(n,5))) for n in (1,4,4)]
    total = bad = 0
    for _ in range(50):
        scores = {}
        for mode in ("head","full"):
            scores[mode] = contract(branch())
        record = capture.decisions({k:v[0] for k,v in scores.items()})
        if any(a[0][0] == 0 for a,_ in scores.values()):
            bad += 1
            assert not record["valid"] and "zero query" in record["reason"]
        else:
            assert record["valid"]
            for mode,(_,order) in scores.items():
                assert record["exact"][mode] == order
        lengths = [rng.randint(30,170) for _ in range(64)]
        enc = [None]+[(None,None,n,None) for n in lengths]
        lo,hi = capture.endpoints(enc)
        assert len(set(lo+hi)) == 8
        for j in set(range(64))-set(lo+hi):
            assert (lengths[lo[-1]],lo[-1]) < (lengths[j],j) < (lengths[hi[0]],hi[0])
        total += 1
    z = [[1,1,1],[1,1,1],[1,1,1]]
    assert not capture.decisions(dict(full=z,head=z))["valid"]
    print(total-bad,"valid grid pairs,",bad,"zero queries. All 100 endpoint Grams and 50 length splits matched.")
    print("Degenerate endpoint Gram declined.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
