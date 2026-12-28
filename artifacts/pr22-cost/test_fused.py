"""Stress the price and selected-mask paths on portable and i8mm products."""
from collections import Counter
import sys

import numpy as np

from fused import Paired
from service import Service, undo
from test_products import _cases, _table, _reference


def truth(table, ceiling):
    rows = []
    for mask in range(1 << len(table)):
        a,b = [sum(pair[mask>>i & 1][j] for i,pair in enumerate(table)) for j in (0,1)]
        if b <= ceiling:
            rows.append((a,mask))
    return min(rows,default=None)


def example(engine, w, x, table, counts, service=True):
    bank, weights = engine.inputs(x), engine.weights(w)
    h = len(table)
    assert h*64==len(w)
    cases = [("exact","first",None)]
    if engine.endpoint:
        cases += [("exact","second",v) for v in (1,(1<<h)-2)]
    else:
        cases += [("bounds","second",None),("exact","second",None)]
    for mode, side, mask in cases:
        rows, meta = engine.run(weights,bank,mode,side,mask)
        assert meta["physical_n"] == (64 if side=="first" else 0)
        counts[meta["route"]] += 1
        for i, (tile,expected) in enumerate(zip(rows,table,strict=True)):
            assert len(tile)==2
            for q, (cell,) in enumerate(tile):
                t,r = cell
                v = expected[q if mask is None else (mask>>i & 1)][int(side=="second")]
                assert min(t,r)>=0 and abs(v-t)<=r
                if mode=="exact":
                    assert r==0
                if r and t!=v:
                    counts["nontrivial"] += 1
    if not service:
        return
    costs = {sum(pair[m>>i & 1][1] for i,pair in enumerate(table)) for m in range(1 << h)}
    ceilings = sorted({b+t for b in costs for t in (-1,0,1)})
    label = "price_first" if engine.endpoint else "bounded_cost"
    cache = {}
    for queries in (ceilings,ceilings[::-1]):
        reader = Service(label,engine,w,x,cache,"x",lambda: None)
        for b in queries+queries:
            out = undo(reader.ask(b),h)
            want = truth(table,b)
            assert out == (None if want is None else want[::-1])
            counts["replies"] += 1
        counts["fallback"] += int(bool(reader.fallback))


def run(lib, kernel):
    counts = Counter()
    tests = [(a,b,_table(a,b)) for _,a,b,_ in _cases()]
    # First loss is short, second exceeds the native lift alone.
    w = np.full((64,16),2.**72,np.float32)
    x = np.ones_like(w)
    x[:32] *= 2.**-40
    x[32:] *= 2.**72
    tests.append((w,x,_table(w,x)))
    rng = np.random.default_rng(521722)
    for j in range(24):
        a,b = (rng.integers(-200,201,size=(r,16*(1+j%9))).astype(np.float32)
               for r in (64*(1+j%3),64))
        for z in (a,b):
            z[:,::(2+j%8)] *= 2.**-(17+j%11)
        tests.append((a,b,_table(a,b)))
    hi = np.full((1,18944),7,np.float32)
    lo = np.full_like(hi,127)
    hi[0,[8191,8192,16383,16384]] = [-3.5,-7,2.**-22,3]
    lo[0,[8191,8192,16383,16384]] = [127,-127,-2.**-24,126]
    wide = [[[v*2048]*2 for v in _reference(hi,lo)[0,:,0]]]
    for route in ("repair","compact"):
        for endpoint in (False,True):
            engine = Paired(lib,kernel,route,endpoint)
            for a,b,table in tests:
                example(engine,a,b,table,counts)
            example(engine,hi.repeat(64,axis=0),lo.repeat(64,axis=0),wide,counts,service=False)
    assert all(counts[k] for k in ("nontrivial","repair","compact","dyadic","fallback"))
    return dict(counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(run(sys.argv[1],None))
