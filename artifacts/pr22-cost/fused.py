"""One product pair for the exact-first, bounded-second service.

This adapter implements the call sequences of bounded_cost and price_first. The
physical work for both tasks is charged at the first logical request. On a
tight ceiling only the outstanding second task is finished.
"""
from ctypes import c_int
from math import isqrt
from time import perf_counter_ns as clock

import numpy as np
import products as p


def cost_cell(v, q):
    t = p._ticks(v,532)
    a = (t+(1 << 39)-1) >> 39
    cross = isqrt(q*(t+a))
    return t, a+2*(cross+int(cross*cross < q*(t+a)))+q


def radius(estimated):
    # Dot grid for leading digits is exact. Only the norm bound itself
    # needs rounding protection here.
    q = p._ticks(estimated,532)
    return q + ((q+(1 << 40)-1) >> 40)


class Bank(p._Source):
    def prepare(self, lib, part, exact, ns):
        # Both halves use digits even for an enclosure. The journal
        # reconstructs a cache from the logical per-task call sequence.
        super().prepare(lib,part,True,ns)


class Paired(p.Engine):
    def __init__(self, libpath, kernel, route="repair", endpoint=False):
        self.endpoint = endpoint
        super().__init__(libpath,kernel,route)
        args = self.lib.exact_bf.argtypes
        # m, k, e, sparse, offset, choices, mask bits, grid, shape, remaining arrays
        flags = np.ctypeslib.ndpointer(dtype=np.uint8, ndim=1, flags=("C_CONTIGUOUS","ALIGNED"))
        self.lib.finish_half.argtypes = [c_int]*6 + [flags] + [args[6],c_int,c_int] + args[8:]
        vec = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS","ALIGNED"))
        out = np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags=("C_CONTIGUOUS","ALIGNED","WRITEABLE"))
        self.lib.leading_loss.argtypes = [c_int,args[6],c_int,*args[8:10],vec,vec,*args[-4:-1],out]
        self.lib.finish_half.restype = self.lib.leading_loss.restype = c_int

    def inputs(self, raw):
        return Bank(raw,127)

    def exact(self, w, x, offset, mask=None):
        m, k = w.raw.shape
        same, sparse, e = w.target
        assert x is same and offset in (0,32)
        choices = 2 if mask is None else 1
        assert mask is None or 0 <= mask < 1 << (m//64)
        flags = np.empty(0,np.uint8) if mask is None else np.array(
            [(mask>>i)&1 for i in range(m//64)],np.uint8)
        digits = np.zeros((m//64,choices,1,4),np.uint64)
        rc = self.lib.finish_half(m,k,e,int(sparse),offset,choices,flags,w.grid,*w.grid.shape,
                w.info,x.info,w.ar,w.br,w.hi,w.lo,x.hi,x.lo,w.dots,w.units,x.units[0],digits)
        if rc == 1:
            raise p.repair.Fallback("original")
        p.repair.status(rc)
        sums = digits[...,3].astype(object)
        for j in (2,1,0):
            sums = sums*(1 << 64) + digits[...,j]
        return p._exact_rows(sums,e)

    def _short(self, w, x, s, dots, sw, sx, report):
        # Same admission and sparse/compact rule as the full exact control.
        t = clock()
        m,k = w.raw.shape
        assert dots.shape == (2*m,64) and s == slice(0,64)
        e = min(-48, int(w.info[:,0].min())+int(x.info[:,0].min()))
        shift = -48-e
        if shift>117 or ((1 << 31)*int(sw.max())*int(sx.max()) << shift) >= 1 << 118:
            report["ns"]["original"] += clock()-t
            raise p.repair.Fallback("decoded")
        a,b = int(w.info[:,2].sum()),int(x.info[:,2].sum())
        work = 128*a + m*b
        sparse = self.route == "repair" and 64*work <= m*64*k
        if sparse:
            u,v = w.hi,x.hi
            w.ar = w.br = np.empty(0,np.int32)
        else:
            u,w.ar = p._compact(w.hi,w.lo,w.info)
            v,w.br = p._compact(x.hi,x.lo,x.info)
        w.grid,w.dots,w.target = u @ v.T,dots,(x,sparse,e)
        report.update(route="repair" if sparse else "compact", nnz=[a,b], unit=e,
                      shape=[*w.grid.shape,k], grid_bytes=w.grid.nbytes+dots.nbytes)
        report["ns"]["original"] += clock()-t
        t = clock()
        try:
            rows = self.exact(w,x,0)
            if self.endpoint:
                return rows
            costs = np.empty((m//64,3),np.float64)
            p.repair.status(self.lib.leading_loss(m,w.grid,w.grid.shape[1],w.info,x.info,
                                            w.mx,x.mx,dots,sw,sx,costs))
            for tile, (bound,left,right) in zip(rows,costs.tolist(),strict=True):
                q = radius(bound)
                tile[0].append(cost_cell(left,q))
                tile[1].append(cost_cell(right,q))
            return rows
        finally:
            report["ns"]["losses"] += clock()-t

    def run(self, w, x, mode="exact", side="both", mask=None):
        start = clock()
        if side == "first":
            assert mask is None and mode=="exact" and not hasattr(w,"second")
            rows, report = super().run(w,x,"exact","both")
            w.finished = report["fallback"]
            w.second = None
            if w.finished:
                w.target = (x,None,None)
            if not self.endpoint or w.finished:
                w.second = [[[option.pop()] for option in pair] for pair in rows]
            report.update(n=32,side=side,physical_n=64,stage="joint")
        else:
            assert side=="second" and w.target[0] is x
            assert (mask is not None)==self.endpoint
            report = dict(n=32,side=side,mode=mode,physical_n=0,ns={},
                          choices=1 if self.endpoint else 2,fallback=False)
            if mode=="bounds":
                assert not self.endpoint and w.second is not None
                rows = w.second
                report.update(route="exact_copy" if w.finished else "leading",stage="handoff")
                if not w.finished:
                    w.second = None
            else:
                assert mode=="exact"
                if w.finished:
                    rows = w.second
                    report.update(route="exact_copy",stage="reuse")
                else:
                    assert w.second is None
                    report.update(route="repair" if w.target[1] else "compact",
                                  reused_target=True,stage="finish",unit=w.target[2])
                    try:
                        rows = self.exact(w,x,32,mask)
                    except p.repair.Fallback as err:
                        report.update(reason=str(err),reused_target=False)
                        rows = p._fallback(w,x,slice(32,64),w.dots[:,32:],w.units,x.units[0,32:],report)
                        w.finished = True
                        w.second = rows
                    report["ns"]["losses"] = clock()-start
                if mask is not None:
                    if w.finished:
                        rows = [[tile[(mask>>i)&1]] for i,tile in enumerate(rows)]
                    for tile in rows:
                        assert len(tile)==1
                        tile.append(tile[0].copy())
        report["ns"]["total"] = clock()-start
        return rows,report
