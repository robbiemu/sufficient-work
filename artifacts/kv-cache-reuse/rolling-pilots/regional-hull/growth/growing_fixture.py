#!/usr/bin/env python3
"""Native-BF16 structured scaling fixture for the paid hull/clock reader."""

import argparse
from pathlib import Path
import json
import sys

import numpy as np

from hull_hybrid import HullAccess,serve,pack_ball


def bf16_exact(x):
    f=np.asarray(x,dtype="<f4")
    raw=(f.view("<u4")>>16).astype("<u2")
    assert np.array_equal((raw.astype("<u4")<<16).view("<f4"),f)
    return raw


def words(h,m):
    n=m+64
    key=np.zeros((n,128),dtype="f8")
    value=np.zeros_like(key)
    row=np.arange(n)
    for j in range(8):
        key[:,j]=((row*(1+2*j)+j)%17-8)/8
    key[0,:8]=24.
    q=np.zeros((4,128),dtype="f8")
    q[np.arange(4),np.arange(4)]=1.
    q[np.arange(4),np.arange(4)+4]=.125
    center=np.zeros(128,dtype="f8")
    center[16]=1.
    value[:,16]=1.+((row%3)-1)/128
    value[:,17]=((row%5)-2)/128
    assert np.all(np.linalg.norm(value-center,axis=1)<.02)
    book=np.zeros((),dtype=h.POLY)
    book["a"]=h.qgrid(q,h.BASIS_SHIFT)
    book["M"]=np.repeat(h.qgrid(np.eye(128),h.BASIS_SHIFT)[None],4,axis=0)
    books=[book.tobytes(),book.tobytes()]
    bank=np.eye(128,dtype=np.int64)*512
    bits=np.full(128,2,dtype=np.int64)
    return q,bf16_exact(key),bf16_exact(value),center,books,bank,bits


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("repo","cfg","family","out"):
        ap.add_argument(name,type=Path)
    ap.add_argument("--sizes",type=int,nargs="+",default=(4096,16384,65536))
    a=ap.parse_args()
    assert __debug__
    sys.path.insert(0,str(a.family))
    import paired_hull as h

    h.configure(a.repo,a.cfg)
    p,iv,ph=h.p,h.iv,h.ph
    base_grid=p.GRID
    lo,hi=h.issuer.glo,h.issuer.ghi
    results=[]
    for m in a.sizes:
        n=m+64
        q,key,val,center,books,bank,bits=words(h,m)
        # The predeclared native writer can maintain the maximum radius
        # independently of any serving marks, exactly as for its V norm.
        radius=float(iv.distance_upper(p.prior.decode(val),center[None,:]).max())
        write=h.Writer(books,ph.Records(bank,bits),(0,1))
        write.write(key,m,val)
        vmax=float(np.frombuffer(write.norm,dtype="<f8",count=1)[0])
        power=(m.bit_length()-1)//2
        steps=9
        p.GRID=np.ldexp(base_grid[:steps],power)
        h.issuer.glo=np.ldexp(lo[:steps],power)
        h.issuer.ghi=np.ldexp(hi[:steps],power)
        t=2./float(h.issuer.glo[-1])
        seed=p.ref.seed_for(("smollm3","growing-fixture",m,17,0,n-1),0)
        index=HullAccess(h,write,q,0)
        ball=pack_ball(p,center,radius)
        res,working=serve(h,index,q,key,val,m,n,vmax,seed,t,1<<60,ball)
        assert res["fallback"] is None
        assert res["stops"]==[0]*4 and res["pivot"]==[0]*4 and res["high_calls"]==0
        tape=p.ref.ClockForest(p.ref.dyadic_roots(m),seed).complete(m)
        dense_score=q@p.prior.decode(key).T/np.sqrt(128)
        w=np.exp(dense_score-dense_score.max(1,keepdims=True))
        j=np.zeros(4,dtype=np.int64)
        true_entries=np.where(w[:,:m]/tape>=p.GRID[0],0,p.END)
        transcript=p.prior.transcript(true_entries,w[:,:m]>=p.GRID[0])
        ref=dict(stops=j.tolist(),transcript=transcript,shared_mark_sha256=p.prior.sha(tape.astype("<f8").tobytes()))
        h.walker.validate(res,working,q,key,val,m,n,seed,ref)
        assert res["same_nominal_stops"] and res["same_nominal_transcript"]
        assert max(res["upper_RMS"])<.05 and res["low_entries"]==int(np.count_nonzero(tape<=t))
        res.update(pool=m,visible=n,temperature_start=float(p.GRID[0]),
                   published_value_radius=radius,publication=write.history.copy())
        if m==a.sizes[0]:
            guard=HullAccess(h,write,q,0)
            dense,_=serve(h,guard,q,key,val,m,n,vmax,seed,t,200000,ball)
            assert dense["fallback"]=="paid sparse budget exhausted"
            assert max(dense["upper_RMS"])<.05
            res["budget_fixture"]=dense
            zeroval=np.zeros_like(val)
            zero_writer=h.Writer(books,ph.Records(bank,bits),(0,1))
            zero_writer.write(key,m,zeroval)
            zero_guard=HullAccess(h,zero_writer,q,0)
            empty_norm,_=serve(h,zero_guard,q,key,zeroval,m,n,0.,seed,t,1<<60)
            assert empty_norm["fallback"]=="zero or invalid sealed value norm"
            assert empty_norm["upper_RMS"]==[0.]*4
            res["zero_value_fixture"]=empty_norm
        results.append(res)
        print(m,res["paid_K_B"],res["low_entries"],res["distinct_fine_codes"],
              res["clock_states"],res["upper_RMS"],flush=True)
    with a.out.open("x") as f:
        json.dump(dict(results=results,scope="Native BF16 dyadic family with shared exact marks, sink pivot and verified nonconstant small-ball values.",
                       hull_source_sha256=p.prior.digest(a.family/"paired_hull.py")),f,
                  indent=2,sort_keys=True,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    main()
