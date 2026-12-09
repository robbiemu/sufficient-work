"""Exact-binomial residual-mass audit on mark-blind frozen high-row grants."""
from fractions import Fraction as F
from functools import lru_cache
import argparse
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys

import numpy as np


def load(name, path):
    s=importlib.util.spec_from_file_location(name,path)
    mod=importlib.util.module_from_spec(s)
    s.loader.exec_module(mod)
    return mod


def cp_hi(n,x,risk):
    """Return an upward dyadic upper limit with the endpoint CDF rechecked in integers."""
    if x==n:
        return F(1)
    coeff=np.array([math.lgamma(n+1)-math.lgamma(j+1)-math.lgamma(n-j+1) for j in range(x+1)])
    jarr=np.arange(x+1)
    lo,hi=0.,1.
    for _ in range(52):
        z=(lo+hi)/2
        logs=coeff+jarr*math.log(z)+(n-jarr)*math.log1p(-z)
        top=logs.max()
        cdf=math.log(np.exp(logs-top).sum())+top
        if cdf>math.log(float(risk)):
            lo=z
        else:
            hi=z
    den=2**20
    j=math.ceil(hi*den)
    while j<den:
        term=(den-j)**n
        total=term
        for h in range(x):
            term=term*(n-h)*j//((h+1)*(den-j))
            total+=term
        if total*risk.denominator <= den**n*risk.numerator:
            break
        j+=1
    return F(j,den)


def main():
    ap=argparse.ArgumentParser()
    for arg in ("repo","archive","out"):
        ap.add_argument(arg,type=Path)
    ap.add_argument("--offset",type=int,choices=(0,383),required=True)
    ap.add_argument("--audit-count",type=int,default=2048)
    ap.add_argument("--powers",type=int,nargs="+",default=[16,18])
    args=ap.parse_args()
    work=args.repo/"artifacts/kv-cache-reuse/rolling-pilots"
    sys.path.insert(0,str(work/"progressive-prefix"))
    import progressive_rows as p
    import kv_cert_intervals as iv
    a=load("checked_approximate",work/"bound-slack/approximate/approximate_slack.py")
    gate=load("retained_gate",work/"directed-sampled-output/gate.py")
    issuer=load("issuer",work/"directed-sampled-output/replay.py")
    a.p,a.iv,a.gate=p,iv,gate
    gate.logs=a.budgets
    issuer.p,issuer.iv=p,iv
    issuer.glo,issuer.ghi=grid=gate.exact_grid(p.GRID)
    assert hashlib.sha256(args.archive.read_bytes()).hexdigest()==p.prior.TEST_SHA
    off=args.offset
    with np.load(args.archive,allow_pickle=False) as z:
        n=int(z["query_positions"][off])+1
        m=(n-64)//128*128
        q=p.prior.decode(z["q"][off,:4])
        k,v=z["k"][:n,0],z["v"][:n,0]
    seed=p.ref.seed_for(("smollm3","pg19",65536,17,0,n-1),0)
    # Dense calculation below is the explicitly unfunded high-row oracle.
    key=p.prior.decode(k)
    dots=np.concatenate([tile for _,tile in iv.iter_bf16_dots(q,key)],axis=1)
    paid_witness=dots[:,np.r_[0,m:n]].max(1)
    assert np.array_equal(paid_witness,dots.max(1))
    wlo,whi=iv.exp_bounds(*iv.shifted_dot_bounds(dots[:,:m],paid_witness,128))
    vmax=float(iv.norm_bounds(p.prior.decode(v[:m]))[1].max())
    pivrows=dots.argmax(1)
    pll,phi=a.logs_exp(q,key[pivrows])
    a.LEAF=1
    a.SLACK=(1.,)
    a.PROB=F(3,400)  # omitted-HT and count event; independent audit gets 1/400.
    risk=F(1,400)
    @lru_cache(maxsize=1)
    def dense():
        return a.full_completion(q,k,v)
    results=[]
    for bpower in args.powers:
        cap=2.**(-bpower)
        high=(whi>=cap).any(0)
        assert np.array_equal(high,(wlo>=cap).any(0))
        omitted=np.flatnonzero(~high)
        # The paid pivot endpoints also prove the native high oracle recovers every
        # true maximizing row. The sparse mask is generated without original marks.
        assert np.all(whi[:,omitted]<cap)
        ns=args.audit_count
        rng=np.random.Generator(np.random.Philox([0xBE4A9137,off,bpower,ns]))
        draws=omitted[rng.integers(len(omitted),size=ns)]
        clock=rng.integers(0,2**32, size=ns,dtype=np.uint64).astype(np.float64)*2.**-32
        counts=(clock[None,:] <= whi[:,draws]/cap).sum(1)
        limits=[cp_hi(ns,int(x),risk) for x in counts]
        audited=np.unique(draws)
        sublower=iv.positive_sum_bounds(wlo[:,audited])[0]
        priorB=[pup*len(omitted)*F(cap) for pup in limits]
        afterB=[max(F(0),b-F(float(sub))) for b,sub in zip(priorB,sublower)]
        B=np.asarray([gate.float_up(x) for x in afterB])
        retained=np.union1d(np.flatnonzero(high),audited)
        # Existing issuer's table slots carry the single granted unopened per-row
        # upper bound. They are scratch equivalents of four scalar caps, not postings.
        pseudo=np.broadcast_to(iv.up(phi.diagonal()*cap)[:,None],(4,m))
        assert np.all(pseudo[:,0]<pll.diagonal())
        a.ordinary_upper=lambda *args: B.copy()
        state=a.evaluate(q,k,v,pseudo,retained,len(retained),m,n,seed,vmax,grid,issuer,0)
        assert state["paid_K_B"]==(n-m+len(retained))*256
        a.audit(state,q,k,v,m,n,seed,0,dense)
        actual=iv.positive_sum_bounds(whi[:,~np.isin(np.arange(m),retained)])[1]
        assert np.all(actual<=B)  # observation on this audit stream
        data=dict(offset=off,power=bpower,cap=cap,high_count=int(high.sum()),n=n,m=m,ns=ns,
                  witness=pivrows.tolist(),unique_audit=len(audited),counts=counts.tolist(),limit=list(map(float,limits)),
                  audit_B_before_subtraction=list(map(float,priorB)),B=B.tolist(),
                  actual_unopened_mass_upper_for_validation=actual.tolist(),state=state)
        results.append(data)
        arm=state["arms"][0]
        print(off,bpower,len(retained),B.tolist(),arm["unavailable"] or arm["stops"],state["paid_K_B"],arm.get("V_B"),flush=True)
    with args.out.open("x") as f:
        json.dump(results,f,indent=2,sort_keys=True)
        f.write("\n")


if __name__=="__main__":
    main()
