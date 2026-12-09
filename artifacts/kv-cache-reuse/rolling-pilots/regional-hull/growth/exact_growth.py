#!/usr/bin/env python3
"""Exact lazy geometric marks for the growing hull reader's all-light branch."""

import argparse
import math
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
import json
from pathlib import Path
import random
import sys

import numpy as np

from growing_fixture import words
from hull_hybrid import HullAccess, CannotIssue, range_certificate, is_certificate, exact_pivot, pack_ball, read_ball


class Bits:
    def __init__(self,rng):
        self.rng=rng
        self.size=self.prefix=0

    def extend(self,n):
        if n>self.size:
            plus=n-self.size
            self.prefix=(self.prefix<<plus)|self.rng.getrandbits(plus)
            self.size=n

    def compare(self,lower,upper,bits):
        self.extend(bits)
        observed=self.prefix>>(self.size-bits)
        if observed+1<=lower:
            return True
        if observed>=upper:
            return False
        return None


def survival(exponent,log_inverse,bits):
    """Outward fixed-point interval for (1 - 2^-log_inverse)^exponent."""
    unit=1<<bits
    assert bits>=log_inverse and exponent>=0
    low=high=unit
    a=b=unit-(1<<(bits-log_inverse))
    while exponent:
        if exponent&1:
            low=(low*a)//unit
            high=min(unit,-((-high*b)//unit))
        exponent>>=1
        if exponent:
            a=(a*a)//unit
            b=min(unit,-((-b*b)//unit))
    return low,high


def next_gap(remaining,log_inverse,stream):
    uniform=Bits(stream)
    bits=max(64,4*(remaining+1).bit_length(),log_inverse)
    lo,hi=0,remaining+1
    while hi-lo>1:
        mid=(lo+hi)//2
        lower,upper=survival(mid,log_inverse,bits)
        hit=uniform.compare(lower,upper,bits)
        if hit is None:
            bits+=32
            continue
        if hit:
            lo=mid
        else:
            hi=mid
    return lo,uniform.size


def sparse_rows(pool,log_inverse,rng):
    result=[]
    attempts=bits=0
    start=0
    while start<pool:
        gap,used=next_gap(pool-start,log_inverse,rng)
        attempts+=1
        bits+=used
        start+=gap
        if start<pool:
            result.append(start)
            start+=1
    return result,attempts,bits


def hit_mask(paid,pivot,theta,uniform):
    """Compare one shared conditional U/t against four exact native weights."""
    bits=64
    result=[None]*len(paid)
    two=Decimal(2)
    while True:
        uniform.extend(bits)
        n=uniform.prefix
        d=uniform.size
        precision=24+(d*32)//100
        nearest=Context(prec=precision)
        lower=Context(prec=precision,rounding=ROUND_FLOOR)
        upper=Context(prec=precision,rounding=ROUND_CEILING)
        denom=Decimal(1<<d)
        u_l=lower.divide(Decimal(n),denom)
        u_u=upper.divide(Decimal(n+1),denom)
        # Decimal ln and sqrt are nearest-rounded. Enclose each with its
        # two adjacent Decimal numbers, then continue with directed ops.
        log_u=nearest.next_plus(nearest.ln(u_u))
        log_l=Decimal("-Infinity") if n==0 else nearest.next_minus(nearest.ln(u_l))
        logarithm=nearest.ln(two)
        l2,l2hi=nearest.next_minus(logarithm),nearest.next_plus(logarithm)
        root=nearest.sqrt(Decimal(128))
        s_l=lower.multiply(nearest.next_minus(root),Decimal(1<<266))
        s_u=upper.multiply(nearest.next_plus(root),Decimal(1<<266))
        assert theta>=0
        t_l=lower.multiply(Decimal(theta),l2)
        t_u=upper.multiply(Decimal(theta),l2hi)
        for h in range(len(paid)):
            if result[h] is not None:
                continue
            x=Decimal(int(paid[h])-int(pivot[h]))
            assert x<=0
            zlo=lower.subtract(lower.divide(x,s_l),t_u)
            zhi=upper.subtract(upper.divide(x,s_u),t_l)
            if log_u<=zlo:
                result[h]=True
            elif log_l>=zhi:
                result[h]=False
        if not any(x is None for x in result):
            return np.asarray(result,dtype=bool)
        bits+=32


def grow(family,index,q,key,val,m,n,scale,word_ball,budget,rng):
    p,iv=family.p,family.iv
    center,radius=read_ball(p,word_ball)
    keys=family.walker.KeyReads(q,key,m,n)
    vals=family.issuer.ValueStore(val[:n],m)
    assert scale>=4
    # Full horizon j=0,...,8, with t=8/tau_0 and tau_8*t=2.
    # The exact witness pivot gives normalized weight <=1 everywhere.
    log_inverse=scale-3
    base_price=lambda:sum(index.price().values())+len(word_ball)

    def check_budget(extra=0):
        if base_price()+(len(keys.dots)+len(vals.stored)+n-m+extra)*p.ROW>budget:
            raise CannotIssue("paid sparse budget exhausted")
    try:
        if index.reason:
            raise CannotIssue(index.reason)
        if n<=m:
            raise CannotIssue("exact suffix missing")
        if not is_certificate(range_certificate(center,radius,center.astype("<f4"),iv)):
            raise CannotIssue("word range insufficient for scaled fixture")
        keys.read([0])
        check_budget()
        class PivotCaps:
            roots=index.roots

            def get(self,node):
                y=index.get(node)
                check_budget()
                return y

        wins,raw,_lower,shift=exact_pivot(family.walker,PivotCaps(),keys)
        check_budget()
        low,gaps,gap_bits=sparse_rows(m,log_inverse,rng)
        check_budget(extra=len(low))
        keys.read(low)
        chosen=[[] for _ in q]
        mark_bits=0
        audit_marks=[]
        for row in low:
            u=Bits(rng)
            hits=hit_mask(keys.dots[row],raw,3,u)
            mark_bits+=u.size
            audit_marks.append((row,u.prefix,u.size))
            for h,hit in enumerate(hits):
                if hit:
                    chosen[h].append(row)
        wt=np.exp(np.asarray([keys.nominal[i] for i in keys.tail]).T-shift[:,None])
        den,num=wt.sum(axis=1),wt@vals.tail
        tau=float(1<<scale)
        outputs,ratios=[],[]
        for h,ids in enumerate(chosen):
            values=vals.rows(ids)
            check_budget()
            y=((num[h]+tau*values.sum(axis=0))/(den[h]+tau*len(ids))).astype("<f4")
            ratio=range_certificate(center,radius,y,iv)
            if not is_certificate(ratio):
                y=center.astype("<f4")
                ratio=range_certificate(center,radius,y,iv)
            assert is_certificate(ratio)
            outputs.append(y)
            ratios.append(ratio)
        output=np.asarray(outputs,dtype="<f4")
        return dict(pool=m,stops=[0]*len(q),pivot=wins,high_candidates=0,small_mark_proposals=len(low),
                    geometric_calls=gaps,geometric_bits=gap_bits,refined_mark_bits=mark_bits,
                    caps=len(index.upper_touched),fine_codes=16*len(index.blocks),unopened_frontier=index.unseen_frontier(),
                    paid_K_B=base_price()+len(keys.dots)*p.ROW,
                    paid_V_B=(len(vals.stored)+n-m)*p.ROW,norm_B=128,
                    actual_FP32_sha256=p.prior.sha(output.tobytes()),output_word_bound=ratios,
                    hit_hashes=[p.prior.sha(np.asarray(ids,dtype="<u8").tobytes()) for ids in chosen],
                    hit_counts=[len(rows) for rows in chosen],fallback=None),(output,audit_marks,chosen)
    except (CannotIssue,family.ph.ReaderDomainError) as error:
        out,ratios=family.completion.dense_words(q,p.prior.decode(key[:n]),p.prior.decode(val[:n]),iv,family.gate)
        return dict(pool=m,paid_K_B=base_price()+(len(keys.dots)+n)*p.ROW,
                    paid_V_B=(len(vals.stored)+n-m+n)*p.ROW,norm_B=128,output_word_bound=ratios,
                    actual_FP32_sha256=p.prior.sha(out.tobytes()),fallback=str(error)),(out,[],[])


def audit(h,q,key,val,bag,result):
    out,seen,chosen=bag
    m=result["pool"]
    values=h.p.prior.decode(val)
    full=q@h.p.prior.decode(key).T/np.sqrt(128)
    w=np.exp(full-full.max(1,keepdims=True))
    correct=[[] for _ in q]
    for row,raw,bits in seen:
        # This nominal observer is separated from the paid query. The
        # interval proof in the reader makes the actual membership decision.
        u=np.ldexp(float(raw)+.5,-bits)
        margin=w[:,row]-8*u
        assert np.abs(margin).min()>1.e-13
        for hd in np.flatnonzero(margin>0):
            correct[hd].append(row)
    assert correct==chosen
    dense=(w@values)/w.sum(1,keepdims=True)
    r=np.sqrt((w@(values**2).sum(1))/w.sum(1))
    err=np.linalg.norm(out-dense,axis=1)/r
    assert np.all(err<=result["output_word_bound"])
    result["observed_RMS"]=err.tolist()
    result["observer_pool"]=m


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
    results=[]
    for m in a.sizes:
        assert m>0 and (m&(m-1))==0
        n=m+64
        q,k,v,center,books,bank,bits=words(h,m)
        radius=float(h.iv.distance_upper(h.p.prior.decode(v),center[None,:]).max())
        writer=h.Writer(books,h.ph.Records(bank,bits),(0,1))
        writer.write(k,m,v)
        index=HullAccess(h,writer,q,0)
        exp=(m.bit_length()-1)//2
        rng=random.Random(9621451+17*m)
        budget=(1<<18)+1024*math.isqrt(math.isqrt(m**3))
        ball=pack_ball(h.p,center,radius)
        row,info=grow(h,index,q,k,v,m,n,exp,ball,budget,rng)
        assert row["fallback"] is None and row["pivot"]==[0]*4
        audit(h,q,k,v,info,row)
        if m==a.sizes[0]:
            fallback=HullAccess(h,writer,q,0)
            separate=random.Random(1234)
            bound,exact=grow(h,fallback,q,k,v,m,n,exp,ball,180000,separate)
            assert bound["fallback"]=="paid sparse budget exhausted"
            assert max(bound["output_word_bound"])<=.05
            row["budget_fallback_fixture"]=bound
        row["sparse_budget_B"]=budget
        row["scaling"]=exp
        row["tau_first"]=1<<exp
        row["word_ball_write_B"]=len(ball)
        row["word_ball_input_if_unfused_V_B"]=n*256
        row["publication"]=writer.history.copy()
        results.append(row)
        print(m,row["paid_K_B"],row["small_mark_proposals"],row["fine_codes"],
              row["hit_counts"],row["output_word_bound"],flush=True)
    with a.out.open("x") as f:
        json.dump(dict(results=results,hull_source_sha256=h.p.prior.digest(a.family/"paired_hull.py"),
                       scope="Exact direction and membership comparisons under iid-bit law. Seeded finite replay of sparse proposals, canonical pivot and deterministic value ball."),
                  f,indent=2,sort_keys=True,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    main()
