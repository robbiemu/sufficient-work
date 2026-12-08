#!/usr/bin/env python3
"""Paid hull, exact pivot and a chronological low-mark complement."""

import argparse
from bisect import bisect_right
from fractions import Fraction
import math
import json
from pathlib import Path
import struct
import sys
from types import SimpleNamespace

import numpy as np


class CannotIssue(Exception):
    pass


class HullAccess:
    def __init__(self, family, writer, q, phase):
        self.h,self.w,self.q,self.phase=family,writer,q,phase
        self.ph=family.ph
        self.width=family.frontier_width(writer.raw_m)
        self.upper={}
        self.fine={}
        self.blocks={}
        self.code_lines=set()
        self.page_lines=set()
        self.fine_bank_paid_B=0
        self.touched=set()
        self.upper_touched=set()
        self.coarse_bank=0
        self.reason=None
        self.roots=[]
        try:
            self.read_directory()
        except family.ph.ReaderDomainError as exc:
            self.reason=str(exc)

    def read_directory(self):
        writer,family=self.w,self.h
        magic,version,d,heads,width,record,pool,_,_,span,off=struct.unpack_from(
            '<8sI4HQQQQ?',bytes(writer.header))
        family.domain((magic,version,d,heads,width,record,pool,span)==
                      (b'KHULL001',1,128,4,family.TERMS,family.REGION.itemsize,writer.raw_m,self.width),
                      "inconsistent paid hull directory")
        family.domain(not off,"published packed index disabled")
        bank=writer.books[self.phase]
        self.coarse_bank=len(bank)
        self.coef=family.coeffs(self.q,bank)
        start=0
        for exponent in range(self.width.bit_length()-1,6,-1):
            width=1<<exponent
            while start+width<=writer.raw_m:
                self.roots.append((start,width))
                start+=width
        assert start==writer.raw_m

    def top(self,node):
        h=self.h
        if node not in self.upper:
            start,width=node
            item=h.REGION.itemsize
            stream=self.w.records[width,self.phase]
            pos=start//width*item
            self.upper_touched.add(node)
            raw=bytes(stream[pos:pos+item])
            assert len(raw)==item
            x=np.frombuffer(raw,dtype=h.REGION,count=1)
            self.upper[node]=h.bound(x,self.q,self.coef)[:,0]
        return self.upper[node]

    def page(self,page):
        if page not in self.fine:
            ph=self.ph
            packed=self.w.fine
            local=SimpleNamespace(**packed.__dict__)
            local.m=128
            b=page*ph.PAGE_TYPE.itemsize
            e=b+ph.PAGE_TYPE.itemsize
            local.rails=memoryview(packed.rails)[b:e]
            start=page*128*packed.per_row
            local.codes=memoryview(packed.codes)[start:start+128*packed.per_row]
            local.global_grid=packed.global_grid
            self.page_lines.update(range(b//128,(e-1)//128+1))
            self.fine_bank_paid_B=ph.align(len(packed.basis_B)+len(packed.widths_B)+len(packed.global_grid()))
            self.fine[page]=ph.Reader(local,self.q)
        return self.fine[page]

    def get(self,node):
        self.touched.add(node)
        start,width=node
        if width>=128:
            return self.top(node)
        region=self.top(((start//128)*128,128))
        if width>=16:
            return region
        b=start//16
        page=b//8
        ph=self.ph
        if b not in self.blocks:
            local=self.page(page)
            row,_=local.block(b%8)
            self.code_lines.update(page*(128*self.w.fine.per_row//128)+i for i in local.open_code_lines)
            self.blocks[b]=row
        chunk=self.blocks[b][:,start%16:start%16+width]
        return np.minimum(region,chunk.max(axis=1))

    def unseen_frontier(self):
        starts=[a for a,_ in self.roots]
        bought={bisect_right(starts,16*b)-1 for b in self.blocks}
        return len(starts)-len(bought)

    def price(self):
        return dict(coarse_bank=self.coarse_bank,directory=128,
                    coarse_records=self.h.REGION.itemsize*len(self.upper_touched),
                    fine_bank=self.fine_bank_paid_B,
                    rail_lines=128*len(self.page_lines),fine_codes=128*len(self.code_lines))


class MarkReads:
    def __init__(self,issuer,iv,m,seed):
        self.issuer,self.iv=issuer,iv
        self.tape=issuer.TapeOracle(m,seed)
        self.roots=self.tape.partition
        self.starts=[i for i,_ in self.roots]

    def get(self,node):
        if node in self.tape.exposed:
            return self.issuer.mark(self.tape,node)
        wanted,span=node
        key=self.roots[bisect_right(self.starts,wanted)-1]
        assert key[0]<=wanted and wanted+span<=key[0]+key[1]
        while key!=node:
            left,right=self.tape.children(key)
            key=left if wanted<right[0] else right
        return self.issuer.mark(self.tape,node)

    def low_rows(self,t):
        q=list(self.roots)
        found={}
        while q:
            a,w=q.pop()
            u=self.issuer.mark(self.tape,(a,w))
            if self.iv.down(u)>t:
                continue
            if w==1:
                found[a]=u
            else:
                q.extend(self.tape.children((a,w)))
        return found


def exact_pivot(walker,access,keys):
    _,dot,_,_=walker.pivot(access.roots,access,keys)
    # Due to the outward >= tie check, all winning rows are in the paid set.
    row=[int(min(i for i,term in keys.dots.items() if term[h]==w)) for h,w in enumerate(dot)]
    return row,dot,np.asarray([keys.lower[i][h] for h,i in enumerate(row)]),np.asarray(
        [keys.nominal[i][h] for h,i in enumerate(row)])


def samples(candidates,keys,pivot_D,issuer,walker,marks,lo,hi):
    if not candidates:
        return {}
    ids=list(candidates)
    keys.read(ids)
    wl,wu=walker.exact_weights(keys,ids,pivot_D)
    u=np.asarray([marks[i] for i in ids])
    first_l,first_h=issuer.entry_bounds(wl,wu,u)
    hot_l=np.searchsorted(-lo,-wu)
    hot_h=np.searchsorted(-hi,-wl)
    return {row:(wl[:,i],wu[:,i],first_l[:,i],first_h[:,i],hot_l[:,i],hot_h[:,i])
            for i,row in enumerate(ids)}


def pack_ball(p,center,radius):
    native=(np.asarray(center,dtype="<f4").view("<u4")>>16).astype("<u2")
    assert native.shape==(128,) and np.array_equal(p.prior.decode(native),center)
    return (native.tobytes()+struct.pack("<d",float(radius))).ljust(384,b"\0")


def read_ball(p,data):
    assert len(data)==384
    center=p.prior.decode(np.frombuffer(data,dtype="<u2",count=128))
    radius=struct.unpack_from("<d",data,offset=256)[0]
    assert np.isfinite(radius) and radius>=0.
    return center,radius


def range_certificate(center,radius,x,iv):
    # The exact original weighted mean is in the same ball. The reverse
    # triangle inequality gives a weighted RMS lower bound.
    lo=iv.down(iv.norm_bounds(center)[0]-radius)
    if lo<=0.:
        return float("inf")
    distance=iv.distance_upper(x.astype("f8")[None,:],center[None,:])[0]
    return float(iv.up(iv.up(radius+distance)/lo))


def is_certificate(limit):
    return math.isfinite(limit) and 20*Fraction(limit)<=1


def serve(family,access,q,k,v,m,n,vmax,seed,cutoff,budget,word_ball=None):
    import heapq
    p,iv=family.p,family.iv
    walker,issuer,gate=family.walker,family.issuer,family.gate
    lo,hi=issuer.glo,issuer.ghi
    ball=read_ball(p,word_ball) if word_ball is not None else None
    tape=MarkReads(issuer,iv,m,seed)
    keys=walker.KeyReads(q,k,m,n)
    vals=issuer.ValueStore(v[:n],m)
    armed=set(range(len(q)))
    path=[]
    stage_by_head={}
    words_by_head={}
    checked={}
    def summary_price():
        return access.price() | ({"value_ball":len(word_ball)} if word_ball is not None else {})

    def overhead():
        return sum(summary_price().values())+(len(keys.dots)+len(vals.stored)+n-m)*p.ROW

    def headroom():
        if overhead()>budget:
            raise CannotIssue("paid sparse budget exhausted")

    try:
        if access.reason:
            raise CannotIssue(access.reason)
        if n<=m:
            raise CannotIssue("exact suffix missing")
        if word_ball is None and not (vmax>0.):
            raise CannotIssue("zero or invalid sealed value norm")
        keys.read([0])
        headroom()
        # Wrap cap fetching so pivot work obeys the prescribed traffic limit.
        class PivotCaps:
            roots=access.roots

            def get(self,node):
                result=access.get(node)
                headroom()
                return result

        winners, exact,pivot_L,pivot_nominal=exact_pivot(walker,PivotCaps(),keys)
        headroom()
        tail_l,tail_u=walker.exact_weights(keys,keys.tail,exact)
        nominal_tail=np.exp(np.asarray([keys.nominal[i] for i in keys.tail]).T-pivot_nominal[:,None])
        ticks=(nominal_tail.sum(1),nominal_tail@vals.tail)
        marks=tape.low_rows(cutoff)
        positive=samples(marks,keys,exact,issuer,walker,marks,lo,hi)
        n_low=len(positive)
        headroom()
        anchors=[None]*len(q)
        frontier=[]
        high_calls=0

        def schedule(node,old=None):
            nonlocal high_calls
            b=access.get(node)
            if old is not None:
                b=np.minimum(b,old)
            headroom()
            wp=p.wire.upper_weights(b[:,None],pivot_L)[:,0]
            node_mark=tape.get(node)
            least=max(cutoff,float(iv.down(node_mark)))
            s=np.searchsorted(-lo,-iv.up(wp/least))
            more=min(s[h] for h in armed)
            if more<len(lo):
                heapq.heappush(frontier,(int(more),*node,s,b))
            high_calls+=1

        if cutoff*float(lo[-1])<=1.01:
            for r in access.roots:
                schedule(r)
        for j in range(len(lo)):
            at={}
            while frontier and frontier[0][0]<=j:
                _,a,w,levels,b=heapq.heappop(frontier)
                first=min(levels[h] for h in armed)
                if first>j:
                    if first<len(lo):
                        heapq.heappush(frontier,(int(first),a,w,levels,b))
                elif w==1:
                    if a not in marks:
                        at[a]=tape.get((a,1))
                else:
                    for ch in walker.children((a,w)):
                        schedule(ch,b)
            marks.update(at)
            positive.update(samples(at,keys,exact,issuer,walker,marks,lo,hi))
            ids=np.asarray(sorted(positive),dtype=np.int64)
            fields=np.asarray([positive[row] for row in ids]).T if len(ids) else np.empty((len(q),6,0))
            headroom()
            for h in sorted(armed):
                wl,wu,fl,fh,hl,hh=fields[h]
                hits=fh<=j
                if not np.array_equal(hits,fl<=j) or not np.array_equal(fl[hits],fh[hits]):
                    raise CannotIssue("ambiguous exact sample membership")
                hot=hh[hits]<=j
                if not np.array_equal(hot,hl[hits]<=j):
                    raise CannotIssue("ambiguous heavy cutoff")
                chosen=ids[hits]
                values=vals.rows(chosen)
                headroom()
                nominal=np.exp(np.asarray([keys.nominal[i][h] for i in chosen])-pivot_nominal[h])
                output=issuer.emitted(h,j,ticks,nominal,values,hot)
                wl=np.r_[tail_l[h],wl[hits][hot]]
                wu=np.r_[tail_u[h],wu[hits][hot]]
                marks_light=np.asarray([marks[i] for i in chosen])[~hot]
                limit=float("inf")
                if word_ball is not None:
                    center,radius=ball
                    limit=range_certificate(center,radius,output,iv)
                    if not is_certificate(limit):
                        center_word=center.astype("<f4")
                        center_limit=range_certificate(center,radius,center_word,iv)
                        if center_limit<limit:
                            output,limit=center_word,center_limit
                if not is_certificate(limit):
                    try:
                        rec,anchors[h]=gate.check(j,(lo,hi),vmax,(wl,wu),np.concatenate((vals.tail,values[hot])),
                                                 values[~hot],fh[hits][~hot].astype(np.int64),marks_light,output,anchors[h])
                    except (AssertionError, ArithmeticError) as exc:
                        raise CannotIssue("directed sparse arithmetic unavailable: " + str(exc)) from exc
                    limit=max(e["ratio_upper"] for e in rec["endpoints"]) if rec["passed"] else float("inf")
                path.append((h,j,chosen,chosen[hot]))
                if is_certificate(limit):
                    checked[h]=limit
                    stage_by_head[h]=j
                    words_by_head[h]=output
                    armed.remove(h)
            if not armed:
                break
        if armed:
            raise CannotIssue("grid exhausted")
        out=np.asarray([words_by_head[h] for h in range(len(q))],dtype="<f4")
        price=summary_price()
        res=dict(stops=[stage_by_head[h] for h in range(len(q))],cutoff=cutoff,
                 upper_RMS=[checked[h] for h in range(len(q))],pivot=winners,
                 paid_K_B=sum(price.values())+len(keys.dots)*p.ROW,
                 distinct_fine_codes=16*len(access.blocks),tops=len(access.roots),unopened_frontier=access.unseen_frontier(),
                 coarse_regions=len(access.upper_touched),cap_tests=len(access.touched),
                 paid_raw_K_B=len(keys.dots)*p.ROW,
                 V_B=(len(vals.stored)+n-m)*p.ROW,norm_B=128,
                 low_entries=n_low,high_calls=high_calls,clock_states=len(tape.tape.exposed),
                 output_sha256=p.prior.sha(out.tobytes()),fallback=None,ledger=price)
        return res,(tape.tape,path,out,keys.dots.keys())
    except (CannotIssue,family.ph.ReaderDomainError) as error:
        out,cap=family.completion.dense_words(q,p.prior.decode(k[:n]),p.prior.decode(v[:n]),iv,gate)
        # This fixture actually decodes the full arrays after sparse failure.
        # Charge all the pre-fallback bytes again when their rows are reread.
        price=summary_price()
        raw=len(keys.dots)*p.ROW
        value=(len(vals.stored)+n-m)*p.ROW
        return dict(paid_K_B=sum(price.values())+raw+n*p.ROW,V_B=value+n*p.ROW,
                    norm_B=128,ledger=price,fallback=str(error),paid_raw_K_B=raw,
                    fallback_raw_K_B=n*p.ROW,fallback_raw_V_B=n*p.ROW,pre_fallback_V_B=value,
                    output_sha256=p.prior.sha(out.tobytes()),upper_RMS=cap),None


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("repo","raw","cfg","family","out"):
        ap.add_argument(name,type=Path)
    ap.add_argument("--lengths",type=int,nargs="+",default=(65536,))
    ap.add_argument("--cutoff",type=float,default=1/256)
    ap.add_argument("--budget",type=int,default=1<<60)
    ap.add_argument("--scale-power",type=int,default=0)
    ap.add_argument("--levels",type=int,default=161)
    a=ap.parse_args()
    assert __debug__ and np.__version__=="2.5.5"
    sys.path.insert(0,str(a.family))
    import paired_hull as h

    packet=h.configure(a.repo,a.cfg)
    p,ph,walker=h.p,h.ph,h.walker
    if any(n<65536 for n in a.lengths):
        h.cells.CAL=ph.CAL=tuple(name for name in ph.CAL if name.startswith("ruler"))
    src=packet/"bound-slack/ladder/ladder-pg19-v2.json"
    ledger=json.loads(src.read_bytes())
    proof_path=src.with_name("hierarchical-pg19.json")
    old={(x["case"],x["offset"]):x for x in json.loads(proof_path.read_bytes())["results"]}
    base_grid=p.GRID
    lo,hi=h.issuer.glo,h.issuer.ghi
    assert 1<=a.levels<=len(lo) and 0<a.cutoff<1
    p.GRID=np.ldexp(base_grid[:a.levels],a.scale_power)
    h.issuer.glo,h.issuer.ghi=glo,ghi=np.ldexp(lo[:a.levels],a.scale_power),np.ldexp(hi[:a.levels],a.scale_power)
    cut=2./glo[-1] if glo[-1]>2. else a.cutoff
    results=[]
    for case in ledger["cases"]:
        nominal=case["nominal"]
        if nominal not in a.lengths:
            continue
        phases=(nominal-448,nominal-65)
        arc=a.raw/f"pg19-{nominal}"/"layer_17.npz"
        assert ph.prior.digest(arc)==case["archive_sha256"]
        with np.load(arc,allow_pickle=False) as z:
            key=z["k"][:,0]
            val=z["v"][:,0]
            q=p.prior.decode(z["q"][:,:4])
        h.cells.PHASES["target"]=phases
        basis,widths=ph.train(a.raw,"external-target",256)
        books=h.learn(a.raw,phases,ph.CAL)
        w=h.Writer(books,ph.Records(basis,widths),phases)
        for i,row in enumerate(case["rows"]):
            off=row["offset"]
            m,n=row["pool"],row["visible"]
            for seal in case["publication"]:
                pool=seal["pool"]
                if w.raw_m<pool<=m:
                    w.write(key,pool,val)
            vmax=float(np.frombuffer(w.norm,dtype="<f8",count=1)[0])
            index=HullAccess(h,w,q[off],i)
            seed=p.ref.seed_for(("smollm3","pg19",nominal,17,0,n-1),0)
            res,working=serve(h,index,q[off],key,val,m,n,vmax,seed,cut,a.budget)
            if working is not None:
                walker.validate(res,working,q[off],key,val,m,n,seed,row)
                if a.scale_power==0 and a.levels==161:
                    assert res["same_nominal_stops"] and res["same_nominal_transcript"]
                    assert res["output_sha256"]==old[(case["case"],off)]["output_sha256"]
                    assert res["V_B"]==row["common"]["V_B"]
            res.update(case=case["case"],offset=off,visible=n,pool=m,frontier_width=index.width,
                       split_K_B=row["split"]["query_K_B"],publication=w.history.copy())
            index.fine.clear()
            results.append(res)
            print(nominal,off,res["paid_K_B"],res.get("distinct_fine_codes"),res.get("low_entries"),
                  res["upper_RMS"],res["fallback"],flush=True)
    with a.out.open("x") as f:
        json.dump(dict(results=results,family_sha256=ph.prior.digest(a.family/"paired_hull.py"),
                       thresholds_power=a.scale_power,requested_levels=a.levels,planned_small_mark_cut=cut,
                       budget_B=a.budget,scope="All persistent indicator, hull and keys read on the sparse path; dense fallback charges actual rereads."),
                  f,indent=2,sort_keys=True,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    main()
