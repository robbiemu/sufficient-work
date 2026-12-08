#!/usr/bin/env python3
"""Price native audit and output recovery from an addressed granted high set."""

import argparse
from fractions import Fraction as F
from pathlib import Path
import json
import sys

import numpy as np


def complement_addresses(high, ranks):
    # For the ith sorted high ID h_i, h_i-i counts the complement
    # addresses strictly before it. Count prefix entries with h_i-i<=r.
    result=[]
    visits=0
    for rank in ranks:
        lo,hi=0,len(high)
        while lo<hi:
            visits+=1
            mid=(lo+hi)//2
            if int(high[mid])-mid<=rank:
                lo=mid+1
            else:
                hi=mid
        result.append(rank+lo)
    return np.asarray(result,dtype=np.int64),visits


def layout(q,k,ids,m,n):
    # Each selected K address appears once. Retain it over the audit, then
    # preserve the original chronological reduction order at issuance.
    indices=np.r_[ids,np.arange(m,n)]
    selected=p.prior.decode(k[indices])
    dots=np.concatenate([tile for _,tile in iv.iter_bf16_dots(q,selected)],axis=1)
    pivots=dots.argmax(1)
    nominal=q@selected.T/np.sqrt(p.D)
    return selected,dots,nominal,pivots,indices[pivots]


def serve(q,k,v,m,n,mark_seed,vmax,high_words,bpower,off,issuer):
    count=2048
    cap=2.**(-bpower)
    high=high_words.astype(np.int64)
    assert np.all(np.diff(high)>0) and len(high) and 0<=high[0]<=high[-1]<m
    records_B=p.ceil_line(high_words.nbytes)+p.LINE
    selected,dots,nominal,pivot,winners=layout(q,k,high,m,n)
    pivot_dot=dots[np.arange(len(q)),pivot]
    count_complement=m-len(high)
    assert count_complement>0
    rng=np.random.Generator(np.random.Philox([0xBE4A9137,off,bpower,count]))
    ranks=rng.integers(count_complement,size=count)
    requested,visits=complement_addresses(high,ranks)
    assert len(requested)==count and int(requested.max())<m
    clock=rng.integers(0,2**32,size=count,dtype=np.uint64).astype("f8")*2.**-32
    audited,lookup=np.unique(requested,return_inverse=True)
    bought=p.prior.decode(k[audited])
    audit_dot=np.concatenate([tile for _,tile in iv.iter_bf16_dots(q,bought)],axis=1)
    assert np.all(audit_dot<=pivot_dot[:,None])
    audit_L,audit_U=iv.exp_bounds(*iv.shifted_dot_bounds(audit_dot,pivot_dot,p.D))
    assert np.all(audit_U<cap)
    counts=(clock[None]<=audit_U[:,lookup]/cap).sum(1)
    limits=[cp_hi(count,int(c),F(1,400)) for c in counts]
    prior=[c*count_complement*F(cap) for c in limits]
    subtract=iv.positive_sum_bounds(np.asfortranarray(audit_L))[0]
    bound=[gate.float_up(max(F(0),c-F(float(d)))) for c,d in zip(prior,subtract,strict=True)]

    # Sort the union of the bought rows without a
    # visit to the unrequested rows. Reuse decoded operands for original weights.
    acquired=np.r_[high,audited]
    order=np.argsort(acquired,kind="stable")
    ids=acquired[order]
    keys=np.concatenate((selected[:len(high)],bought))[order]
    tail=selected[len(high):]
    key=np.concatenate((keys,tail))
    all_dot=np.concatenate((np.concatenate((dots[:,:len(high)],audit_dot),axis=1)[:,order],
                            dots[:,len(high):]),axis=1)
    weights=iv.exp_bounds(*iv.shifted_dot_bounds(all_dot,pivot_dot,p.D))
    nominal_all=q@key.T/np.sqrt(p.D)
    scaled=np.exp(nominal_all-nominal[np.arange(len(q)),pivot,None])
    price=records_B+(len(ids)+n-m)*p.ROW
    record=dict(offset=off,power=bpower,ledger_K_B=price,high_list_B=records_B,high_rows=len(high),
                audit_rows=len(audited),complement_rank_comparisons=visits,retained_pool_rows=len(ids),
                audit_count_with_replacement=count,counts=counts.tolist(),omitted_ordinary_mass_cap=bound,
                pivot=winners.tolist(),issued=[],fallback=None)
    vals=issuer.ValueStore(v[:n],m)
    tail_mass=scaled[:,len(ids):]
    ticks=tail_mass.sum(1),tail_mass @ vals.tail
    norm=max(vmax,float(iv.norm_bounds(vals.tail)[1].max()))
    lo,hi=issuer.glo,issuer.ghi
    wl,wu=weights
    ret_lo=iv.positive_sum_bounds(wl)[0]
    ret_hi=iv.positive_sum_bounds(wu)[1]
    if np.all(np.asarray(bound)<=.05*ret_hi*norm/vmax):
        marks,states,_=approx.acquired_tape(m,ids,mark_seed)
        record["clock_states"]=states
        possible,certain=issuer.entry_bounds(wl[:,:len(ids)],wu[:,:len(ids)],marks)
        hotlo,hothi=np.searchsorted(-lo,-wu[:,:len(ids)]),np.searchsorted(-hi,-wl[:,:len(ids)])
        anchors=[None]*len(q)
        done={}
        for j in range(len(lo)):
            for h in range(len(q)):
                if h in done:
                    continue
                hit=certain[h]<=j
                assert np.array_equal(hit,possible[h]<=j)
                seen=np.flatnonzero(hit)
                hot=hothi[h,seen]<=j
                assert np.array_equal(hot,hotlo[h,seen]<=j)
                assert np.array_equal(possible[h,seen],certain[h,seen])
                v_seen=vals.rows(ids[seen])
                x=issuer.emitted(h,j,ticks,scaled[h,seen],v_seen,hot)
                w_known=tuple(np.r_[w[h,len(ids):],w[h,seen[hot]]] for w in weights)
                rec,anchors[h]=gate.check(j,(lo,hi),vmax,w_known,np.concatenate((vals.tail,v_seen[hot])),
                                            v_seen[~hot],certain[h,seen[~hot]],marks[seen[~hot]],x,anchors[h])
                allow=approx.allowed_mass(rec,x,vmax,(float(ret_lo[h]),float(ret_hi[h])),norm)
                if allow>=F(bound[h]):
                    htlo=float(gate.positive_lo(gate.pslo(wl[h,seen[hot]])+
                                                 gate.positive_lo(lo[j]*np.count_nonzero(~hot))))
                    caps=approx.omission_bounds(bound[h],j,lo,hi,htlo)
                    done[h]=(j,x,caps)
            if len(done)==len(q):
                break
        if len(done)==len(q):
            record["issued"]=[dict(level=done[h][0],word_sha256=p.prior.sha(done[h][1].tobytes()),
                                    missed_count_HT_cap=done[h][2]) for h in range(len(q))]
            record["output_FP32_sha256"]=p.prior.sha(np.asarray([done[h][1] for h in range(len(q))],dtype="<f4").tobytes())
            record["ledger_V_B"]=(len(vals.stored)+n-m)*p.ROW
            return record
    replacement=approx.full_completion(q,k[:n],v[:n])
    record["fallback"]=replacement | dict(total_K_B=n*p.ROW+records_B,total_V_B=n*p.ROW,norm_B=p.LINE)
    return record


def main():
    global p,iv,gate,approx,cp_hi
    ap=argparse.ArgumentParser(description=__doc__)
    for field in ("repo","archive","audit_packet","out"):
        ap.add_argument(field,type=Path)
    a=ap.parse_args()
    assert __debug__
    root=a.repo/"artifacts/kv-cache-reuse/rolling-pilots"
    sys.path[:0]=[str(a.audit_packet),str(root/"progressive-prefix"),str(a.repo/"scripts")]
    from audit_mass import load,cp_hi
    import progressive_rows as p
    import kv_cert_intervals as iv
    assert p.prior.digest(a.archive)==p.prior.TEST_SHA
    gate=load("gate",root/"directed-sampled-output/gate.py")
    issuer=load("issuer",root/"directed-sampled-output/replay.py")
    approx=load("approx",root/"bound-slack/approximate/approximate_slack.py")
    approx.p,approx.iv,approx.gate=p,iv,gate
    gate.logs=approx.budgets
    approx.PROB=F(3,400)
    issuer.p,issuer.iv=p,iv
    issuer.glo,issuer.ghi=gate.exact_grid(p.GRID)
    data=[]
    for off in (0,383):
        with np.load(a.archive,allow_pickle=False) as raw:
            n=int(raw["query_positions"][off])+1
            m=(n-64)//p.PAGE*p.PAGE
            q=p.prior.decode(raw["q"][off,:4])
            k,v=raw["k"][:n,0],raw["v"][:n,0]
        seed=p.ref.seed_for(("smollm3","pg19",65536,17,0,n-1),0)
        # In the experiment the high-set writer uses the whole sealed
        # array. The directed value norm is a separate publication.
        dense=p.prior.decode(k)
        dot=np.concatenate([tile for _,tile in iv.iter_bf16_dots(q,dense)],axis=1)
        maxima=dot[:,np.r_[0,np.arange(m,n)]].max(1)
        assert np.array_equal(maxima,dot.max(1))
        _,upper=iv.exp_bounds(*iv.shifted_dot_bounds(dot[:,:m],maxima,p.D))
        vmax=float(iv.norm_bounds(p.prior.decode(v[:m]))[1].max())
        previous=json.loads((a.audit_packet/f"audit-{off}.json").read_bytes())
        for ref in previous:
            power=ref["power"]
            ids=np.flatnonzero((upper>=2.**(-power)).any(axis=0))
            assert m<1<<16 and len(ids)==ref["high_count"]
            row=serve(q,k,v,m,n,seed,vmax,ids.astype("<u2"),power,off,issuer)
            row["high_manufacture_K_B"]=m*p.ROW
            row["input_K_B"]=ref["state"]["paid_K_B"]
            assert row["ledger_K_B"]==row["input_K_B"]+row["high_list_B"]
            assert row["omitted_ordinary_mass_cap"]==ref["B"]
            assert row["audit_rows"]==ref["unique_audit"] and row["counts"]==ref["counts"]
            arm=ref["state"]["arms"][0]
            if row["fallback"] is None:
                assert row["output_FP32_sha256"]==arm["output_FP32_sha256"]
                assert row["ledger_V_B"]==arm["V_B"]
                assert [h["level"] for h in row["issued"]]==arm["stops"]
            else:
                assert row["fallback"]["output_FP32_sha256"]==arm["dense_completion"]["output_FP32_sha256"]
            data.append(row)
            print(off,power,row["ledger_K_B"], row["fallback"] is None,row["complement_rank_comparisons"],flush=True)
    with a.out.open("x") as f:
        json.dump(dict(results=data,archive_sha256=p.prior.TEST_SHA,
                       scope="The granted, sorted high-row IDs include every potentially above-cap row. Query reads no complement-wide arrays before dense fallback."),
                  f,indent=2,sort_keys=True)
        f.write("\n")


if __name__=="__main__":
    main()
