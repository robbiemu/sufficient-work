"""Matched development control for certified sparse value-prototype reads."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np

import mixed
import packed
import replay as rg


def mass_per_class(lo,hi,ids):
    order=np.argsort(ids,kind="stable")
    cuts=np.r_[0,1+np.flatnonzero(np.diff(ids[order])!=0)]
    assert np.array_equal(ids[order[cuts]],np.arange(len(cuts)))
    slack=rg.ci._slack(len(ids))
    a=np.add.reduceat(lo[:,order],cuts,axis=1);b=np.add.reduceat(hi[:,order],cuts,axis=1)
    return np.maximum(0.,rg.ci.down(a*(1-slack))),rg.ci.up(b*(1+slack))


def regional_keys(ly,q,shift,tw,norms,tail_energy,tolerance):
    L,U=ly.regional_mass(q,shift)
    nc=norms[1][ly.representatives]
    energy=rg.lower_product(norms[0],norms[0])[ly.representatives]
    vc=max(float(norms[1].max()),float(tail_energy[1].max()))
    risk=(U-L)*(nc+vc)*.5
    order=np.argsort(-np.max(risk/rg.pl(tw[0])[:,None],axis=0),kind="stable")
    # The second return field is an array of paid scalar norms. No V prototype
    # enters this stage. Only the eventual value mask addresses the V bank.
    ref=rg.Refinement(ly,ly.ksource,norms[0],0)
    opened=np.zeros(ly.regions,dtype=bool)
    ztail,qtail=rg.pl(tw[0]),rg.pl(rg.lower_product(tw[0],tail_energy[0]))
    for i in range(0,len(order)+8,8):
        if i:
            seg=order[i-8:i]
            ks,_,_=ref.obtain(seg)
            a,b=rg.score_weights(q,ks,shift)
            cuts=np.r_[0,np.cumsum(ly.counts[seg][:-1],dtype=int)]
            L[:,seg]=rg.reduce_regions(a,cuts,False)
            U[:,seg]=rg.reduce_regions(b,cuts,True)
            opened[seg]=True
        if not np.isfinite(U).all():continue
        zlo=np.maximum(0.,rg.ci.down(ztail+rg.pl(L)))
        qlo=np.maximum(0.,rg.ci.down(qtail+rg.pl(rg.lower_product(L,energy))))
        risk=rg.multiply(rg.ci.up(U-L),rg.add(nc,vc))*.5
        if np.all(rg.ps(risk)/rg.lower_scale(zlo,qlo)<=tolerance) or opened.all():
            break
    ca,cb=mass_per_class(L,U,ly.representatives)
    return ca,cb,ref,opened


def output(q,tw,tv,lo,hi,norms,val_words,value_packet,iterative):
    ci=rg.ci
    vnlow,vnup=norms
    en=rg.lower_product(vnlow,vnlow)
    tvn=ci.norm_bounds(tv)
    w,uw=tw
    zlo=np.maximum(0.,ci.down(rg.pl(lo)+rg.pl(w)))
    zhi=rg.add(rg.ps(hi),rg.ps(uw))
    qlo=np.maximum(0.,ci.down(rg.pl(rg.lower_product(lo,en))+rg.pl(rg.lower_product(w,rg.lower_product(tvn[0],tvn[0])))))
    scale=rg.lower_scale(zlo,qlo)
    a=.5*lo+.5*hi
    rad=np.maximum(ci.up(hi-a),ci.up(a-lo))
    vcap=max(float(vnup.max()),float(tvn[1].max()))
    den=w.sum(1)+a.sum(1)
    zerr=np.maximum(ci.up(den-zlo),ci.up(zhi-den))
    nwidth=rg.add(rg.ps(rg.multiply(rad,vnup)),rg.multiply(rg.ps(ci.up(uw-w)),vcap))
    magnitude=rg.multiply(zhi,vcap)
    nround=rg.add(rg.multiply(ci._slack(a.shape[1]+len(tv)+16),magnitude),2.**-600)
    budget=ci.down(.048*scale-rg.add(rg.add(nwidth,nround),rg.multiply(zerr,vcap)))
    price=rg.multiply(a,vnup)
    order=np.argsort(-np.max(price/scale[:,None],axis=0),kind="stable")
    reverse=price[:,order[::-1]]
    slack=ci._slack(len(order))
    remaining=np.c_[ci.up(np.cumsum(reverse,axis=1)[:,::-1]*(1+slack)),np.zeros(len(q))]
    matches=np.flatnonzero((remaining<=budget[:,None]).all(0))
    cut=int(matches[0]) if len(matches) else len(order)
    if iterative:
        num=w@tv
        # This rule reads each selected raw prototype once. Its wider
        # reductions are covered by the same global rounding majorant.
        for stop in range(0,len(order)+8,8):
            actual_stop=min(stop,len(order))
            if stop:
                chunk=order[stop-8:stop]
                num+=a[:,chunk]@rg.decode(val_words[chunk])
            x=num/den[:,None]
            nerr=rg.add(nwidth,rg.add(nround,remaining[:,actual_stop]))
            resid=rg.add(nerr,rg.add(rg.multiply(zerr,ci.norm_bounds(x)[1]),rg.rounded_residual(num,den,x)))
            bound=ci.up(resid/scale)
            if np.all(np.isfinite(bound)&(bound<=ci.down(.05))):
                used=order[:actual_stop]
                return x,dict(bound=bound.tolist(),value_policy="sparse_raw_adaptive",
                    read_value_bytes=256*len(used),used_value_classes=len(used),
                    value_mask=rg.mask_hex(np.isin(np.arange(len(val_words)),used)))
        raise ArithmeticError("unresolved exact-value pressure after full raw value read")
    used=order[:cut];dropped=order[cut:]
    # Select a fully decoded packed bank when it has the cheaper warm bill.
    sparse=len(used)*256
    if sparse<value_packet.bill():
        v=rg.decode(val_words[used]);value_bill=sparse;chosen="sparse_raw"
    else:
        v=rg.decode(value_packet.decode()[used]);value_bill=value_packet.bill();chosen="complete_packed"
    num=w@tv+a[:,used]@v
    x=num/den[:,None]
    nerr=rg.add(nwidth,rg.add(nround,rg.ps(price[:,dropped])))
    resid=rg.add(nerr,rg.add(rg.multiply(zerr,ci.norm_bounds(x)[1]),rg.rounded_residual(num,den,x)))
    bound=ci.up(resid/scale)
    if not np.all(np.isfinite(bound)&(bound<=ci.down(.05))):
        raise ArithmeticError("sparse proposal failed; a full exact retry must be billed")
    return x,dict(bound=bound.tolist(),value_policy=chosen,read_value_bytes=value_bill,
                  used_value_classes=len(used),value_mask=rg.mask_hex(np.isin(np.arange(len(val_words)),used)))


def main(args):
    base=args.repo.resolve()
    sys.path[:0]=[str(base/"scripts"),str(base/"artifacts/kv-cache-reuse/layer0")]
    import kv_cert_intervals as ci
    import physical
    from replay_kv_decoder_certificates import rounded_residual
    rg.ci=ci;rg.physical=physical;rg.rounded_residual=rounded_residual
    mf=json.loads(args.manifest.read_bytes())
    doc=dict(source_sha256=rg.sha(__file__),frozen_replay_sha256=rg.sha(rg.__file__),
             packed_sha256=rg.sha(packed.__file__),mixed_sha256=rg.sha(mixed.__file__),
             manifest_sha256=rg.sha(args.manifest),key_tolerance=args.key_tolerance,
             iterative=args.iterative,histories=[])
    for row in mf["prompts"]:
        if args.prompt and row["id"] not in args.prompt:continue
        m,ids,bank,tail,qw,kw,vw,hashes=rg.load_inputs(base,row,args.captures,args.stores)
        idp=packed.Packed(ids[:,None])
        results={}
        for group in (0,1):
            v=rg.decode(bank[:,1,group])
            # Direct comparison uses the same published outward binary64 pair of
            # value norms for both arms. These scalar arrays cost 16 B per class.
            normwords=np.asarray(ci.norm_bounds(v),dtype="<f8").tobytes()
            norms=np.frombuffer(normwords,dtype="<f8").reshape(2,-1)
            nbytes=2*rg.align(8*len(v))
            ly0=rg.Layout("prototype",ids,kw[:m,group],bank[:,1,group],128)
            vp=packed.Packed(bank[:,1,group]);kp=packed.Packed(bank[:,0,group])
            ly=mixed.Mixed(ly0,kw[:m,group],bank[:,0,group],vp,True,group,128,[1])
            for off in args.offset or mf["primary_offsets"]:
                n=row["query_positions"][off]+1
                tq=rg.decode(qw[off,group*6:(group+1)*6]);tk=rg.decode(tail[:n-m,0,group]);tv=rg.decode(tail[:n-m,1,group])
                slo,shi=ci.scores(tq,tk);shift=shi.max(1)
                tw=ci.exp_bounds(ci.down(slo-shift[:,None]),ci.up(shi-shift[:,None]))
                tn=ci.norm_bounds(tv)
                for method in ("full","regional"):
                    if method=="full":
                        classids=idp.decode()[:,0]
                        pkey=kp.decode()
                        keys=physical.rotate(pkey[classids,None,:],np.arange(m))[:,0]
                        assert np.array_equal(keys,kw[:m,group])
                        L,U=mass_per_class(*rg.score_weights(tq,rg.decode(keys),shift),classids)
                        bill=dict(header=128,keys=kp.bill(),ids=idp.bill(),exact_tail=512*(n-m),value_norms=nbytes)
                        lines=set();pair_count=0
                    else:
                        ly.ksource.load()
                        with np.errstate(over="ignore",invalid="ignore",divide="ignore"):
                            L,U,ref,opened=regional_keys(ly,tq,shift,tw,norms,(rg.lower_product(tn[0],tn[0]),tn[1]),args.key_tolerance)
                        bill=ly.price(ref,n);del bill["all_value_prototypes"]
                        bill["value_norms"]=nbytes;lines=ref.lines
                        pair_count=int(np.sum(ly.pair&~opened))
                    y,detail=output(tq,tw,tv,L,U,norms,bank[:,1,group],vp,args.iterative)
                    target,rms,_=rg.truth(tq,rg.decode(kw[:n,group]),rg.decode(vw[:n,group]))
                    observed=np.linalg.norm(y-target,axis=1)/rms
                    assert np.all(observed<=np.array(detail["bound"])+1e-13)
                    bill["values"]=detail["read_value_bytes"]
                    detail.update(components=bill,group_bytes=sum(bill.values()),observed=observed.tolist(),closed_pairs=pair_count,
                                  lines=sorted(lines),output_sha256=rg.digest(y.astype("<f8")))
                    results[off,group,method]=detail
        calls=[]
        for off in args.offset or mf["primary_offsets"]:
            d=dict(offset=off,n=row["query_positions"][off]+1,methods={})
            for mode in ("full","regional"):
                pair=[results[off,i,mode] for i in range(2)]
                share=128
                if mode=="regional":
                    share+=pair[0]["components"]["region_directory"]+128*len(set(pair[0]["lines"])&set(pair[1]["lines"]))
                else:share+=idp.bill()
                for g in pair:del g["lines"]
                d["methods"][mode]=dict(layer_bytes=sum(g["group_bytes"] for g in pair)-share,groups=pair)
            calls.append(d)
        doc["histories"].append(dict(id=row["id"],workload=row["workload"],pool=m,store_sha256=hashes,calls=calls))
        rg.write(args.output,doc)
        print(row["id"],flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("repo","captures","stores","manifest","output"):p.add_argument(n,type=Path)
    p.add_argument("--prompt",nargs="+")
    p.add_argument("--offset",nargs="+",type=int)
    p.add_argument("--key-tolerance",type=float,default=.015)
    p.add_argument("--iterative",action="store_true")
    main(p.parse_args())

