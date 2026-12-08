"""Positive finite-population control. Counts are sampled at publication, conditional on all rank masks, independently of the Li marks."""
from inputs import *
import math
import argparse
def ceiling(x):return math.ceil(x/128)*128
def root_C(q, piv, a, c, M, lim, tot, power):
    # Verbatim arithmetic from finite_root.upper, stopping before the Fourier coefficients.
    iv=root.iv
    d=q/np.sqrt(128)-a
    u=np.linalg.solve(M,d);ui=np.rint(u*(root.QPH/(2*np.pi))).astype('i4')
    assert np.abs(ui*(2*np.pi/root.QPH)).max()<50 and np.abs(q).max()<100
    sl,su=iv._inverse_sqrt_bounds(128)
    dl=iv.down(iv.down(np.minimum(q*sl,q*su))-a);du=iv.up(iv.up(np.maximum(q*sl,q*su))-a)
    pil,piu=math.nextafter(np.pi,-math.inf),math.nextafter(np.pi,math.inf)
    u0=np.ldexp(ui.astype(float),1-20)
    ul=iv.down(np.minimum(u0*pil,u0*piu));uu=iv.up(np.maximum(u0*pil,u0*piu))
    pl=iv.down(np.minimum(M*ul[None,:],M*uu[None,:]));pu=iv.up(np.maximum(M*ul[None,:],M*uu[None,:]))
    wl=iv.sum_bounds(pl)[0];wu=iv.sum_bounds(pu)[1]
    err=iv.up(np.maximum(np.abs(iv.down(dl-wu)),np.abs(iv.up(du-wl))))
    umax=np.maximum(np.abs(ul),np.abs(uu))
    acc=iv.up(lim*iv.positive_sum_bounds(err)[1])
    diff=iv.up(acc+iv.up(iv.positive_sum_bounds(umax)[1]*iv.up(piu/root.KEYPH+5e-7)))
    cdu=iv.sum_bounds(iv.up(np.maximum(c*dl,c*du)))[1]
    sq=iv.positive_sum_bounds(iv.up(umax*umax))[1]/2
    expl=iv.up(iv.up(iv.up(cdu-piv)+sq)+diff)
    scale=iv.up(np.ldexp(iv.up(float(tot)),power))
    return float(iv.up(iv.exp_bounds(expl,expl)[1]*scale))
def light_publish(off,h,cal,horizon,place):
    om,_,units,S,prefix=positive_material(cal,off,h)
    rng=np.random.Generator(np.random.PCG64(77019931+1000*off+h))
    cdf=np.cumsum(units,dtype='u8'); sample=np.searchsorted(cdf,rng.integers(S,size=horizon,dtype='u8'),side='right')
    idx,cts=np.unique(sample,return_counts=True)
    # Each independently line-aligned stream identifies IDs, counts, exact dyadic numerator.
    place.mkdir(parents=True,exist_ok=True)
    for name,xx,dt in [('id',om[idx],'<u2'),('count',cts,'<u4'),('units',units[idx],'<u8')]:
        (place/name).write_bytes(xx.astype(dt).tobytes())
    (place/'header').write_bytes(prefix)
    return len(idx),len(units)
def upper_proportions(C,R,counts,upper_u,tot,units,delta_den):
    # For 0<=X<=R and E[X]=mu, E[prod(1-X/R)] = (1-mu/R)^n.
    # Markov implies the one-sided conf upper mu <= R[1-(delta prod(1-X/R))^(1/n)].
    from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING
    with localcontext() as ctx:
        ctx.prec=40
        one=Decimal(1);r=Decimal(float(R));n=Decimal(int(counts.sum()));N=Decimal(int(tot))
        ctx.rounding=ROUND_FLOOR
        s=ctx.next_minus((one/Decimal(int(delta_den))).ln())
        for ct,up,num in zip(counts,upper_u,units,strict=True):
            ctx.rounding=ROUND_FLOOR
            lowden=Decimal(int(num))*r
            ctx.rounding=ROUND_CEILING
            frac=(Decimal(float(up))*N)/lowden
            ctx.rounding=ROUND_FLOOR
            lo=one-frac
            if lo<=0: return float(R)
            s+=Decimal(int(ct))*ctx.next_minus(lo.ln())
        ratio=ctx.next_minus((s/n).exp())
        ctx.rounding=ROUND_CEILING
        return math.nextafter(float(r*(one-ratio)), math.inf)
def publish_reservoir(cal,off,sample_setup):
    banks=Path(__file__).resolve().parent/'reservoir'/cal/str(off)
    for h,(count,_,_) in enumerate(sample_setup):
        if count:
            light_publish(off,h,cal,count,banks/f'h{h}-{count}')
def run(cal,off,sample_setup,guide=None,expand=False,compact_head=None):
    kw,value,q,pos=live()
    import serve_root as four
    d=four.d;d.setup(repo)
    rd=aligned/('65536-'+cal);bank=rd/('physical-7000-'+str(int(off==255)))
    banks=Path(__file__).resolve().parent/'reservoir'/cal/str(off)
    n=int(pos[off])+1;m=(n-64)//128*128
    dsc=[(bank/'run0.bin').read_bytes()]+[(rd/f'append-{j}.bin').read_bytes() for j in range(1,(m-65024)//128+1)]
    runs=[struct.unpack_from('<4Q',b) for b in dsc]
    assert all(r[0]==sum(x[1] for x in runs[:j]) for j,r in enumerate(runs)) and sum(r[1] for r in runs)==m
    assert runs[0][2]==n-1 and all(r[2]==0 for r in runs[1:])
    rank=np.fromfile(bank/'rank.bin','<u2').astype(int);assert len(rank)==runs[0][3]
    ids=np.r_[rank,np.arange(runs[0][1],m)]
    kk=kw[:n];chosen=d.raw_subset(q[off],kk,ids,m,n);read=set(chosen['raw_ids'].tolist())
    meta=ceiling(len(rank)*2)+(1+(m-65024)//128)*128
    hrec=[];upper=[];chosen_distinct=set();fourier_actual={}
    for h,(count,cutoff,denom) in enumerate(sample_setup):
        if count==0:
            old=(bank/f'header{h}.bin').read_bytes()
            opt=root.upper(old,(bank/f'coeff{h}.bin').read_bytes(),q[off,h],chosen['pivot_low'][h],65536)
            fourier_actual[h]=opt
            bill=ceiling(len(old))+ceiling(65536*2);meta+=bill;upper.append(opt['cap']);hrec.append(dict(method='fourier',cap=opt['cap'],metadata_B=bill));continue
        if compact_head is not None:
            res,extra,sample_ids=compact_head(cal,off,h,count,q[off,h],chosen['pivot_low'][h],denom)
            meta+=res['metadata_B'];read.update(extra);chosen_distinct.update(sample_ids)
            upper.append(res['cap']);hrec.append(res)
            continue
        folder=banks/f'h{h}-{count}'
        hh=(folder/'header').read_bytes()
        a=np.frombuffer(hh,'<f4',128,0).astype(float);c=np.frombuffer(hh,'<f4',128,512).astype(float);M=np.frombuffer(hh,'<f4',128*128,1024).reshape(128,128).astype(float)
        lim,tot,sc=struct.unpack_from('<dqi',hh,1024+128*128*4)
        assert len(hh)==1024+128*128*4+20
        C=root_C(q[off,h],chosen['pivot_low'][h],a,c,M,lim,tot,sc)
        ids_h=np.fromfile(folder/'id','<u2').astype(int);cts=np.fromfile(folder/'count','<u4');us=np.fromfile(folder/'units','<u8')
        assert len(us)==len(cts)==len(ids_h) and np.all(np.diff(ids_h)>0) and int(cts.sum())==count and np.all(us>0)
        sample_words=d.pr.prior.decode(kk[ids_h]);dot=np.concatenate([b for _,b in d.iv.iter_bf16_dots(q[off,h:h+1],sample_words)],axis=1)
        weight=d.iv.exp_bounds(*d.iv.shifted_dot_bounds(dot,chosen['exact_dots'][h:h+1],128))[1][0]
        R=C
        if cutoff is not None:
            assert guide is not None
            g=guide[h]
            assert g['radius']==cutoff and g['cert_success']
            read.update(g['read_ids'])
            meta+=g['query_overhead_B']
            # The phase constant cancels in the norm proof; sqrt(pi key intervals).
            r2_low=math.nextafter(cutoff*cutoff,-math.inf)
            R=math.nextafter(C*float(root.iv.exp_bounds(-r2_low/2,-r2_low/2)[1]),math.inf)
        cap=upper_proportions(C,R,cts,weight,tot,us,denom)
        bill=sum(ceiling((folder/name).stat().st_size) for name in ('id','count','units','header'))
        meta+=bill;read.update(ids_h.tolist());chosen_distinct.update(ids_h.tolist());upper.append(cap)
        hrec.append(dict(method='positive',horizon=count,unique=len(ids_h),C=C,R=R,cap=cap,metadata_B=bill))
    upper=np.array(upper)
    # Only rank and suffix are used by original marks. Side purchases stay physically retained.
    vmax=struct.unpack_from('<d',(rd/f'norm-{m}.bin').read_bytes())[0]
    old_upper=upper.copy()
    extra=np.array(sorted(set(read)-set(chosen['raw_ids'].tolist())),dtype=int)
    if expand:
        added=d.pr.prior.decode(kk[extra]); adots=np.concatenate([b for _,b in d.iv.iter_bf16_dots(q[off],added)],axis=1)
        low=d.iv.exp_bounds(*d.iv.shifted_dot_bounds(adots,chosen['exact_dots'],128))[0]
        delow=d.iv.positive_sum_bounds(low)[0]
        ids=np.array(sorted(set(ids.tolist())|set(extra.tolist())),dtype=int)
        newchosen=d.raw_subset(q[off],kk,ids,m,n)
        # The tested development pivots are unchanged. A changed pivot can safely retain the subtracted total in the old, larger units.
        assert np.all(newchosen['exact_dots']>=chosen['exact_dots'])
        chosen=newchosen
        upper=np.maximum(0.,d.iv.up(upper-delow))
    orig=d.pr.ref.seed_for(('smollm3','pg19',65536,17,0,n-1),0);vs=d.issuer.ValueStore(value[:n],m)
    state=d.issue(q[off],vs,ids,m,n,chosen,upper,orig,vmax)
    res=dict(offset=off,cal=cal,heads=hrec,issued=state['issued'],stops=state.get('stops'),reason=state.get('reason'),V_B=state.get('values'),norm_B=128,metadata_B=meta,K_B=meta+256*len(read),exact_keys=len(read),sample_union=len(chosen_distinct),original_retained_and_suffix=len(rank)+n-65024,expanded=expand,charged_complement_keys=len(extra),post_subtraction_cap=upper.tolist(),original_ordinary=old_upper.tolist())
    res['attempted_K_B']=res['K_B']
    if not state['issued']:
        purchased=np.asarray(sorted(read),dtype=int)
        # Model the complete reader's retained original-word cache by the actual purchased address union.
        have=dict(raw_ids=purchased,raw=kk[purchased])
        completion=d.complete(q[off],kk,value[:n],m,have,vs,meta)
        res['dense_completion']=completion
        res['dense_K_with_sunk_B']=completion['K_B'];res['dense_V_B']=completion['V_B']
        res['query_K_B']=completion['K_B'];res['query_V_B']=completion['V_B']
    else:
        res['query_K_B']=res['K_B'];res['query_V_B']=res['V_B']
    # Serving and (when needed) exact completion have now finished. The following observer
    # comparisons authenticate the purchased norm and the older root replay outside query traffic.
    assert vmax==root.iv.norm_bounds(d.pr.prior.decode(value[:m]))[1].max()
    prior=json.loads((base/'interior-seals'/('65536-'+cal)/f'paid-{off}.json').read_text())
    for h,receipt in enumerate(hrec):
        if h in fourier_actual:
            assert fourier_actual[h]==prior['per_head'][h]
        else:
            assert receipt['C']==prior['per_head'][h]['C']
    if state['issued']:
        audit=d.audit(q[off],kk,value[:n],ids,m,n,orig,upper,state,chosen,upper)
        res['sha256']=d.sha(state['words'].astype('<f4').tobytes());res['checks']=state['checks'];res['dense_shadow']=audit
    return res
