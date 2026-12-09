#!/usr/bin/env python3
"""Screen exact-support grants and directed norm surrogates on rank intervals."""
import argparse
import json
from pathlib import Path
import numpy as np
from threshold_floor import (ROOT, RAW, load, decode, digest, rotate, COMPARATORS, LEVELS, roots,
    Q_SHIFT,K_SHIFT,phase_mean_bases,direction_payload,thresholds,APPROX_ROOM,prior)
from continuum import CONFIG
    
GROUPS=[(0,1),(1,4),(4,8),(8,16),(16,32),(32,64),(64,128)]
WIDTHS=(8,16,32,64,128,256,512,1024,2048,4096,8192,16384,32768)
  
def morton(z,ncols):
    x=z[:,:ncols]
    code=np.zeros(len(z),dtype=np.uint64)
    digits=16//ncols
    quant=np.argsort(np.argsort(x,axis=0,kind='stable'),axis=0,kind='stable')*(1<<digits)//len(x)
    for level in range(digits-1,-1,-1):
        for j in range(ncols):
            code=(code<<1)|((quant[:,j]>>level)&1).astype(np.uint64)
    return np.argsort(-code.astype(np.int64),kind='stable')
  
def route_caps(x, q, exact, e, sizes, widthmin):
    groups={}
    for w in sizes:
        v=x.reshape(-1,w,x.shape[1])
        truth=exact.reshape(-1,w).max(1)
        low=v.min(1); high=v.max(1); center=v.mean(1)
        # Bounds for ideal unquantized mean and maxima. Round-off allowance is
        # intentionally generous. Dense exact observer checks every bound.
        box=np.maximum(q,0.)*high+np.minimum(q,0.)*low
        center_dot=q*center
        proj=v*q[None,None]
        dev=v-center[:,None]
        modes={'box':box.sum(1)+e}
        gbox=np.array([box[:,a:b].sum(1) for a,b in GROUPS])
        sums=np.array([proj[:,:,a:b].sum(2).max(1) for a,b in GROUPS])
        for mode,groupspec in ('rad100',GROUPS),('rad32',[(0,1),(1,8),(8,32),(32,128)]),('rad16',[(0,1),(1,8),(8,16),(16,128)]):
            cap=0.
            for start,end in groupspec:
                exactbox=box[:,start:end].sum(1)
                radius=np.linalg.norm(dev[:,:,start:end],axis=2).max(1)
                c=center_dot[:,start:end].sum(1)
                cap=cap+np.minimum(exactbox,c+np.linalg.norm(q[start:end])*radius)
            modes[mode]=cap+e
        modes['grant-groups']=sums.sum(0)+e
        modes['grant-halves']=(proj[:,:,:64].sum(2).max(1)+proj[:,:,64:].sum(2).max(1))+e
        modes['grant-single']=truth
        for key,value in modes.items():
            modes[key]=value+2e-9 if key!='grant-single' else value
            assert np.all(modes[key]>=truth-2e-12), (key,w,np.min(modes[key]-truth))
        groups[w]=modes
    return groups

def navigate(levels, order, cut, final, price):
    w=max(levels)
    checks=np.ones((len(levels[w]),),dtype='?')
    nodes=0
    reached=0
    while True:
        live=checks & (levels[w]>=cut)
        nodes+=int(checks.sum())
        reached+=int(live.sum())
        if w==final:
            lines_B=nodes*price
            return order[np.repeat(live,w)],nodes,reached,lines_B
        checks=np.repeat(live,2)
        w//=2

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    args=ap.parse_args()
    source,freq,canon=load()
    with np.load(source,allow_pickle=False) as f:
        k=decode(f['k'][:,0])
        qs=decode(f['q'][[0,383],:4])
        pos=f['query_positions'][[0,383]]
    ki=np.ldexp(k,K_SHIFT).astype('i8')
    qi=np.ldexp(qs,Q_SHIFT).astype('i8')
    mean=k[:65024].mean(0)
    x=k[:65024]-mean
    cov=x.T@x/len(x)
    out=dict(archive_sha256=digest(source),config_sha256=digest(CONFIG),results=[])
    for i,off in enumerate((0,383)):
        n=int(pos[i])+1
        m=(n-64)//128*128
        exact=qi[i]@ki[:n].T
        seen=np.r_[0,np.arange(m,n)]
        piv=exact[:,seen].max(1)
        assert np.array_equal(piv,exact.max(1))
        cuts=thresholds(off,piv,{'pivot':0,'c2^-18':18,'t1/32':5+np.array(LEVELS[off])/4,'t1/16':4+np.array(LEVELS[off])/4})
        cuts['pivot']=np.stack((piv+1,piv+1))
        # Ranking decisions for diagnostics in exact-dot units up to a
        # gratuitous final outward 2e-9. The grant uses exact dot membership.
        split=COMPARATORS[off][0]
        rlist=list(roots(m))
        precompute={}
        for name in ('native','rank1','z2','z4'):
            stats={}
            for basis_tag, fit in [('head-native-mean',cov),('head-native-mean-partial',cov+.2*np.eye(128))]:
                frames=phase_mean_bases(canon,freq,int(pos[i]),fit)
                for h in range(4):
                    _,proj,c,e=direction_payload(frames[h],ki[:m],qi[i,h:h+1],(off,h),None)
                    proj=np.ldexp(proj.astype('f8'),-32)/np.sqrt(128.)
                    c=np.ldexp(c[0].astype('f8'),-19)
                    truth=np.ldexp(exact[h,:m].astype('f8'),-51)/np.sqrt(128.)
                    evals={}
                    for R in rlist:
                        x=proj[R]
                        if name=='native':
                            ids=np.arange(len(x))
                        elif name=='rank1':
                            ids=np.argsort(-x[:,0],kind='stable')
                        else:
                            ids=morton(x,int(name[1]))
                        err=(np.maximum(e[0],0)@ki[R].max(0)+np.minimum(e[0],0)@ki[R].min(0)).item()
                        ecap=np.ldexp(float(err),-51)/np.sqrt(128.)
                        caps=route_caps(x[ids],c,truth[R][ids],ecap,(w for w in WIDTHS if w<=len(ids)),8)
                        cases={}
                        for mode in caps[min(caps)]:
                            for cut,(lo,hi) in cuts.items():
                                cutoff= np.ldexp(float(lo[h]),-51)/np.sqrt(128.)
                                if cut=='pivot':
                                    cutoff= np.nextafter(np.ldexp(float(piv[h]),-51)/np.sqrt(128.),np.inf)
                                for width in (8,16,32,64,128):
                                    if width>len(ids):
                                        continue
                                    price=512 if mode=='box' else 768
                                    if mode.startswith('grant'):
                                        price=128
                                    cases[(mode,cut,width)]=navigate({w:v[mode] for w,v in caps.items()},
                                                                    ids+R.start,cutoff,width,price)
                        for key,value in cases.items():
                            evals.setdefault(key,[]).append(value)
                    for key,value in evals.items():
                        rec=stats.setdefault((basis_tag,*key),[[],0,0,0])
                        rec[0].extend(a[0] for a in value)
                        rec[1]+=sum(a[1] for a in value)
                        rec[2]+=sum(a[2] for a in value)
                        rec[3]+=sum(a[3] for a in value)
            for key,(ids,nodes,reached,charged) in stats.items():
                ids=np.unique(np.concatenate(ids))
                basis,mode,cut,width=key
                lo,hi=cuts[cut]
                truth=np.flatnonzero((exact[:,:m]>=hi[:,None]).any(0))
                assert not len(np.setdiff1d(truth,ids)), (name,key,off)
                tail=(n-m)*256
                # Best-case posting ID bytes for all loaded rank leaves. Each
                # is distinct within a stream; overlapping per-head IDs are
                # still stored only once in the query union for raw reads.
                posting_ids=sum(len(a) for a in stats[key][0])
                id_B=2*posting_ids
                row=dict(order=name,basis=basis,mode=mode,cut=cut,width=width,
                         check_nodes=nodes,live_nodes=reached,nominal_bound_B=charged,raw_proposals=len(ids),truth=len(truth),
                         posting_entry_B=id_B,
                         nominal_raw_B=len(ids)*256+tail,nominal_total_B=charged+len(ids)*256+tail+id_B,
                         nominal_extra_c2_18_B=charged+(len(ids)-len(truth))*256+id_B)
                precompute.setdefault(cut,[]).append(row)
            print('progress',off,name,flush=True)
        for cut,rows in precompute.items():
            which=lambda r:r['nominal_extra_c2_18_B'] if cut=='c2^-18' else r['nominal_total_B']
            rows.sort(key=which)
            for cat in ('all','grants','non-grant'):
                candidates=[a for a in rows if cat=='all' or (cat=='grants')==a['mode'].startswith('grant')]
                print(off,cut,cat,candidates[0],flush=True)
        out['results'].append(dict(offset=off,pool=m,visible=n,arms=precompute))
    with args.out.open('x') as f:
        json.dump(out,f,indent=2,sort_keys=True,allow_nan=False)
        f.write('\n')

if __name__=='__main__':
    main()

