"""Evaluate the exact-score and published-support ceilings for a residual audit on rank-stratified regions."""
from screen import native,rotate,sha
import argparse,sys
from pathlib import Path
import numpy as np
import math,json


def main():
    ap=argparse.ArgumentParser()
    for k in ('repo','raw','cfg','hull','out'):
        ap.add_argument(k,type=Path)
    ap.add_argument('--lengths',nargs='*',type=int,default=(16384,32768,65536))
    a=ap.parse_args()
    sys.path.insert(0,str(a.hull))
    import paired_hull as h
    pack=h.configure(a.repo,a.cfg)
    ext=tuple(k for k in h.ph.CAL if k.startswith('ruler-'))
    ledger=json.loads((pack/'bound-slack/ladder/ladder-pg19-v2.json').read_bytes())
    cfg=json.loads(a.cfg.read_text());freq=(np.float32(1.)/np.float32(cfg['rope_theta'])**(np.arange(0,128,2,dtype='f4')/128)).astype('f8')
    train=[]
    for name in ext:
        with np.load(a.raw/name/'layer_17.npz',allow_pickle=False) as z:train.append((native(z['q'][:,:4]),z['query_positions']))
    result=[]
    for case in ledger['cases']:
        nominal=case['nominal']
        if nominal not in a.lengths:continue
        phases=(nominal-448,nominal-65)
        books=h.learn(a.raw,phases,ext)
        path=a.raw/f'pg19-{nominal}'/'layer_17.npz'
        assert sha(path)==case['archive_sha256']
        with np.load(path,allow_pickle=False) as f:
            k=native(f['k'][:,0]);v=native(f['v'][:,0]);qs=native(f['q'][[0,383],:4]);pos=f['query_positions'][[0,383]]
        for i,row in enumerate(case['rows']):
            off,m,n=row['offset'],row['pool'],row['visible']
            q=qs[i];wire=books[i];book=np.frombuffer(wire,dtype=h.POLY,count=1)[0];cf=h.coeffs(q,wire)
            ar=np.concatenate([rotate(u,(int(pos[i])-p)[:,None,None],freq) for u,p in train]).mean(0)/math.sqrt(128)
            ak=ar@k[:m].T;pp=np.exp(ak-ak.max(1,keepdims=True));pp/=pp.sum(1,keepdims=True)
            order=np.argsort(-pp.max(0),kind='stable')
            score=q@k[:n].T/math.sqrt(128);pv=score.max(1);w=np.exp(score-pv[:,None]);Z=w.sum(1)
            v2=np.square(v[:n]).sum(1);den_all=np.sqrt(Z*(w@v2));ym=w@v[:n]/Z[:,None]
            vnorm=np.sqrt(v2)
            for count in (1024,4096):
                core=order[:count];ids=order[count:];rest=len(ids)
                chosen=np.r_[core,np.arange(m,n)]
                wk=w[:,chosen];zr=wk.sum(1)
                y=(wk@v[chosen]/zr[:,None]).astype('<f4')
                dd=np.sqrt(zr*(wk@v2[chosen]));rs=w[:,ids]
                norms=np.asarray([np.linalg.norm(v[ids]-z,axis=1) for z in y])
                W=rs.sum(1);F=(rs*norms).sum(1)
                actual=np.linalg.norm(y-ym,axis=1)/(den_all/Z)
                assert np.all(actual<=F/dd+1.e-6)
                for width in (16,128):
                    assert len(ids)%width==0
                    idx=ids.reshape(-1,width)
                    key=k[idx];cent=key.mean(1).astype('<f2').astype('f8');dx=key-cent[:,None]
                    dy=dx.reshape(-1,128);cs=q@cent.T/math.sqrt(128)
                    bounds=[]
                    for hd,(li,un,e) in enumerate(cf):
                        aa=np.ldexp(book['a'][hd].astype(float),-h.BASIS_SHIFT);M=np.ldexp(book['M'][hd].astype(float),-h.BASIS_SHIFT)
                        s=dy@aa;r=np.linalg.norm(dy@M,axis=1)
                        vs=cs[hd,:,None]+(np.ldexp(float(li),-h.QCOEF_SHIFT)*s.reshape(-1,width)+un*r.reshape(-1,width)+e*np.abs(dx).max((1,2))[:,None])/math.sqrt(128)
                        bounds.append(vs)
                    bound=np.stack(bounds)
                    qtrue=score[:,idx]
                    assert np.max(qtrue-bound)<1.e-6
                    # Nominal real-valued caps from the *uncompressed per-row* geometry. Actual
                    # seven corners can only worsen the regional max.
                    bh=np.minimum(1,np.exp(np.minimum(0.,bound-pv[:,None,None])))
                    rt=rs.reshape(4,-1,width)
                    ideal=rt.max(2);reg=bh.max(2);unit=bh
                    nr=norms.reshape(4,-1,width);nrm=nr.max(2)
                    def env(c):return (c*nrm*width).sum(1)/dd
                    def occupancy(c):
                        # expected shared row audit (per-head proposals) only for a fixed 1/4
                        # sub-Gaussian tolerance; not used for a sound decision here.
                        return (c*nrm*width).sum(1)
                    ca=dict(nominal=nominal,offset=off,core=count,width=width,pool=m,visible=n,actual=actual.tolist(),
                            abs_residual_true_over_retained_sqrtZE=(F/dd).tolist(),
                            true_omitted_mass_frac=(W/Z).tolist(),perfect_regional_weight_cap_over_retained_sqrtZE=env(ideal).tolist(),
                            geometry_regional_cap_over_retained_sqrtZE=env(reg).tolist(),geometry_per_row_cap_over_retained_sqrtZE=(np.sum(unit*nr,axis=(1,2))/dd).tolist(),
                            ratio_caps_max_over_true_mass=(reg.sum(1)*width/W).tolist(),
                            raw_components_B=(len(chosen))*256,split_K_B=row['split']['query_K_B'],split_V_B=row['common']['V_B'])
                    result.append(ca)
                    print(nominal,off,count,width,'true',np.round(F/dd,3),'perfect',np.round(env(ideal),1),'pair',np.round(env(reg),1),'individual',np.round(ca['geometry_per_row_cap_over_retained_sqrtZE'],1),flush=True)
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    main()
