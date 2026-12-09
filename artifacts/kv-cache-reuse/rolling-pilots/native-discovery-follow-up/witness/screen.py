"""Retrospective witness and I/O granularity screen with sealed-code and true-support controls."""
import argparse,json,math,sys
from pathlib import Path
import numpy as np

def screen(repo,raw,cfg,prepared,out):
    packet=repo/'artifacts/kv-cache-reuse/rolling-pilots'
    sys.path.insert(0,str(packet/'regional-hull/packed-backing'))
    import paid_hull as hull
    hull.configure(repo,cfg)
    books=hull.learn(raw,(65088,65471),hull.ph.CAL)
    get=lambda s: np.load(prepared/(s+'.npy'),allow_pickle=False)
    k=get('k'); qs=get('q')
    results=[]
    for ci,off in enumerate((0,383)):
        q=qs[ci]
        u=get('marks'+str(off)); tau=get('tau'+str(off)); fine=get('fine'+str(off)); m=len(u)
        n=int(get('pos')[ci])+1
        true=(q@k[:n].T)/math.sqrt(128)
        pivot=true.max(axis=1); score=true[:,:m]
        assert np.array_equal(pivot,true[:,np.r_[0,m:n]].max(1))
        assert (fine>=score-1e-9).all()
        cut=pivot[:,None]+np.log(tau[:,None]*u)
        facets=[]
        book=np.frombuffer(books[ci],dtype=hull.POLY,count=1)[0]
        co=hull.coeffs(q,books[ci]); cc=hull.conditional_coefficients(co)
        cutparent=m//256*256
        i0=np.arange(m)//256
        cuts=np.arange(0,m,256)
        sizes=np.diff(np.r_[cuts,m])
        center=(np.add.reduceat(k[:m],cuts,axis=0)/sizes[:,None]).astype('f2').astype(float)
        dx=k[:m]-center[i0]
        cent=(q@center.T)/math.sqrt(128)
        md=np.maximum.reduceat(np.abs(dx).max(1),cuts)
        for h in range(4):
            s=np.ceil(np.ldexp(dx@np.ldexp(book['a'][h].astype(float),-hull.BASIS_SHIFT),hull.STAT_SHIFT))
            z=dx@np.ldexp(book['M'][h].astype(float),-hull.BASIS_SHIFT)
            r=np.ceil(np.ldexp(np.linalg.norm(z,axis=1),hull.STAT_SHIFT))
            f=np.stack([np.ceil((s+slope*r)/2.)/128. for slope in (1,4)],axis=0)
            facets.append((f,np.maximum.reduceat(r,cuts)/256))
        for L in (0,1,2,3,4,7,15):
            cap=np.zeros((4,m))
            for h,(fc,pa) in enumerate(facets):
                lifted=[]
                for f in fc:
                    f=f.reshape(-1,16)
                    ranks=np.argsort(-f,axis=1,kind='stable')
                    flat=np.repeat(np.take_along_axis(f,ranks[:,L:L+1],axis=1),16,axis=1)
                    np.put_along_axis(flat,ranks[:,:L],np.take_along_axis(f,ranks[:,:L],axis=1),axis=1)
                    lifted.append(flat.reshape(-1))
                lam=co[h][0]*2.**-hull.QCOEF_SHIFT
                pair=np.asarray(lifted)
                vals=cc[h,:,1]
                cap[h]=cent[h,i0]+(vals[:2]@pair+vals[2]*pa[i0]+co[h][2]*md[i0])/math.sqrt(128)
            assert (cap>=score-1.e-9).all(),float((cap-score).min())
            for mode,upper in [('published',cap),('exact',score)]:
                if mode=='exact' and L not in (0,15): continue
                if mode=='exact' and L==0:
                    upper=np.repeat(score.reshape(4,-1,16).max(2),16,axis=1)
                rows=((upper>=cut)|(upper>=pivot[:,None]-1e-9)).any(0)
                piv=(upper>=pivot[:,None]-1e-9).any(0)
                after=(np.minimum(upper,fine)>=cut).any(0)|(np.minimum(upper,fine)>=pivot[:,None]-1e-9).any(0)
                truth=(score>=cut).any(0)
                rec=dict(offset=off,mode=mode,witnesses=L,n=m,terminal_row_candidates=int(rows.sum()),pivot_candidates=int(piv.sum()),truth=int(truth.sum()),after_fine_rows=int(after.sum()),median_slack=float(np.median(upper-score)))
                for l in (2,4,8,16):
                    keep=rows.reshape(-1,l).any(1)
                    rec['fine_rows_w'+str(l)]=int(l*keep.sum())
                rec['max_possible_extra_witness_B']=m//16*L*20
                results.append(rec)
                print(off,mode,L,rows.sum(),rec['fine_rows_w4'],rec['fine_rows_w16'],after.sum(),flush=True)
    out.write_text(json.dumps(results,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for s in ('repo','raw','cfg','prepared','out'):p.add_argument(s,type=Path)
    screen(**vars(p.parse_args()))
