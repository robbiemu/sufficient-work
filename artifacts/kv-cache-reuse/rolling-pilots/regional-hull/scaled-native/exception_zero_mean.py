"""Same sparse-exception family with all 128-aligned key block means exactly zero."""
import argparse
import json
import math
from pathlib import Path
import sys
import numpy as np
from scaled_audit import ranked,solve,update_floor
from screen import native,sha


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for v in ('repo','cfg','hull','growth','out'):ap.add_argument(v,type=Path)
    ap.add_argument('--sizes',nargs='+',type=int,default=(8192,16384,65536))
    a=ap.parse_args()
    sys.path[:0]=[str(a.hull),str(a.growth)]
    import paired_hull as h,exact_growth as xg
    from growing_fixture import bf16_exact,words
    h.configure(a.repo,a.cfg)
    allruns=[]
    for kidx,m in enumerate(a.sizes):
        assert m>=8192
        n=m+64
        q,raw,v0,center,books,bank,bits=words(h,m)
        k=np.zeros((n,128));k[0,:8]=2.;k[1:3,:8]=-1.
        assert np.all(k[:m].reshape(-1,128,128).sum(1)==0.)
        key=bf16_exact(k)
        v=np.zeros((n,128));v[:,16]=1.
        for aexp in range(n.bit_length()):
            if 1<<aexp<n:v[1<<aexp,16]=-1.
        vals=bf16_exact(v)
        regimes=['sparse_signs']+(['balanced_signs','zero_energy'] if not kidx else [])
        book=ranked(key,m,[q])[0]
        T=32*(1<<((m.bit_length()-1)//2))
        for case in regimes:
            if case=='balanced_signs':
                v[::2,16]=-1.;v[1::2,16]=1.
            if case=='zero_energy':v.fill(0.)
            vals=bf16_exact(v)
            w=h.Writer(books,h.ph.Records(bank,bits),(0,1))
            w.write(key,m,vals)
            stats=update_floor(h,b'',key,vals,0,m)
            y,r=solve(h,xg,w,book,0,q,key,vals,m,n,180914+m,8.,T,stats)
            score=q@native(key).T/math.sqrt(128)
            u=np.exp(score-score.max(1,keepdims=True));vv=native(vals);z=u.sum(1)
            energy=np.sqrt((u@(vv*vv).sum(1))/z)
            err=np.linalg.norm(y-u@vv/z[:,None],axis=1)
            obs=np.divide(err,energy,out=np.zeros_like(err),where=energy>0)
            assert np.all(obs<=r['output_bound'])
            if case=='sparse_signs':
                assert r['fallback'] is None and r['pivot']==[0]*4 and r['refined_for_audit']==0
            else:
                assert r['fallback'] and r['fallback_K_B']==n*256 and r['fallback_V_B']==n*256
            r.update(regime=case,pool=m,visible=n,measured_original_RMS=obs.tolist(),
                     max_distance_from_e16=float(np.linalg.norm(vv-center,axis=1).max()),
                     ranking_publication_scan_K_B=m*256,ranking_table_write_B=len(book),
                     floor_header_write_B=128,if_unfused_floor_K_B=m*256,if_unfused_floor_V_B=m*256)
            allruns.append(r)
            print(m,case,r['fallback'],r.get('cap_total'),r.get('fine_rows'),r.get('audit_stages'),r['paid_K_B'],r['paid_V_B'],flush=True)
    a.out.write_text(json.dumps(dict(results=allruns,reader_sha256=sha(Path(__file__).with_name('scaled_audit.py'))),indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
