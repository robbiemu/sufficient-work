"""Recompute the separate ordinary omitted-mass fractions from paid operands."""
from positive import *
from pathlib import Path
import serve_root as four
d=four.d;d.setup(repo)
kw,_,q,pos=live();out=[]
for cal in ('all','ruler'):
    for rec in json.loads((Path(__file__).resolve().parent/f'{cal}-compact-angular-8.json').read_text()):
        off=rec['offset'];phase=int(off==255);n=int(pos[off])+1;m=(n-64)//128*128
        rank=np.fromfile(aligned/('65536-'+cal)/f'physical-7000-{phase}'/'rank.bin','<u2').astype(int)
        ids=np.r_[rank,np.arange(65024,m)];chosen=d.raw_subset(q[off],kw[:n],ids,m,n)
        lower=root.iv.positive_sum_bounds(chosen['ends'][0])[0];cap=np.asarray(rec['post_subtraction_cap'])
        def fractions(B):
            return root.iv.up(B/root.iv.down(B+lower))
        result=dict(cal=cal,offset=off,retained_lower=lower.tolist(),ordinary_cap=cap.tolist(),ordinary_fraction_upper=fractions(cap).tolist(),observer_fraction_upper=fractions(np.asarray(rec['dense_shadow']['actual_ordinary_upper'])).tolist())
        print(cal,off,max(result['ordinary_fraction_upper']),max(result['observer_fraction_upper']));out.append(result)
Path(sys.argv[1]).write_text(json.dumps(out,indent=2)+'\n')

