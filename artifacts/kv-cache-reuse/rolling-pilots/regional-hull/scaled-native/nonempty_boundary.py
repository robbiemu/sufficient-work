"""Target a nonempty changed-grid tail hit for the 16K cold development call."""
import argparse
import json
import math
from pathlib import Path
import random
import sys
import numpy as np
from screen import native,rotate,sha
from scaled_audit import ranked,solve,update_floor


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for f in ('repo','raw','cfg','hull','growth','out'):ap.add_argument(f,type=Path)
    a=ap.parse_args()
    sys.path[:0]=[str(a.hull),str(a.growth)]
    import paired_hull as h,exact_growth as xg
    pack=h.configure(a.repo,a.cfg)
    h.cells.CAL=h.ph.CAL=tuple(x for x in h.ph.CAL if x.startswith('ruler-'))
    case=next(c for c in json.loads((pack/'bound-slack/ladder/ladder-pg19-v2.json').read_bytes())['cases'] if c['nominal']==16384)
    row=case['rows'][0];m=row['pool'];n=row['visible']
    phases=(16384-448,16384-65)
    h.cells.PHASES['target']=phases
    geom=h.learn(a.raw,phases,h.ph.CAL)
    fb,fw=h.ph.train(a.raw,'external-target',256)
    writer=h.Writer(geom,h.ph.Records(fb,fw),phases)
    cfg=json.loads(a.cfg.read_bytes())
    freq=(np.float32(1.)/np.float32(cfg['rope_theta'])**(np.arange(0,128,2,dtype='f4')/128)).astype('f8')
    train=[]
    for name in h.ph.CAL:
        with np.load(a.raw/name/'layer_17.npz',allow_pickle=False) as f:train.append(rotate(native(f['q'][:,:4]),(phases[0]-f['query_positions'])[:,None,None],freq))
    path=a.raw/'pg19-16384/layer_17.npz'
    assert sha(path)==case['archive_sha256']
    with np.load(path,allow_pickle=False) as f:
        k=f['k'][:,0];v=f['v'][:,0];q=native(f['q'][0,:4])
    writer.write(k,m,v)
    record=update_floor(h,b'',k,v,0,m)
    stream=ranked(k,m,[np.concatenate(train).mean(0)/math.sqrt(128)])[0]
    core=set(np.frombuffer(stream,dtype='<u4').tolist())
    # This seed search is a dense boundary generator. Neither its result nor
    # its conditional selection is used for an independent evaluation claim.
    mat=native(k[:n]);s=q@mat.T/math.sqrt(128);wt=np.exp(s-s.max(1,keepdims=True))
    known={}
    for seed in range(1,8193):
        rng=random.Random(seed)
        low,_,_=xg.sparse_rows(m,(m.bit_length()-1)//2,rng)
        for i in low:
            # Re-run the exact reader when one nominal conditional comparison
            # finds an outside-core hit. A borderline bit may simply reject a search seed.
            u=rng.getrandbits(64)
            sample=wt[:,i]-(u+.5)/2**64
            if i not in core and np.any(sample>1.e-10):
                known=dict(seed=seed,head=int(np.flatnonzero(sample>1.e-10)[0]),row=i)
                break
        if known:break
    assert known
    y,r=solve(h,xg,writer,stream,0,q,k,v,m,n,seed,8.,32*(1<<((m.bit_length()-1)//2)),record)
    assert r['actual_hit_counts'][known['head']]>0 and r['switch_to_core']
    vv=native(v[:n]);z=wt.sum(1);R=np.sqrt(wt@(vv*vv).sum(1)/z)
    obs=np.linalg.norm(y-wt@vv/z[:,None],axis=1)/R
    a.out.write_text(json.dumps(dict(selected_after_dense_search=known,scope="Targeted mark boundary only; seeded audit is a reproduction fixture.",actual_original_RMS=obs.tolist(),receipt=r),allow_nan=False,indent=2)+'\n')
    print(known,r['actual_hit_counts'],r['switch_to_core'],r['fallback'],r['paid_K_B'],r['paid_V_B'],flush=True)


if __name__=='__main__':
    main()
