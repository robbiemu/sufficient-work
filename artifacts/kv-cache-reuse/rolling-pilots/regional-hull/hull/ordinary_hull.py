"""Price-free post-issue ordinary-mass cap from the exact paid K and touched bounds."""
import argparse
import json
from pathlib import Path
import numpy as np
import paired_hull as model

def attach(out,source):
    walker,ph,iv=model.walker,model.ph,model.iv
    original=walker.serve
    def with_ordinary(q,k,v,m,n,vmax,seed,payload,directory,issuer,gate):
        reader=walker.Caps(payload,directory,len(q))
        prior=walker.KeyReads
        cache=[]
        def keys_retained(*args):
            state=prior(*args)
            cache.append(state)
            return state
        walker.KeyReads=keys_retained
        try:
            results,proof=original(q,k,v,m,n,vmax,seed,payload,directory,issuer,gate)
        finally:
            walker.KeyReads=prior
        keys,=cache
        ids=np.sort(np.fromiter(proof[-1],dtype=np.int64))
        h=np.arange(len(q))
        raw=np.asarray([keys.dots[i] for i in ids],dtype=object).T
        winner_at=np.searchsorted(ids,results['pivot'])
        assert np.array_equal(ids[winner_at],results['pivot'])
        pl=np.asarray([keys.lower[i][j] for j,i in enumerate(results['pivot'])])
        lo,hi=iv.shifted_dot_bounds(raw,raw[h,winner_at],128)
        wlo=iv.exp_bounds(lo,hi)[0]
        den=iv.positive_sum_bounds(wlo)[0]
        counts={node:node[1] for node in reader.coarse_sets}
        caps=dict(reader.bounds)
        for page,lower in reader.exact_lower.items():
            start=page*128;child=(start,128);parent=reader.owner(start)
            assert parent[1]>128
            counts[parent]-=128
            counts[child]=128;caps[child]=np.minimum(lower,caps[parent])
        def owner(row):
            page=row//128
            return (page*128,128) if page in reader.exact_lower else reader.owner(row)
        remainder=set(int(i) for i in ids if i<m)
        fine_upper=[];fine_unknown=0
        for blk in sorted(reader.fine_indices):
            start=blk*16
            parent=owner(start);counts[parent]-=16
            page,idx=divmod(blk,8)
            hard=caps[parent]
            u=np.minimum(hard[:,None],reader.pages[page].fine[idx][0])
            cold=[]
            for i in range(16):
                if start+i in remainder:remainder.remove(start+i)
                else:cold.append(i)
            fine_unknown+=len(cold)
            if cold:fine_upper.append(u[:,cold])
        for i in remainder:counts[owner(i)]-=1
        assert min(counts.values())>=0 and sum(counts.values())+fine_unknown==n-len(ids)
        # Batch the paid logits; no mark, raw cache or unbought cell is
        # opened in this residual computation.
        pairs=[(caps[node],c) for node,c in counts.items() if c]
        high=[]
        if pairs:
            wu=ph.wire.upper_weights(np.stack([a for a,_ in pairs],axis=1),pl)
            high.append(iv.up(wu*np.array([c for _,c in pairs])[None]))
        if fine_upper:
            high.append(ph.wire.upper_weights(np.concatenate(fine_upper,axis=1),pl))
        err=iv.positive_sum_bounds(np.concatenate(high,axis=1))[1] if high else np.zeros(len(q))
        fraction=np.minimum(1.,iv.up(err/iv.down(den+err)))
        out.append(dict(visible=n,mode=reader.mode,region_width=reader.w,
                     paid_raw_keys=len(ids),coarse_unbought=sum(counts.values()),fine_unbought=fine_unknown,
                     upper_unbought=err.tolist(),lower_bought=den.tolist(),ordinary_upper=fraction.tolist(),
                     trial_K=source[(n,reader.mode)]['paid_K_B']))
        assert np.all(fraction+1e-10>=source[(n,reader.mode)]['observed_ordinary_unopened_fraction'])
        return results,proof
    walker.serve=with_ordinary

def main(repo,raw,cfg,primary,out):
    packet=model.configure(repo,cfg)
    r=json.loads(primary.read_text())
    src={(z['visible'],z['mode']):z for c in r['cases'] for z in c['rows']}
    ans=[]
    attach(ans,src)
    ph=model.ph
    phases=(65088,65471);model.cells.PHASES['target']=phases
    case=next(x for x in json.loads((packet/'bound-slack/ladder/ladder-pg19-v2.json').read_text())['cases'] if x['nominal']==65536)
    dirs={(x['case'],x['offset']):x for x in json.loads((packet/'bound-slack/ladder/hierarchical-pg19.json').read_text())['results']}
    b,nb=ph.train(raw,'external-target',256);books=model.learn(raw,phases,ph.CAL)
    wr=model.Writer(books,ph.Records(b,nb),phases)
    with np.load(raw/'pg19-65536/layer_17.npz',allow_pickle=False) as z:
        words=z['k'][:,0];value=z['v'][:,0];q=ph.prior.decode(z['q'][:,:4])
    for ref in case['rows']:
        for v in case['publication']:
            seal=v['pool']
            if wr.raw_m<seal<=ref['pool']:wr.write(words,seal,value)
        for mode in ['base','frontier','pyramid']:
            off=ref['offset']; prev=src[(ref['visible'],mode)]
            got=model.serve_one(wr,q[off],words,value,ref,dirs[(case['case'],off)],65536,mode,
                                model.struct.unpack('<d',wr.norm)[0])
            assert got['paid_K_B']==prev['paid_K_B'] and got['output_sha256']==prev['output_sha256']
            print(mode,off,ans[-1]['ordinary_upper'],flush=True)
            out.write_text(json.dumps(dict(primary_sha256=ph.prior.digest(primary),results=ans),indent=2,sort_keys=True)+'\n')
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for arg in ('repo','raw','cfg','primary','out'):ap.add_argument(arg,type=Path)
    main(**vars(ap.parse_args()))
