"""Bound ordinary unopened mass from conditioned regions and already-paid operands."""
import argparse
import json
from pathlib import Path

import numpy as np

import conditional_hull as mod


def ordinary(reader, q, native, m, n, ids, pivots):
    iv, ph = mod.iv, mod.ph
    known=ph.prior.decode(native[ids]); heads=np.arange(len(q))
    raw=np.concatenate([b for _,b in iv.iter_bf16_dots(q,known)],axis=1)
    winners=np.searchsorted(ids,pivots)
    assert np.array_equal(ids[winners],pivots)
    pivot_lower=iv.scores(q,known[winners])[0][heads,heads]
    weights=iv.exp_bounds(*iv.shifted_dot_bounds(raw,raw[heads,winners],mod.D))[0]
    bought_lower=iv.positive_sum_bounds(weights)[0]
    counts={node:node[1] for node in reader.coarse_sets}
    caps=dict(reader.bounds)
    for block, bound in reader.refined.items():
        start=block*mod.SUBWIDTH
        parent=reader.owner(start)
        counts[parent]-=mod.SUBWIDTH
        child=(start,mod.SUBWIDTH)
        counts[child]=mod.SUBWIDTH
        caps[child]=np.minimum(bound,caps[parent])

    def owner(row):
        block=row//mod.SUBWIDTH
        return (block*mod.SUBWIDTH,mod.SUBWIDTH) if block in reader.refined else reader.owner(row)

    remaining=set(int(i) for i in ids if i<m)
    opened_fine=[]; n_fine=0
    for block in sorted(reader.fine_indices):
        start=block*mod.SUBWIDTH
        node=owner(start)
        counts[node]-=mod.SUBWIDTH
        page,slot=divmod(block,128//mod.SUBWIDTH)
        upper=np.minimum(caps[node][:,None],reader.pages[page].fine[slot][0])
        unopened=[]
        for i in range(mod.SUBWIDTH):
            if start+i in remaining:
                remaining.remove(start+i)
            else:
                unopened.append(i)
        n_fine+=len(unopened)
        if unopened:
            opened_fine.append(upper[:,unopened])
    for row in remaining:
        counts[owner(row)]-=1
    assert min(counts.values())>=0 and sum(counts.values())+n_fine==n-len(ids)

    pairs=[(caps[node],count) for node,count in counts.items() if count]
    upper_parts=[]
    if pairs:
        cap=np.stack([bound for bound,_ in pairs],axis=1)
        multiples=np.array([count for _,count in pairs])
        upper_parts.append(iv.up(ph.wire.upper_weights(cap,pivot_lower)*multiples[None,:]))
    if opened_fine:
        upper_parts.append(ph.wire.upper_weights(np.concatenate(opened_fine,axis=1),pivot_lower))
    missing=iv.positive_sum_bounds(np.concatenate(upper_parts,axis=1))[1] if upper_parts else np.zeros(len(q))
    fraction=np.minimum(1.,iv.up(missing/iv.down(missing+bought_lower)))
    return dict(visible=n,mode=reader.mode,region_width=reader.w,paid_raw_keys=len(ids),
                coarse_unbought=sum(count for node,count in counts.items() if node[1]!=mod.SUBWIDTH),
                conditionally_bounded_unbought=sum(count for node,count in counts.items() if node[1]==mod.SUBWIDTH),
                fine_unbought=n_fine,upper_unbought=missing.tolist(),lower_bought=bought_lower.tolist(),
                ordinary_upper=fraction.tolist())


def main(repo,raw,cfg,primary,out):
    own=json.loads(primary.read_text())
    packet=mod.configure(repo,cfg)
    assert own['source_sha256']==mod.ph.prior.digest(Path(mod.__file__))
    sources={(r['visible'],r['mode']):r for c in own['cases'] for r in c['rows']}
    saved=mod.walker.serve
    checks=[]

    def with_ordinary(q,k,v,m,n,vmax,seed,payload,directory,issuer,gate):
        reader=mod.walker.Caps(payload,directory,len(q))
        result,proof=saved(q,k,v,m,n,vmax,seed,payload,directory,issuer,gate)
        ids=np.sort(np.fromiter(proof[-1],dtype=np.int64))
        record=ordinary(reader,q,k,m,n,ids,result['pivot'])
        row=sources[(n,reader.mode)]
        record.update(trial_K=row['paid_K_B'],observed_ordinary_unopened_fraction=row['observed_ordinary_unopened_fraction'])
        assert np.all(np.array(record['ordinary_upper'])>=record['observed_ordinary_unopened_fraction'])
        checks.append(record)
        return result,proof

    mod.walker.serve=with_ordinary
    args=argparse.Namespace(repo=repo,raw=raw,cfg=cfg,out=out.with_suffix('.replay.json'),
                            lengths=[c['nominal'] for c in own['cases']],
                            external='ruler' if all(k.startswith('ruler-') for k in own['training']) else 'all',
                            modes=['conditional'])
    mod.main(args)
    replay={(r['visible'],r['mode']):r for c in json.loads(args.out.read_text())['cases'] for r in c['rows']}
    assert replay==sources
    args.out.unlink()
    out.write_text(json.dumps(dict(primary_sha256=mod.ph.prior.digest(primary),results=checks),indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for name in ('repo','raw','cfg','primary','out'):
        ap.add_argument(name,type=Path)
    main(**vars(ap.parse_args()))
