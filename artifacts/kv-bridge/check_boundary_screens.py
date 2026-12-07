"""Independent directed guard reconstruction and residual ledger check on frozen inputs."""
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import kv_cert_intervals as cert
from replay_li_levels import leaves
from direct import bf16, count


def quantile(seq):
    return sorted(seq)[math.ceil(.95*len(seq))-1]


def guard(capture, manifest, published, frozen):
    original = {tuple(v[x] for x in ('prompt','layer','group','position')):v for v in
                (json.loads(line) for line in gzip.open(published,'rt')) if v.get('route')=='native_sealed'}
    checks = {tuple(v[x] for x in ('prompt','layer','group','position')):v for v in frozen['rows']}
    assert len(original)==len(checks)==64 and set(original)==set(checks)
    rows = []
    lower_margin = float('inf')
    for p in manifest['prompts']:
        for name in p['layer_file_sha256']:
            layer = int(Path(name).stem.split('_')[-1])
            path = capture / p['id'] / name
            assert hashlib.sha256(path.read_bytes()).hexdigest()==p['layer_file_sha256'][name]
            with np.load(path) as f:
                qs,ks,vs=f['q'],f['k'],f['v']
            for key,ref in original.items():
                if key[:2] != (p['id'],layer):
                    continue
                g,pos=key[2:]
                n=pos+1
                pressure=np.asarray(ref['pressure'])
                assert p['query_positions'][ref['offset']]==pos
                q=bf16(qs[ref['offset'],6*g:6*g+6])
                kval=bf16(ks[:n,g])
                val=bf16(vs[:n,g])
                vlo,vhi=cert.norm_bounds(val)
                slo,shi=cert.scores(q,kval)
                shift=shi.max(1,keepdims=True)
                wlo,whi=cert.exp_bounds(cert.down(slo-shift),cert.up(shi-shift))
                dlo=cert.positive_sum_bounds(wlo)[0]
                dhi=cert.positive_sum_bounds(whi)[1]
                qlo=cert.positive_sum_bounds(np.maximum(0.,cert.down(wlo*cert.down(vlo**2))))[0]
                qhi=cert.positive_sum_bounds(cert.up(whi*cert.up(vhi**2)))[1]
                rms2_lo,rms2_hi=cert.down(qlo/dhi),cert.up(qhi/dlo)
                req_lo=cert.down(cert.down(20*pressure)*vlo.max())
                req_hi=cert.up(cert.up(20*pressure)*vhi.max())
                min_pass=req_hi<=vlo.min()
                min_fail=req_lo>vhi.min()
                rms_pass=cert.up(req_hi**2)<=rms2_lo
                rms_fail=cert.down(req_lo**2)>rms2_hi
                assert np.all(min_pass^min_fail) and np.all(rms_pass^rms_fail)
                checked=checks[key]
                assert np.array_equal(checked['min_guard_pass'],min_pass)
                assert np.array_equal(checked['oracle_recertify'],rms_pass)
                minimum_margin=np.where(rms_pass,rms2_lo-cert.up(req_hi**2),cert.down(req_lo**2)-rms2_hi).min()
                lower_margin=min(lower_margin,minimum_margin)
                rows.append([p['workload'],bool(min_pass.all()),bool(rms_pass.all()),int(min_pass.sum()),int(rms_pass.sum())])
    return dict(calls=len(rows),unambiguous_heads=6*len(rows),minimum_squared_RMS_margin=lower_margin,
                by_workload={name:dict(groups=sum(r[0]==name for r in rows),min_groups=sum(r[1] for r in rows if r[0]==name),
                                      oracle_groups=sum(r[2] for r in rows if r[0]==name),min_heads=sum(r[3] for r in rows if r[0]==name),
                                      oracle_heads=sum(r[4] for r in rows if r[0]==name)) for name in ('pg19','ruler')})


def residual_head(w,base,v,v2,u):
    pool=len(u)
    residual=w[:pool]-base
    assert np.all(residual>=0)
    vmax=np.sqrt(v2[:pool].max())
    db=base.sum()+w[pool:].sum()
    nb=base@v[:pool]+w[pool:]@v[pool:]
    qb=base@v2[:pool]+w[pool:]@v2[pool:]
    if np.all(residual==0):
        return -1,nb/db
    l=math.log(4*161/.05)
    lt=l+math.log(2)
    for j in range(161):
        tau=2**(-j/4)
        heavy=np.flatnonzero(residual>=tau)
        light=np.flatnonzero((residual>=tau*u)&(residual<tau))
        k=len(light)
        dh=db+residual[heavy].sum()
        nh=nb+residual[heavy]@v[heavy]
        qh=qb+residual[heavy]@v2[heavy]
        c=nh/dh
        den=dh+tau*k
        dd=tau*(count(k,lt)[1]-k)
        if den<=dd:
            continue
        out=(nh+tau*v[light].sum(axis=0))/den
        R=vmax+np.linalg.norm(c)
        G=tau*np.sum((v[light]-c)**2)
        b=tau*R**2*l
        gplus=.25*(math.sqrt(2*b)+math.sqrt(2*b+4*(G+b/3)))**2
        zeta=math.sqrt(2*tau*gplus*lt)+2*tau*R*lt/3
        b=tau*vmax**2*l
        qminus=.25*(math.sqrt(2*b+4*max(0.,tau*v2[light].sum()-b/3))-math.sqrt(2*b))**2
        if (zeta+np.linalg.norm(out-c)*dd)/(den-dd)<=.05*math.sqrt((qh+qminus)/(den+dd)):
            return j,out
    raise AssertionError('unexpected fallback in frozen reference')


def residual(capture,manifest,frozen):
    rows=frozen['rows']
    groups={}
    max_reconstructed_error_delta=0.
    repro=[]
    for row in rows:
        for method,z in row['methods'].items():
            width,mode=method.split('-')
            parts=row['pool']//int(width)
            assert row['pool']==int(width)*parts
            assert not z['fallback']
            assert 0<=z['sample_rows']<=z['potential_rows']<=row['pool']
            assert z['row_bytes']==256*(z['sample_rows']+z['potential_rows'])+512*(row['n']-row['pool'])
            assert z['value_summary_bytes']==parts*(520 if mode=='constant' else 6*528)
            groups.setdefault((row['workload'],method),[]).append((row,z))
    for pidx in (0,4):
        p=manifest['prompts'][pidx]
        layer=manifest['layers'][1 if pidx else 0]
        g=1 if pidx else 0
        offset=manifest['primary_offsets'][3]
        pos=p['query_positions'][offset]
        row=next(r for r in rows if (r['prompt'],r['layer'],r['group'],r['position'])==(p['id'],layer,g,pos))
        n,pool=row['n'],row['pool']
        with np.load(capture/p['id']/f'layer_{layer:02d}.npz') as f:
            qraw,keys,val=f['q'],bf16(f['k'][:n,g]),bf16(f['v'][:n,g])
        key_order=np.r_[leaves(keys[:pool],True)[0],np.arange(pool,n)]
        q=bf16(qraw[offset,6*g:6*g+6])
        qp=bf16(qraw[offset-1,6*g:6*g+6])
        scores=q@keys.T/math.sqrt(q.shape[1])
        logs=scores-scores.max(axis=1)[:,None]
        logs=logs[:,key_order]
        prev=qp@keys[:pool].T/math.sqrt(q.shape[1])
        prev=(prev-prev.max(axis=1)[:,None])[:,key_order[:pool]]
        w=np.exp(logs)
        vv=val[key_order]
        v2=np.einsum('ij,ij->i',vv,vv)
        u=(1-np.random.default_rng(np.random.SeedSequence([7,pidx,layer,g,pos])).random(pool))[key_order[:pool]]
        truth=w@vv/w.sum(axis=1)[:,None]
        rms=np.sqrt((w@v2)/w.sum(axis=1))
        for method,x in row['methods'].items():
            wid,mode=method.split('-')
            width=int(wid)
            dev=logs[:,:pool].reshape(6,-1,width)
            previous=prev.reshape(6,-1,width) if mode=='anchor' else 0.
            logbase=np.minimum(dev,previous+(dev-previous).min(2,keepdims=True))
            base=np.minimum(w[:,:pool],np.exp(logbase.reshape(6,pool)))
            out=[residual_head(wh,bh,vv,v2,u) for wh,bh in zip(w,base)]
            js=[o[0] for o in out]
            assert js==x['levels']
            ours=np.linalg.norm(np.asarray([o[1] for o in out])-truth,axis=1)/rms
            err=abs(max(ours)-x['worst_error'])
            assert err<1e-12
            max_reconstructed_error_delta=max(err,max_reconstructed_error_delta)
            res=w[:,:pool]-base
            taus=(2.**(-np.asarray(js)/4))[:,None]
            sampled=(res>=taus*u).any(axis=0)
            possible=(res.reshape(6,-1,width).max(2,keepdims=True)>=taus[:,:,None]*u.reshape(-1,width)).any(0)
            assert sampled.sum()==x['sample_rows'] and possible.sum()==x['potential_rows']
            repro.append([p['id'],layer,g,offset,method,js])
    summary={}
    for (wl,method),g in groups.items():
        vals=[z['row_bytes']+z['value_summary_bytes'] for _,z in g]
        comp=[84*x['pool']+512*(x['n']-x['pool']+x['reference_rows']) for x,_ in g]
        summary[f'{wl}_{method}']=dict(groups=len(g),reference_p95=quantile([x['reference_rows'] for x,_ in g]),
            samples_p95=quantile([z['sample_rows'] for _,z in g]),potential_p95=quantile([z['potential_rows'] for _,z in g]),
            fewer_samples=sum(z['sample_rows']<x['reference_rows'] for x,z in g),model_p95=quantile(vals),
            li_floor_plus_sample_p95=quantile(comp),cheaper_than_li_floor_plus_samples=sum(v<b for v,b in zip(vals,comp)),
            p95_fraction_dense_kv=quantile([v/(512*x['n']) for v,(x,z) in zip(vals,g)]))
    return dict(groups=len(rows),ledgers=sum(len(g) for g in groups.values()),reconstructed=repro,
                max_reconstructed_error_difference=max_reconstructed_error_delta,summary=summary)


def main():
    root, published, capture, manifest, output=map(Path,sys.argv[1:])
    m=json.loads(manifest.read_text())
    a=guard(capture,m,published,json.loads((root/'guard-screen.json').read_text()))
    print(a,flush=True)
    b=residual(capture,m,json.loads((root/'residual-stop.json').read_text()))
    print('ledger rows',b['ledgers'],'independent stops',6*len(b['reconstructed']),flush=True)
    output.write_text(json.dumps(dict(guard=a,residual=b),indent=2)+'\n')


if __name__=='__main__':
    main()
