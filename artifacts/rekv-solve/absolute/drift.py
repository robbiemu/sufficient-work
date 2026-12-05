"""Observed and forecast signed mass pressure on the midpoint certificate."""
import argparse
from hashlib import sha256
from pathlib import Path
import json

import numpy as np

import centered
import compact
import extension
import midpoint
from directed import rounded,aligned

PREFIX=('drift-proxy','drift-center25','drift-sqrt','drift-dilute','drift-first','drift-center125')
FEEDBACK=('drift-both','drift-norm','drift-mass','drift-sqrt-open','drift-dilute-open')
STATIC=(*extension.STATIC,*PREFIX)
ADAPT=('observed','observed+','mass',*FEEDBACK)
METHODS=(*extension.METHODS,*PREFIX,*FEEDBACK)
DEEP='d21a29ef7c3156f69f6a4750aeed7aadda2a0ffa78784ec8da5353066e7c8f90'

class DriftReader(midpoint.MidReader):
    def initial(self):
        if self.mode=='drift-first':
            d=self.data
            return self.priority(d.proxy+.045*(1+d.gain_share),d.T,False)
        return super().initial()

    def refresh(self):
        if not self.mode.startswith('drift-'):
            return super().refresh()
        mode,d=self.mode,self.data
        ids=np.flatnonzero(self.closed)
        prior=d.gain_share
        used=rounded(d.initial[2]-self.remaining[2])
        used_center=rounded(d.initial[1]-self.remaining[1])
        suffix=rounded(d.suffix[0])
        gain,eta,T=prior,d.proxy,d.T
        if mode in FEEDBACK:
            O=rounded(self.opened[0])
            confirmed=rounded(self.opened[0]-d.suffix[0])
            actual=np.divide(confirmed-used_center,used,out=prior.copy(),where=used>0)
            if mode!='drift-norm':
                gain=np.clip(actual,-1.,1.)
                T=np.maximum(O,self.z+gain*self.m)
            if mode!='drift-mass':
                eta=np.linalg.norm(self.num/O[:,None]-d.anchor,axis=-1)/d.vhi
        else:
            O=suffix+np.maximum(0.,used_center+prior*used)
            if mode=='drift-center25':eta=np.hypot(d.proxy,.25)
            if mode=='drift-center125':eta=np.hypot(d.proxy,.125)
        if mode in ('drift-dilute','drift-dilute-open'):
            eta=eta*np.minimum(1.,O/T)
        coeff=eta+.045*(1.+gain)
        cost=(d.b[:,ids]+coeff[:,None]*d.coeff[2][:,ids])/T[:,None]
        weight=(self.d+self.m*coeff)/T
        if mode in ('drift-sqrt','drift-sqrt-open'):
            weight=np.sqrt(weight)
        priority=(cost*weight[:,None]).max(0)
        self.ledger['coeff_read']+=36*len(ids)
        self.ledger['sort']+=d.p+16*len(ids)
        self.rankings+=1
        return ids[np.argsort(-priority,kind='stable')]

    def report(self,*candidate):
        ans=super().report(*candidate)
        # Charge retention of signed forecast inputs if needed after expansion.
        if self.mode.startswith('drift-') and self.mode!='drift-first':
            state=3*6*272
            ans['totals']+=state;ans['state']+=state;ans['spill_each_batch']+=2*state*self.batches
        return ans

centered.CenterReader=DriftReader

def deep(path):
    payload=(path/'manifest.json').read_bytes()
    assert sha256(payload).hexdigest()==DEEP
    meta=json.loads(payload)
    for j,case in enumerate(meta['prompts']):
        case['length']=case['rows']
        for k,layer in enumerate(meta['layers']):
            # One independent reference per prompt/context with varying layers.
            audits=[(0,j%2)] if k==j%3 else []
            yield None,None,None,path/case['id'],case,layer,None,range(4),audits,DEEP

def replay(args):
    prior=list(map(json.loads,args.resume.open())) if args.resume else None
    witnesses=list(map(json.loads,args.witness.open())) if args.witness else None
    if args.deep:
        compact.heldout=deep
        args.heldout=args.deep
    for i,(ident,d,_) in enumerate(compact.groups(args)):
        compact.compact(d)
        midpoint.setup(d)
        midpoint.prepare(d,'spectral')
        if prior:
            row=prior[i]
            assert row['id']==ident['id'] and row['manifest']==ident['manifest']
            assert centered.price_floor(d,row['floor']['prices'])==row['floor']
            row['methods'].update({mode:centered.run(d,mode,4) for mode in (*PREFIX,*FEEDBACK)})
        else:
            price=witnesses[i]['floor']['prices'] if witnesses else None
            floor=centered.price_floor(d,price)
            methods={m:centered.run(d,m,4) for m in METHODS}
            row=dict(**ident,family='spectral',plain=compact.plain_cost(d),packed=d.packed,bf16=d.bf16,n=d.n,pages=d.p,
                     sidecar=d.sidecar+4*aligned(8*d.p)+520,at=4,floor=floor,methods=methods,
                     eta_cap=d.eta_cap,eta_proxy=d.proxy.tolist(),width=d.width_median,association=d.assoc_median,
                     audit=d.reference is not None)
        assert all(row['floor']['checkpoint']<=s['batches'] for s in row['methods'].values())
        extension.add_values(row,d)
        if witnesses:assert row==witnesses[i]
        print(json.dumps(row,allow_nan=False),flush=True)
    assert not prior or i+1==len(prior)
    assert not witnesses or i+1==len(witnesses)

def select(rows,modes):
    result={}
    for key in ('joint','pg19','ruler'):
        subset=[s for s in rows if key=='joint' or s['id'][0].startswith(key)]
        def price(m):
            return (np.mean([s['methods'][m]['kv_bytes']/s['plain_kv'] for s in subset]),m)
        result[key]=min(modes,key=price)
    return result

def report(rows,training):
    selected=select(training,STATIC);adaptive=select(training,ADAPT)
    strata={}
    for r in rows:
        work=r['id'][0].split('-')[0]
        r['methods']['global']=r['methods'][selected['joint']]
        r['methods']['workload']=r['methods'][selected[work]]
        r['methods']['chosen']=r['methods'][adaptive['joint']]
        for key in ('joint',work,work+('8' if r['n']<10000 else '32'),str(r['id'][1])):
            strata.setdefault(key,[]).append(r)
    def stats(x):
        return [round(float(z),5) for z in (np.mean(x),np.median(x),np.quantile(x,.95,method='inverted_cdf'),np.max(x))]
    for key,S in strata.items():
        for field,denom in [('bytes','plain'),('kv_bytes','plain_kv')]:
            base=np.array([s[denom] for s in S])
            records={m:[s['methods'][m] for s in S] for m in S[0]['methods']}
            bills={m:np.array([z[field] for z in rec]) for m,rec in records.items()}
            bills['static_envelope']=np.stack([bills[m] for m in STATIC]).min(axis=0)
            weighted=bills['chosen']
            hits=np.array([s['floor']['checkpoint'] for s in S])
            static_ticks=np.array([min(s['methods'][m]['batches'] for m in STATIC) for s in S])
            outcomes={}
            for m,x in bills.items():
                delta=x-weighted
                f=dict(bytes=stats(x),ratio=stats(x*100/base),below=int(sum(x<base)),
                       saving=float(np.mean(100*delta/base)),saved_bytes=float(np.mean(delta)),
                       wins=int(sum(delta>0)),losses=int(sum(delta<0)))
                if m!='static_envelope':
                    rec=records[m]
                    f.update(floor_hits=int(sum(z['batches']==h for z,h in zip(rec,hits))),
                        bound=max(max(z['bounds']) for z in rec),error=max(max(z['actual']) for z in rec),
                        retries=sum(z['candidates']-1 for z in rec),
                        spill=stats((x+np.array([z['spill_each_batch'] for z in rec]))*100/base))
                outcomes[m]=f
            print(json.dumps(dict(group=key,metric=field,N=len(S),static=selected,adaptive=adaptive,dense=stats(base),
                width=np.median([s['width'] for s in S]),association=np.median([s['association'] for s in S]),
                static_floor_hits=int((static_ticks==hits).sum()),audits=sum(s['audit'] for s in S),methods=outcomes)))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fresh',type=Path,default=Path('/private/tmp/sufficient-work-rekv-fresh-01a2277a'))
    p.add_argument('--deep',type=Path)
    p.add_argument('--artifacts',type=Path,default=Path('/private/tmp/sufficient-work-kv-lean.6bJu7q/artifacts'))
    p.add_argument('--audit',action='store_true')
    p.add_argument('--codec',action='store_true')
    p.add_argument('--resume',type=Path)
    p.add_argument('--witness',type=Path)
    p.add_argument('--report',type=Path)
    p.add_argument('--training',type=Path)
    p.set_defaults(panel='fresh',early=False,heldout=None,limit_streams=None,variant=['a35'])
    args=p.parse_args()
    if args.report:
        rows=list(map(json.loads,args.report.open()))
        training=list(map(json.loads,args.training.open())) if args.training else rows
        report(rows,training)
    else:
        replay(args)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('verification requires assertions')
    main()
