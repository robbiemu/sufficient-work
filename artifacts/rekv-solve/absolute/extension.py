"""Frozen center-aware ranking controls and independent exact V charge."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

import absolute
import centered
import compact
from directed import pages,aligned

FORECASTS=('center05','center125','center25','sqrt','double')
STATIC=(*centered.FIXED,*FORECASTS)
METHODS=(*centered.MODES,*FORECASTS)
SECOND='e4f1bfc61b77595694bfa9e60a0935a82392ec40e532e3dc6206605a0639020e'

def second(path):
    payload=(path/'manifest.json').read_bytes()
    assert hashlib.sha256(payload).hexdigest()==SECOND
    for meta in json.loads(payload)['prompts']:
        meta['length']=meta['rows']
        yield None,None,None,path/meta['id'],meta,0,None,range(4),[(0,0)],SECOND

class Alternatives(centered.CenterReader):
    def refresh(self):
        d,mode=self.data,self.mode
        if mode not in FORECASTS:
            return super().refresh()
        extra={'center05':.05,'center125':.125,'center25':.25}
        if mode in extra:
            return self.priority(np.hypot(d.proxy,extra[mode]),d.T,True)
        ids=np.flatnonzero(self.closed)
        eta=d.proxy
        cost=(d.b[:,ids]+eta[:,None]*d.coeff[2][:,ids])/d.T[:,None]
        weight=(self.d+self.m*eta)/d.T
        score=((weight**(.5 if mode=='sqrt' else 2))[:,None]*cost).max(0)
        self.ledger['coeff_read']+=36*len(ids)
        self.ledger['sort']+=d.p+16*len(ids)
        self.rankings+=1
        return ids[np.argsort(-score,kind='stable')]

centered.CenterReader=Alternatives

def packed_values(cache,check=True):
    """Independent exact coding of original BF16 V using seven-bin K layout."""
    if hasattr(cache,'vbytes'):
        return cache.vbytes
    word=(cache.values[:cache.n].astype('f4').view('u4')>>16).astype('u2')
    ex=((word>>7)&255).astype('i2')
    base=absolute.pick_base(ex)
    e=ex-base.repeat(32,0)[:cache.n].astype('i2')
    e[(e<0)|(e>6)]=7
    esc=e==7
    size=128+aligned(176*cache.c+pages(esc,cache.n).sum((1,2)))
    if check:
        top=np.where(esc,word,((word>>8)&128)|(word&127)).astype('u2')
        tag=np.full(128,3)
        for j,c in enumerate(cache.c):
            rows=slice(j*32,j*32+c)
            data=base[j].tobytes()+absolute.pack(e[rows],tag)+absolute.varpack(top[rows],np.where(esc[rows],16,8))
            assert aligned(len(data))==size[j]
            bins=np.frombuffer(data,'u1',128)
            step=absolute.unpack(data[128:128+48*c],tag,c)
            raw=absolute.varunpack(data[128+48*c:],np.where(step==7,16,8))
            decoded=np.where(step==7,raw,((bins+step)<<7)|((raw&128)<<8)|(raw&127))
            assert np.array_equal(decoded,word[rows])
    cache.vbytes=size
    return size

def add_values(row,data):
    vbytes=packed_values(data.cache)
    additional=int(data.directory)
    excess=vbytes-256*data.c
    row['plain_kv']=int(row['plain']+additional+excess.sum())
    row['matched_kv']=int(row['packed']+additional+excess.sum())
    row['v_directory']=additional
    for method in row['methods'].values():
        closed=np.unpackbits(np.frombuffer(bytes.fromhex(method['mask']),dtype='u1'))[:data.p]
        method['kv_bytes']=int(method['bytes']+additional+excess[closed==0].sum())

def run(args):
    original=list(map(json.loads,args.resume.open())) if args.resume else None
    witnesses=list(map(json.loads,args.witness.open())) if args.witness else None
    if args.second:
        compact.heldout=second
        args.heldout=args.second
    rows=[]
    for i,(ident,d,_) in enumerate(compact.groups(args)):
        compact.compact(d)
        centered.prepare(d)
        if original:
            row=original[i]
            assert row['id']==ident['id'] and row['manifest']==ident['manifest']
            assert centered.price_floor(d,row['floor']['prices'])==row['floor']
            row['methods'].update({mode:centered.run(d,mode,4) for mode in FORECASTS})
        else:
            prior=witnesses[i]['floor']['prices'] if witnesses else None
            floor=centered.price_floor(d,prior)
            row=dict(**ident,plain=compact.plain_cost(d),packed=d.packed,bf16=d.bf16,n=d.n,pages=d.p,
                 sidecar=d.sidecar+2*aligned(8*d.p)+520,at=4,
                 eta_cap=d.eta_cap,eta_proxy=d.proxy.tolist(),
                 eta_dense=(np.linalg.norm(d.dense-d.anchor,axis=1)/d.vhi).tolist(),
                 audit=d.reference is not None,floor=floor,
                 methods={mode:centered.run(d,mode,4) for mode in METHODS})
        assert all(row['floor']['checkpoint']<=m['batches'] for m in row['methods'].values())
        add_values(row,d)
        if witnesses:assert row==witnesses[i]
        rows.append(row)
        print(json.dumps(row,allow_nan=False),flush=True)
    assert not witnesses or len(rows)==len(witnesses)
    assert not original or len(rows)==len(original)

def select(rows):
    ans={}
    for case in ('joint','pg19','ruler'):
        pool=[r for r in rows if case=='joint' or r['id'][0].startswith(case)]
        scores={m:np.mean([r['methods'][m]['bytes']/r['plain'] for r in pool]) for m in STATIC}
        best=min(scores,key=lambda m:(scores[m],m))
        ans[case]=best
    return ans

def report(rows,parent):
    selected=select(parent)
    strata={}
    for r in rows:
        work=r['id'][0].split('-')[0]
        r['methods']['global']=r['methods'][selected['joint']]
        r['methods']['workload']=r['methods'][selected[work]]
        for key in ['joint',work,work+('8' if r['n']<10000 else '32')]:
            strata.setdefault(key,[]).append(r)
    def stats(x):
        return [round(float(z),5) for z in (np.mean(x),np.median(x),np.quantile(x,.95,method='inverted_cdf'),np.max(x))]
    for key,S in strata.items():
        for field,denom in [('bytes','plain'),('kv_bytes','plain_kv')]:
            base=np.array([s[denom] for s in S])
            statuses={m:[s['methods'][m] for s in S] for m in S[0]['methods']}
            bills={m:np.array([z[field] for z in group]) for m,group in statuses.items()}
            bills['static_envelope']=np.stack([bills[m] for m in STATIC]).min(axis=0)
            weighted=bills['observed']
            hits=np.array([s['floor']['checkpoint'] for s in S])
            static_ticks=np.array([min(s['methods'][m]['batches'] for m in STATIC) for s in S])
            results={}
            for m,x in bills.items():
                delta=x-weighted
                f=dict(bytes=stats(x),ratio=stats(x*100/base),below=int(sum(x<base)),
                    saved_by_observed=float(np.mean(100*delta/base)),
                    bytes_saved_by_observed=float(np.mean(delta)),
                    paired_wins=int(sum(delta>0)),paired_losses=int(sum(delta<0)))
                if m!='static_envelope':
                    rec=statuses[m]
                    f.update(floor_hits=int(sum(z['batches']==h for z,h in zip(rec,hits))),
                        bound=max(max(z['bounds']) for z in rec),error=max(max(z['actual']) for z in rec),
                        retries=sum(z['candidates']-1 for z in rec),
                        spill=stats((x+np.array([z['spill_each_batch'] for z in rec]))*100/base))
                results[m]=f
            print(json.dumps(dict(group=key,metric=field,N=len(S),selector=selected,dense=stats(base),
                  static_floor_hits=int((static_ticks==hits).sum()),audits=sum(s['audit'] for s in S),
                  methods=results),allow_nan=False))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--artifacts',type=Path,default=Path('/private/tmp/sufficient-work-kv-lean.6bJu7q/artifacts'))
    p.add_argument('--fresh',type=Path,default=Path('/private/tmp/sufficient-work-rekv-fresh-01a2277a'))
    p.add_argument('--heldout',type=Path)
    p.add_argument('--second',type=Path)
    p.add_argument('--audit',action='store_true')
    p.add_argument('--resume',type=Path)
    p.add_argument('--report',type=Path)
    p.add_argument('--witness',type=Path)
    p.add_argument('--development',type=Path)
    p.add_argument('--codec',action='store_true')
    p.set_defaults(panel='fresh',early=False,limit_streams=None,variant=['a35'])
    args=p.parse_args()
    if args.report:
        rows=list(map(json.loads,args.report.open()))
        parent=list(map(json.loads,args.development.open())) if args.development else rows
        report(rows,parent)
    else:
        run(args)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('verification requires assertions')
    main()
