"""Validate frozen centered and signed midpoint readers on disjoint prompts."""
import argparse
from hashlib import sha256
from pathlib import Path
import gzip
import json

import numpy as np

import absolute
import compact
import centered
from directed import aligned,expand_bf16,verified_layer
import extension
import midpoint
import drift

MANIFEST='edbc9575d53c7d9a2960ac9c90010b26ff8b220b22699379a4770e3f2111793a'
CHOICES={
    'centered':dict(feedback='observed',global_static='center25',pg19='center125',ruler='large-first'),
    'midpoint':dict(feedback='observed+',global_static='drift-center25',pg19='large',ruler='double'),
}
STATIC={'centered':extension.STATIC,'midpoint':drift.STATIC}
METHODS={'centered':extension.METHODS,'midpoint':drift.METHODS}

def lines(path):
    with (gzip.open(path,'rt') if str(path).endswith('.gz') else path.open()) as f:
        yield from map(json.loads,f)

def inputs(path):
    payload=(path/'manifest.json').read_bytes()
    assert sha256(payload).hexdigest()==MANIFEST
    meta=json.loads(payload)
    assert meta['layers']==[0,27] and len(meta['prompts'])==8
    assert len(set(p['id'] for p in meta['prompts']))==8
    absolute.fixture()
    for j,case in enumerate(meta['prompts']):
        folder=path/case['id']
        n=case['prefill_length']
        for k,layer in enumerate(meta['layers']):
            name=f'layer_{layer:02d}.npz'
            with verified_layer(folder/name,case['layer_file_sha256']) as z:
                qw,kw,vw,pos=(z[key] for key in ('q','k','v','query_positions'))
            assert pos.tolist()==case['query_positions'] and qw.shape==(4,12,128)
            assert kw.shape==vw.shape==(case['rows'],2,128)
            for key,x in [('q',qw),('k',kw),('v',vw)]:
                digest=sha256(x.astype('<u2').tobytes()).hexdigest()
                assert x.dtype==np.uint16 and digest==case['operand_sha256_le_u16'][str(layer)][key]
            for g in range(2):
                c=compact.AbsoluteCache(kw[:,g],vw[:,g],n,3,5,check=True)
                for slot,position in enumerate(pos):
                    p=int(position)
                    q=expand_bf16(qw[slot,6*g:6*g+6])
                    audit=(slot==j%4 and k==j%2 and g==(j//2)%2)
                    d=compact.Group(c,q,p+1,audit=audit)
                    d.sidecar-=128*d.p
                    assert c.backing==d.packed-256*n-512*(d.N-d.n)
                    assert c.sumbytes==128*d.p
                    compact.compact(d)
                    yield [case['id'],layer,g,p],case['layer_file_sha256'][name],d

def evaluate(d,kind,prices):
    if kind=='centered':
        reader=extension.Alternatives
        cost=centered.floor_cost
        centered.prepare(d)
    else:
        reader=drift.DriftReader
        cost=midpoint.pressure
        midpoint.setup(d)
        midpoint.prepare(d,'spectral')
    floor=centered.price_floor(d,prices,cost)
    methods={m:centered.run(d,m,4,reader) for m in METHODS[kind]}
    assert all(floor['checkpoint']<=r['batches'] for r in methods.values())
    sidecar=d.sidecar+(4 if kind=='midpoint' else 2)*aligned(8*d.p)+520
    record=dict(sidecar=sidecar,plain=compact.plain_cost(d),packed=d.packed,floor=floor,methods=methods)
    extension.add_values(record,d)
    return record

def replay(root,witness=None):
    saved=lines(witness) if witness else None
    seen=0
    for ident,checksum,d in inputs(root):
        prev=next(saved) if saved else None
        row=dict(id=ident,manifest=MANIFEST,layer=checksum,n=d.n,pages=d.p,bf16=d.bf16,
                 audit=d.reference is not None)
        for kind in ('centered','midpoint'):
            prices=prev[kind]['floor']['prices'] if prev else None
            row[kind]=evaluate(d,kind,prices)
        for key in ('plain','packed','plain_kv','matched_kv','v_directory'):
            assert row['centered'][key]==row['midpoint'][key]
        if saved: assert row==prev
        print(json.dumps(row,allow_nan=False,separators=(',',':')),flush=True)
        seen+=1
    assert seen==128 and (not saved or next(saved,None) is None)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--witness',type=Path)
    args=p.parse_args()
    replay(args.input,args.witness)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('verification requires assertions')
    main()
