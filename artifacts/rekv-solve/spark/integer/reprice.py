"""Reprice exact repairs on first-page dictionaries verified by completion.py."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from completion import panels,pack

def tape(x):
    p=len(x)//128
    ex=((x[:p*128]>>7)&255).reshape(-1,128*128)
    keys=(-np.bincount(ex[0],minlength=256)).argsort(kind='stable')[:16]
    invalid=np.ones(256,bool)
    invalid[keys]=False
    bad=invalid[ex].sum(1).astype(int)
    # The fixed trailer marker also costs one byte on a raw escape.
    amount=128*((np.minimum(32768,24576+3*bad)+128)//128)
    return amount,pack.align(32+8*(p+1))

def reprice(name,base,input):
    payload=(base/'manifest.json').read_bytes()
    assert hashlib.sha256(payload).hexdigest()==panels.MANIFESTS[name]
    metas={m['id']:m for m in json.loads(payload)['prompts']}
    lookup={}
    for s in map(json.loads,open(input)):
        prompt,layer,g,end=s['id']
        key=prompt,layer,g
        if key not in lookup:
            file=base/prompt/('layer_%02d.npz'%layer)
            assert hashlib.sha256(file.read_bytes()).hexdigest()==s['input_sha256']
            length=metas[prompt]['prefill_length']
            with np.load(file) as d:
                c,f=tape(d['k'][:length,g])
                d,h=tape(d['v'][:length,g])
            lookup[key]=(c+d,f+h)
        cost,header=lookup[key]
        assert sum(cost)+header+512*(end+1-128*len(cost))==s['packed_first']
        for arm in s['results'].values():
            for rec in arm['limits'].values():
                ids=range(len(cost)) if rec['completion_tiles'] else rec['opens']
                b=rec['billed']
                if not len(ids):continue
                detailed=int(sum(cost[i] for i in ids))+header
                diff=b['exact']-detailed
                b['exact']=detailed
                b['logical']-=diff
                b['line_padded']-=diff
                b['no_reuse_stress']-=6*diff
        print(json.dumps(s,allow_nan=False))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('panel',choices=panels.MANIFESTS)
    parser.add_argument('captures',type=Path)
    parser.add_argument('completion_receipt',type=Path)
    args=parser.parse_args()
    reprice(args.panel,args.captures,args.completion_receipt)
