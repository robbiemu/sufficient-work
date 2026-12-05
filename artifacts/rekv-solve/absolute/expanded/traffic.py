"""Rebuild packed sizes and validate selective byte charges without a score reader."""
import argparse
import gzip
import json
from hashlib import sha256
from pathlib import Path

import numpy as np

MANIFEST='edbc9575d53c7d9a2960ac9c90010b26ff8b220b22699379a4770e3f2111793a'

def pad(x):
    return 128*((x+127)//128)

def page(word,split):
    c=len(word)
    exponent=((word >> 7) & 255).astype(int)
    assert exponent.max()<255
    windows=np.maximum(1,exponent.max(0)[None,:]-np.arange(6,10)[:,None])
    offsets=exponent[None,:,:]-windows[:,None,:]
    hits=((offsets>=0)&(offsets<=6)).sum(axis=1)
    base=windows[hits.argmax(axis=0),np.arange(128)]
    offset=exponent-base
    escape=(offset<0)|(offset>=7)
    bits=11*128*c+8*int(escape.sum())
    plain=128+pad(bits//8)
    if not split:
        return plain
    # Choose the 384 least expensive deferred mantissa positions.
    price=(2*base[:,None]+np.arange(5)).ravel()
    width=np.bincount(np.argsort(price,kind='stable')[:384]//5,minlength=128)
    overlap=np.maximum(0,np.minimum(offset+7,5+width)-np.maximum(offset,5))
    high=128+pad((bits-int(overlap[~escape].sum())+7)//8)
    return plain,high,pad(48*c)

def layout(K,V):
    assert K.shape==V.shape and K.shape[1]==128
    return np.array([(len(k),*page(k,True),page(V[i:i+32],False))
                     for i in range(0,len(K),32) for k in [K[i:i+32]]]).T

def validate(r,sizes):
    count,plain,high,low,val=sizes
    n,P=int(count.sum()),len(count)
    suffix=512*(r['id'][-1]+1-n)
    directory=pad(8*(P+1))
    assert n==r['n'] and P==r['pages'] and suffix>0 and r['bf16']==512*n+suffix
    checked=0
    for kind in ('centered','midpoint'):
        model=r[kind]
        mid=int(kind=='midpoint')
        assert model['plain']==suffix+directory+plain.sum()+256*n
        assert model['packed']==suffix+directory+(high+low).sum()+256*n
        assert model['plain_kv']==suffix+2*directory+(plain+val).sum()
        assert model['matched_kv']==suffix+2*directory+(high+low+val).sum()
        assert model['v_directory']==directory
        assert model['sidecar']==16+648*P+(2+2*mid)*pad(8*P)+520
        for name,m in model['methods'].items():
            mask=np.unpackbits(np.frombuffer(bytes.fromhex(m['mask']),'u1'))
            assert len(mask)==8*((P+7)//8) and not np.any(mask[P:])
            opened=mask[:P]==0
            q=int(opened.sum())
            rows=int(count[opened].sum())
            assert (q,rows)==(m['opened'],m['rows'])
            assert q==(P*m['batches']+31)//32 and m['candidates']==1
            ranked=(m['batches']>4 and name not in ('blind','fixed') and not name.endswith('-first'))
            ranks=1+int(ranked)
            k=P+(28*P//32 if ranked else 0)
            assert ranks==m['rankings']
            book=dict(directory=directory,prefix=int(high.sum()),sidecar=16+128*P,
                      tape_write=24*P+9*n,coeff_write=36*P,raw_suffix=suffix,
                      tail=int(low[opened].sum()),bases=128*q,values=256*rows,
                      tape_read=24*q+9*rows,coeff_read=36*(k+q)+12*(1+mid)*(P-q),
                      sort=ranks*P+16*k,index=5*q+P,centers=520*(P-q),
                      value_radius=pad(8*P),norms=pad(8*P)+520)
            if mid:
                book['moment_headers']=3*pad(8*P)
            raw=sum(book.values())
            packed=raw-256*rows+int(val[opened].sum())+directory
            assert book==m['ledger'] and (raw,packed)==(m['bytes'],m['kv_bytes'])
            extra=4896 if name.startswith('drift-') and name!='drift-first' else 0
            totals=6*(6*272+1024)+680+extra
            assert m['totals']==totals
            assert m['spill_each_batch']==2*totals*m['batches']
            assert m['state']==directory+totals+85*P+9*n
            checked+=1
    return checked

def run(root,receipts):
    blob=(root/'manifest.json').read_bytes()
    assert sha256(blob).hexdigest()==MANIFEST
    metadata=json.loads(blob)
    count=groups=0
    with (gzip.open(receipts,'rt') if receipts.suffix=='.gz' else receipts.open()) as f:
        for case in metadata['prompts']:
            for layer in metadata['layers']:
                file=root/case['id']/f'layer_{layer:02d}.npz'
                file_hash=sha256(file.read_bytes()).hexdigest()
                assert file_hash==case['layer_file_sha256'][file.name]
                with np.load(file,allow_pickle=False) as arrays:
                    K,V=arrays['k'],arrays['v']
                    assert K.dtype==V.dtype==np.uint16
                for g in (0,1):
                    n=case['prefill_length']
                    sizes=layout(K[:n,g],V[:n,g])
                    for position in case['query_positions']:
                        r=json.loads(next(f))
                        assert r['manifest']==MANIFEST and r['layer']==file_hash
                        assert r['id']==[case['id'],layer,g,position]
                        count+=validate(r,sizes)
                        groups+=1
        assert not f.read() and count==6272 and groups==128
    return count

if __name__=='__main__':
    if not __debug__:raise RuntimeError('verification requires assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('receipts',type=Path)
    args=p.parse_args()
    print(f"Independently validated {run(args.input,args.receipts)} byte ledgers.")
