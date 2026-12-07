"""Independent exact histogram, code-line, charged spool and raw-target check."""
import argparse
from decimal import Decimal,localcontext
import gzip
import json
from pathlib import Path
import struct
import sys
import zlib
import numpy as np

import coded_projection as cp
import greedy_baselines as b


def align(n):
    return ((int(n)+127)//128)*128


def lines(bits,mask):
    pages=len(bits)//128
    used=align(32+8*(pages+1))
    for tile in range(pages):
        widths=bits[128*tile:128*(tile+1)]
        keep=mask[tile]
        if not keep.any(): continue
        paid={0};pos=32
        for yes,width in zip(keep,widths):
            size=16*int(width)+(4 if width<16 else 0)
            if yes:
                paid.update(range(pos//128,(pos+size-1)//128+1))
            pos+=size
        used+=128*len(paid)
    return used


def spool_size(tile):
    words=tile.astype('<i2').tobytes()
    transposed=words[0::2]+words[1::2]
    encoded=zlib.compress(transposed,1)
    if align(2+len(encoded))<len(words):
        payload=struct.pack('<H',len(encoded))+encoded
        record=payload+b'\0'*(align(len(payload))-len(payload))
    else:
        record=words
    if len(record)==len(words):
        decoded=record
    else:
        n=struct.unpack_from('<H',record)[0]
        exp=zlib.decompress(record[2:2+n])
        decoded=bytearray(len(words))
        decoded[::2]=exp[:len(words)//2];decoded[1::2]=exp[len(words)//2:]
    assert bytes(decoded)==words
    return len(record)


def main():
    ap=argparse.ArgumentParser()
    for a in ['captures','manifest','formats','ref','out']:ap.add_argument(a,type=Path)
    args=ap.parse_args()
    opts=argparse.Namespace(captures=args.captures,manifest=args.manifest,formats=args.formats,
                            budget=[.02],layer=[13],prompt=['pg19-test-26239-16384','ruler-niah_multikey_1-seed-40-24576'],
                            residual_bits=16,residual_margin=.006,compress_spool=True,tail_priority=True,offset=[1,31,63])
    man=json.loads(args.manifest.read_bytes())
    ref=cp.read_json_gzip(args.ref)['rows'];facts={};measure=[]
    for p in man['prompts']:
        if p['id'] not in opts.prompt:continue
        pos=p['query_positions'];pool=(pos[0]+1-64)//128*128
        with np.load(args.captures/p['id']/'layer_13.npz') as dat:
            for g in [0,1]:
                raw=cp.engine.decode(dat['v'][:,g]); qs=cp.engine.decode(dat['q'][:,6*g:6*g+6])
                bits,_=b.encode(raw[:pool],.02)
                for off in [0,*opts.offset]:facts[(pos[off]+1,qs[off].tobytes())]=(raw,bits)
    e=cp.engine; original=e.opening_plan; exc=e.execute; saved=e.hashes
    state={}
    def digest(a):
        if a.shape==(6,128) and a.dtype.kind=='f':state['out']=a.copy()
        return saved(a)
    def plan(code,units,sigma,scale,tail,fixed):
        mask,cut,error=original(code,units,sigma,scale,tail,fixed)
        sq=np.where(mask[None],0,code).astype('i8')**2
        power=sq.sum(2)
        with localcontext() as ctx:
            ctx.prec=70
            for h in range(6):
                exact=sum(Decimal(int(t)).sqrt()*Decimal.from_float(float(u))*Decimal.from_float(float(s))
                          for t,u,s in zip(power[h],units[h],sigma))
                assert Decimal.from_float(float(error[h]))>=exact
        state['lengths']=np.array([spool_size(tile) for tile in code.transpose(1,0,2)])
        return mask,cut,error
    def execute(q,k,cv,pool,*args,**kwargs):
        state.clear();r,new=exc(q,k,cv,pool,*args,**kwargs)
        assert not r['fallback']
        p=pool//128;n=len(k)
        c=state['lengths'];assert np.array_equal(c,r['compressed_spool'])
        mask=r['mask'].reshape(p,128)
        bins=2*align(8*6*257)
        spool=int(c.sum()+c[mask.any(1)].sum())+2*align(8*(p+1))
        scratch=spool+bins+2*align(2*p)+2*align(2*6*p)+align(4*p)+align(2*128*p)
        static=align(2*128*p)+2*align(4*p)+align(4*pool)+128
        raw,bits=facts[n,q.tobytes()]
        ww=q@k.T/np.sqrt(128);ww=np.exp(ww-ww.max(1)[:,None]);ww/=ww.sum(1)[:,None]
        yy=ww@raw[:n];rms=np.sqrt(ww@np.einsum('ij,ij->i',raw[:n],raw[:n]))
        rate=np.linalg.norm(state['out']-yy,axis=1)/rms
        assert np.all(rate<np.array(r['bound'])*1.02+.02)
        measure.append({'spool':spool,'charge_without_key_or_old':int(static+scratch+lines(bits,mask)+256*(n-pool)),
            'raw_observed':float(max(rate))})
        return r,new
    e.opening_plan=plan;e.execute=execute;e.hashes=digest
    rows=cp.run(opts)
    key=lambda r:(r['prompt'],r['layer'],r['group'],r['offset'],r['mode'])
    ref={key(r):r for r in ref}
    assert len(rows)==len(measure)
    for r,m in zip(rows,measure):
        assert r==ref[key(r)]
        assert r['packed_key']+r['old_traffic']+m['charge_without_key_or_old']==r['total']
        m.update(prompt=r['prompt'],layer=r['layer'],group=r['group'],offset=r['offset'],mode=r['mode'])
    args.out.write_text(json.dumps({'matched':len(rows),'checks':measure},separators=(',',':'))+'\n')


if __name__=='__main__':
    main()
