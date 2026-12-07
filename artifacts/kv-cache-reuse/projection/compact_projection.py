"""Compact implementation of the previously paid masked-feature projection.

A fixed-point old-query key score deterministically reproduces the feature
bytes. Only one common bitmask per snapshot and block-integer old value
moments are persistent. The same exact packed K stream funds both queries.
"""
import argparse, gzip, hashlib, json
from pathlib import Path
import numpy as np
import cert_projection as base
from cert_projection import B,D,H,align,ci,decode,f32,hashes,nrm,sha,words,add,prod

# floor(255*exp(-i/sqrt(128))+.5) at integer dot-score drops i.
# The finite integers below are the feature definition, independent of exp accuracy.
LUT=np.array([255,233,214,196,179,164,150,137,126,115,105,96,88,81,74,68,62,57,52,48,44,40,36,33,31,28,26,23,21,20,18,16,15,14,13,12,11,10,9,8,7,7,6,6,5,5,4,4,4,3,3,3,3,2,2,2,2,2,2,1,1,1,1,1,1,1,1,1,1,1,1,0],dtype='u1')

def integer_tiles(x,axes):
    m=np.abs(x).max(axis=axes,keepdims=True)
    e=np.frexp(m)[1]-15
    return np.clip(np.rint(np.ldexp(x,-e)),-32767,32767).astype('i8'),e.squeeze(axes)

def feature(q, kinteger):
    ki,ke=kinteger
    qi,qe=integer_tiles(q,1)
    dots=np.einsum('hd,pid->hpi',qi,ki,optimize=False)
    drop=np.ldexp((dots.max(2,keepdims=True)-dots).astype(float),(qe[:,None]+ke[None])[:,:,None])
    idx=np.minimum(len(LUT)-1,np.floor(np.minimum(drop,255.)+.5)).astype('i8')
    return LUT[idx]

def compress_point(ap):
    bf=decode(ap['point'])
    block=bf.reshape(*bf.shape[:-1],4,32)
    exp=np.maximum(-133,np.frexp(np.abs(block).max(-1))[1]-7).astype('<i2')
    code=np.clip(np.rint(np.ldexp(block,-exp[:,:,:,None])),-127,127).astype('i1')
    recon=np.ldexp(code.astype(float),exp[:,:,:,None]).reshape(bf.shape)
    # Code points have seven significant bits and an exact dyadic scale.
    assert np.array_equal(decode(words(recon)),recon)
    err=f32(add(ap['gamma'].astype(float),nrm(ci.up(np.abs(bf-recon)))),True)
    return code,exp,err

def compressed_old(banks, q, kint):
    elig=np.stack([s['q'] for s in banks]);ids=np.linalg.norm(elig-q[None],axis=2).argmin(0)
    qa=np.array([banks[j]['q'][h] for h,j in enumerate(ids)])
    mask=np.stack([np.unpackbits(banks[j]['mask'],bitorder='little').reshape(-1,B) for j in ids])
    code=feature(qa,kint)*mask
    ptr=np.stack([banks[j]['point'][h] for h,j in enumerate(ids)])
    e=np.stack([banks[j]['exp'][h] for h,j in enumerate(ids)])
    unpack=np.ldexp(ptr.astype(float),e[:,:,:,None]).reshape(*code.shape[:2],D)
    gamma=np.stack([banks[j]['gamma'][h] for h,j in enumerate(ids)])
    return dict(q=qa,code=code,point=words(unpack),gamma=gamma),ids

def capture(feature_codes,q,keep,paid,center,method):
    a=base.harvest(q,feature_codes,keep,paid,center)
    if a is None:
        return None
    data,exp,gamma=compress_point(a)
    if not np.all(np.isfinite(gamma)):
        return None
    return dict(q=q.copy(),point=data,exp=exp,gamma=gamma,mask=np.packbits(keep.ravel(),bitorder='little'))

def concrete_sizes(pool):
    p=pool//B
    query=H*align(2*D)
    arrays=H*(align(p*D)+align(p*8)+align(p*4))
    mask=align((pool+7)//8)
    return query,arrays,mask

def run(captures,manifest,out,formats,opts):
    m=json.loads(manifest.read_bytes());docs=[];pm={}
    if formats:
        with gzip.open(formats,'rt') as f:fmt=json.load(f)
        for r in fmt['layouts']:pm[r['prompt'],r['layer'],r['group'],r['pool']]=r['layouts']['deflate']['packed']
    for pr in m['prompts']:
        if opts.prompt and pr['id'] not in opts.prompt:continue
        for fn,digest in pr['layer_file_sha256'].items():
            path=captures/pr['id']/fn;assert sha(path)==digest
            with np.load(path,allow_pickle=False) as z:
                assert z['query_positions'].tolist()==pr['query_positions']; qq,kk,vv=z['q'],z['k'],z['v']
            layer=int(fn[6:8]); pos=pr['query_positions']; offs=[i for i in m['primary_offsets'] if i<len(pos)]
            for g in range(2):
                q=decode(qq[:,g*H:g*H+H]); k=decode(kk[:,g]); v=decode(vv[:,g])
                pool=(pos[0]+1-64)//B*B;st,cap=base.seal(v[:pool])
                kint=integer_tiles(k[:pool].reshape(-1,B,D),(1,2))
                for mode in opts.modes:
                    bank=[]
                    for t,j in enumerate(offs):
                        n=pos[j]+1
                        new=(mode=='bank' and t%2==0 and t<len(offs)-1) or (mode=='one' and t==0 and len(offs)>1)
                        current=feature(q[j],kint) if new else None
                        old,idx=compressed_old(bank,q[j],kint) if bank else (None,np.full(H,-1))
                        row,fresh=base.execute(q[j],k[:n],v[:n],pool,st,cap,[] if old is None else [old],new,
                            capture_hook=(lambda q_,unused,mask,paid,center_:capture(current,q_,mask,paid,center_,mode)))
                        cost=base.ledger(n,pool,row['kept'],bool(bank),new,len(bank),
                             pm[pr['id'],layer,g,pool]+256*(n-pool) if pm else None)
                        direction,array,mask=concrete_sizes(pool)
                        archive=direction+array+mask
                        oldcost=len(bank)*direction+array+len(set(idx))*mask if bank else 0
                        change=oldcost-cost['old_read']+(archive-cost['snapshot_write'] if new else 0)
                        cost.update(snapshot_bytes=archive,old_read=oldcost,snapshot_write=archive if new else 0)
                        for key in ['raw_kv_total','packed_kv_total']:
                            if key in cost:cost[key]+=change
                        base.fallback_ledger(cost,row)
                        if fresh is not None:bank.append(fresh)
                        docs.append(dict(**{**row,'bank_idx':idx.tolist()},**cost,id=pr['id'],workload=pr['workload'],
                            layer=layer,group=g,offset=j,position=pos[j],n=n,pool=pool,mode=mode,bank_after=len(bank)))
            print(pr['id'],fn,flush=True)
        receipt=dict(source=sha(__file__),base=sha(Path(base.__file__)),manifest=sha(manifest),
            formats=sha(formats) if formats else None,numpy=np.__version__,rows=docs)
        out.write_bytes(gzip.compress((json.dumps(receipt,separators=(',',':'))+'\n').encode(),mtime=0))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('capture',type=Path);ap.add_argument('manifest',type=Path)
    ap.add_argument('out',type=Path);ap.add_argument('--formats',type=Path);ap.add_argument('--modes',nargs='+',default=['one','bank'])
    ap.add_argument('--prompt',nargs='*');a=ap.parse_args();run(a.capture,a.manifest,a.out,a.formats,a)
