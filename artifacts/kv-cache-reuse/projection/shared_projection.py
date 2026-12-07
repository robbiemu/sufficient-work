"""Group-shared temporal feature. Freeze the first actual paid call as the only snapshot."""
import argparse,gzip,json
from pathlib import Path
import numpy as np
import cert_projection as base
import compact_projection as compact
from cert_projection import B,D,H,align,decode,sha,words

def reduce_features(f,count):
    members=H//count
    a=f.reshape(count,members,*f.shape[1:]).astype('i4')
    return ((a.sum(1)+members//2)//members).astype('u1')

def old_features(snap,grouped):
    count=len(snap['point']); rep=H//count
    mask=np.unpackbits(snap['mask'],bitorder='little').reshape(-1,B)
    codes=grouped*mask[None]
    pp=np.ldexp(snap['point'].astype(float),snap['exp'][:,:,:,None]).reshape(*codes.shape[:2],D)
    return dict(q=snap['q'],code=np.repeat(codes,rep,axis=0),point=np.repeat(words(pp),rep,axis=0),
                gamma=np.repeat(snap['gamma'],rep,axis=0))

def run(cap,man,out,formats,opts):
    m=json.loads(man.read_bytes()); docs=[]; pm={}
    if formats:
        with gzip.open(formats,'rt') as f:fmt=json.load(f)
        for r in fmt['layouts']:pm[r['prompt'],r['layer'],r['group'],r['pool']]=r['layouts']['deflate']['packed']
    for pr in m['prompts']:
        if opts.prompt and pr['id'] not in opts.prompt:continue
        for fn,digest in pr['layer_file_sha256'].items():
            path=cap/pr['id']/fn;assert sha(path)==digest
            with np.load(path,allow_pickle=False) as z:
                assert z['query_positions'].tolist()==pr['query_positions'];qq,kk,vv=z['q'],z['k'],z['v']
            pos=pr['query_positions'];os=[i for i in m['primary_offsets'] if i<len(pos)];layer=int(fn[6:8])
            for g in range(2):
                q=decode(qq[:,g*H:g*H+H]);k=decode(kk[:,g]);v=decode(vv[:,g]);pool=(pos[0]+1-64)//B*B;p=pool//B
                st,vc=base.seal(v[:pool]);kint=compact.integer_tiles(k[:pool].reshape(p,B,D),(1,2))
                for cnt in opts.features:
                    snap=None
                    for t,j in enumerate(os):
                        n=pos[j]+1;new=t==0 and len(os)>1
                        # Old integer feature regenerated from paid key scan at every query.
                        code=(reduce_features(compact.feature(q[j] if new else snap['q'],kint),cnt)
                              if new or snap is not None else None)
                        before=[] if snap is None else [old_features(snap,code)]
                        row,nxt=base.execute(q[j],k[:n],v[:n],pool,st,vc,before,new,
                            capture_hook=lambda qa,unused,mask,paid,center:compact.capture(code,qa,mask,paid,center,'shared'))
                        price=base.ledger(n,pool,row['kept'],bool(before),new,len(before),
                            pm[pr['id'],layer,g,pool]+256*(n-pool) if pm else None)
                        direction,content,mask=compact.concrete_sizes(pool)
                        archive=direction+cnt*(content//H)+mask
                        read=archive if before else 0;write=archive if new else 0
                        pending=2*cnt*align(pool) if new else 0
                        change=(read-price['old_read'])+(write-price['snapshot_write'])+(pending-price['pending_feature_read_write'])
                        price.update(snapshot_bytes=archive,old_read=read,snapshot_write=write,pending_feature_read_write=pending)
                        for kkey in ['raw_kv_total','packed_kv_total']:
                            if kkey in price:price[kkey]+=change
                        base.fallback_ledger(price,row)
                        if nxt is not None:snap=nxt
                        docs.append(dict(**row,**price,id=pr['id'],workload=pr['workload'],group=g,layer=layer,offset=j,
                            position=pos[j],n=n,pool=pool,mode=f'shared{cnt}',bank_after=int(snap is not None)))
            print(pr['id'],fn,flush=True)
        rec=dict(source=sha(__file__),compact=sha(compact.__file__),base=sha(base.__file__),numpy=np.__version__,
                manifest=sha(man),formats=sha(formats) if formats else None,rows=docs)
        out.write_bytes(gzip.compress((json.dumps(rec,separators=(',',':'))+'\n').encode(),mtime=0))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('capture',type=Path);ap.add_argument('manifest',type=Path)
    ap.add_argument('out',type=Path);ap.add_argument('--formats',type=Path);ap.add_argument('--features',nargs='+',type=int,choices=[1,2,3,6],default=[1,2])
    ap.add_argument('--prompt',nargs='*');a=ap.parse_args();run(a.capture,a.manifest,a.out,a.formats,a)
