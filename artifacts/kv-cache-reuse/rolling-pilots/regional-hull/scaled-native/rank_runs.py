"""Append-only sorted native anchor runs, merged on demand to purchase the weighted reader's core."""
import argparse
import heapq
import json
import math
from pathlib import Path
import struct
import sys
import numpy as np
from scaled_audit import ranked,solve,update_floor
from screen import native,rotate,sha


ROW=np.dtype([('score','<f8'),('id','<u8')])
assert ROW.itemsize==16
LINE=128
W=128


def merge(left,right):
    a,b=np.frombuffer(left,dtype=ROW),np.frombuffer(right,dtype=ROW)
    x,y=a['score'].tolist(),b['score'].tolist()
    n,m=len(x),len(y)
    indices=np.empty(n+m,dtype=np.int64)
    i=j=t=0
    while i<n and j<m:
        # The left child contains strictly earlier addresses, so equality
        # in an individual score stream preserves the global row-ID tiebreak.
        if x[i]>=y[j]:indices[t]=i;i+=1
        else:indices[t]=n+j;j+=1
        t+=1
    if i<n:indices[t:]=np.arange(i,n)
    else:indices[t:]=np.arange(n+j,n+m)
    return np.concatenate((a,b))[indices].tobytes()


class RankRuns:
    def __init__(self,templates):
        self.template=np.concatenate(templates)
        assert self.template.shape==(8,128)
        self.data={}
        self.meta={}
        self.size=0
        self.written=0
        self.header=b''

    def put(self,start,size,arr,weights):
        spec=(start,size)
        assert spec not in self.meta and weights.shape==(8,) and np.isfinite(weights).all()
        meta=struct.pack('<8sQQ',b'RUNS0001',start,size)+weights.astype('<f8').tobytes()
        self.meta[spec]=meta.ljust(LINE,b'\0')
        self.data[spec]=arr
        for x in arr:assert len(x)==16*size
        self.written+=LINE+sum(map(len,arr))

    def logs(self,tag):
        raw=self.meta[tag]
        magic,a,n=struct.unpack_from('<8sQQ',raw)
        assert magic==b'RUNS0001' and tag==(a,n)
        return np.frombuffer(raw,dtype='<f8',count=8,offset=24)

    def append(self,words,m):
        prev=self.size;prior=self.written;reads=0
        assert m>prev and m%W==prev%W==0
        for pos in range(prev,m,W):
            s=self.template@native(words[pos:pos+W]).T
            assert np.isfinite(s).all()
            mx=s.max(1);logs=mx+np.log(np.exp(s-mx[:,None]).sum(1))
            arr=[]
            for scores in s:
                ix=np.argsort(-scores,kind='stable')
                rec=np.empty(W,dtype=ROW);rec['id']=pos+ix;rec['score']=scores[ix]
                arr.append(rec.tobytes())
            self.put(pos,W,arr,logs)
            start=pos;sz=W
            while (start//sz)&1:
                l=(start-sz,sz);r=(start,sz)
                logs=np.logaddexp(self.logs(l),self.logs(r))
                rows=[merge(x,y) for x,y in zip(self.data[l],self.data[r],strict=True)]
                reads+=2*LINE+sum(map(len,self.data[l]))+sum(map(len,self.data[r]))
                start-=sz;sz*=2
                self.put(start,sz,rows,logs)
        self.size=m
        self.header=struct.pack('<8sQQ',b'RDIR0001',m,W).ljust(LINE,b'\0')
        live=list(self.roots())
        return dict(pool=m,new_K_input_B=(m-prev)*256,immutable_merge_input_B=reads,
                    new_records_write_B=self.written-prior,active_records_B=m*8*16+LINE*len(live),
                    all_immutable_records_B=self.written,rank_directory_write_B=LINE,
                    fixed_template_B=8*128*8)

    def roots(self):
        start=0
        for k in range(self.size.bit_length()-1,6,-1):
            w=1<<k
            if start+w<=self.size:
                yield start,w
                start+=w
        assert start==self.size

    def read(self,phase):
        magic,m,w=struct.unpack_from('<8sQQ',self.header)
        assert magic==b'RDIR0001' and m==self.size and w==W
        k=min(m,max(4096,32*(1<<((m.bit_length()-1)//2))))
        roots=list(self.roots());vectors=[self.logs(r) for r in roots]
        logZ=np.logaddexp.reduce(vectors,axis=0)
        lines={};heap=[];kept=set()
        def buy(col,root,offset):
            if offset>=root[1]:return
            line,slot=divmod(offset,LINE//16)
            key=(col,root,line)
            if key not in lines:
                z=self.data[root][col][LINE*line:LINE*(line+1)]
                assert len(z)==LINE
                lines[key]=np.frombuffer(z,dtype=ROW)
            rec=lines[key][slot]
            heapq.heappush(heap,(-(float(rec['score'])-logZ[col]),int(rec['id']),col,root,offset))
        for col in range(4*phase,4*phase+4):
            for root in roots:buy(col,root,0)
        pops=0
        while len(kept)<k:
            _,i,col,root,pos=heapq.heappop(heap)
            kept.add(i);pops+=1
            if len(kept)<k:buy(col,root,pos+1)
        assert pops<=4*k and m<=2**32
        wire=np.asarray(sorted(kept),dtype='<u4').tobytes()
        cost=LINE*(1+len(roots)+len(lines))
        return wire,dict(pops=pops,requested_rows=k,runs=len(roots),stream_lines=len(lines),
                         rank_reads_B=cost,rank_list_staging_write_B=len(wire),rank_list_staging_read_B=len(wire))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for f in ('repo','raw','cfg','hull','growth','out','reference'):ap.add_argument(f,type=Path)
    a=ap.parse_args();assert __debug__
    sys.path[:0]=[str(a.hull),str(a.growth)]
    import paired_hull as h,exact_growth as xg
    pack=h.configure(a.repo,a.cfg);h.cells.CAL=h.ph.CAL=tuple(t for t in h.ph.CAL if t.startswith('ruler-'))
    led=json.loads((pack/'bound-slack/ladder/ladder-pg19-v2.json').read_bytes())
    base=json.loads(a.reference.read_bytes())
    cfg=json.loads(a.cfg.read_bytes());freq=(np.float32(1.)/np.float32(cfg['rope_theta'])**(np.arange(0,128,2,dtype='f4')/128)).astype('f8')
    train=[]
    for name in h.ph.CAL:
        with np.load(a.raw/name/'layer_17.npz',allow_pickle=False) as f:train.append((native(f['q'][:,:4]),f['query_positions']))
    results=[]
    for case in led['cases']:
        nominal=case['nominal'];phases=(nominal-448,nominal-65)
        h.cells.PHASES['target']=phases
        geom=h.learn(a.raw,phases,h.ph.CAL);fb,fw=h.ph.train(a.raw,'external-target',256)
        writer=h.Writer(geom,h.ph.Records(fb,fw),phases)
        templates=[np.concatenate([rotate(t,(ph-p)[:,None,None],freq) for t,p in train]).mean(0)/math.sqrt(128) for ph in phases]
        store=RankRuns(templates)
        archive=a.raw/f'pg19-{nominal}'/'layer_17.npz'
        assert sha(archive)==case['archive_sha256'] and sha(a.cfg)==json.loads(archive.with_name('manifest.json').read_bytes())['checkpoint_sha256']['config.json']
        with np.load(archive,allow_pickle=False) as f:
            k=f['k'][:,0];v=f['v'][:,0];q=native(f['q'][[0,383],:4])
        record=b'';run=dict(nominal=nominal,archive_sha256=case['archive_sha256'],rows=[],publication=[])
        results.append(run)
        for phase,row in enumerate(case['rows']):
            m,n,off=row['pool'],row['visible'],row['offset']
            for seal in (r['pool'] for r in case['publication']):
                if store.size<seal<=m:
                    printrec=store.append(k,seal)
                    run['publication'].append(printrec)
                    record=update_floor(h,record,k,v,writer.raw_m,seal)
                    writer.write(k,seal,v)
            wire,bill=store.read(phase)
            # Rank verification is a separate raw-K rescan. The reader
            # consumes only the sorted wire physically bought by store.read().
            observer=ranked(k,m,[templates[phase]])[0]
            assert wire==observer
            seed=3245863+nominal+off
            out,r=solve(h,xg,writer,wire,phase,q[phase],k,v,m,n,seed,8.,
                        32*(1<<((m.bit_length()-1)//2)),record)
            old=next(r for c in base['results'] if c['nominal']==nominal for r in c['rows'] if r['offset']==off)
            keys=('paid_K_B','paid_V_B','actual_word_sha256','audit_row_sha256','hit_sha256','output_bound','fallback','fine_rows','audit_stages')
            assert all(r[f]==old[f] for f in keys)
            # solve bills the read of the temporary wire. The temporary write
            # and the input run lines are additional published-path charges.
            extra=bill['rank_reads_B']+bill['rank_list_staging_write_B']
            new=dict(offset=off,pool=m,visible=n,rank=bill,rank_list_sha256=h.p.prior.sha(wire),
                     same_purchases_guards_words=True,actual_word_sha256=r['actual_word_sha256'],
                     paid_K_B=r['paid_K_B']+extra,paid_V_B=r['paid_V_B'],norm_B=128,
                     snapshot_joint_KV_B=old['paid_K_B']+old['paid_V_B'],
                     matched_split_joint_KV_B=old['matched_split_K_B']+old['matched_split_V_B'])
            run['rows'].append(new)
            print(nominal,off,bill['pops'],bill['rank_reads_B'],new['paid_K_B']+new['paid_V_B'],flush=True)
            a.out.write_text(json.dumps(dict(source_sha256=sha(Path(__file__)),reference_sha256=sha(a.reference),results=results),indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
