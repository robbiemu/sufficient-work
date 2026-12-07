"""Exact BF16 value interning and one-write/one-read bucketed score reduction."""
import argparse,gzip,hashlib,json,math,struct
from pathlib import Path
import numpy as np
import kv_cert_intervals as ci
from cert_projection import align,decode,nrm,prod,add,ps,rootlo,sha,rounded_residual
H=6;D=128;LINE=128

def pack_dictionary(raw,tok):
    """16-byte construction slots with a 64-bit tag, an id and unused alignment bytes."""
    n=len(raw); capacity=1<<(2*n-1).bit_length()
    slots=np.zeros(capacity,dtype=np.dtype([('tag','<u8'),('index','<u4'),('padding','<u4')]))
    tags,where=slots['tag'],slots['index']
    refs=[];high_log=bytearray();low_logs=[];visits=collisions=compares=0
    for row in raw:
        bits=row.astype('<u2',copy=False).tobytes()
        tag=int.from_bytes(hashlib.sha256(bits).digest()[:8],'little')
        slot=tag&(capacity-1)
        while True:
            visits+=1;id1=int(where[slot])
            if not id1:
                assert len(refs)<65536
                idx=len(refs);refs.append(bits);tags[slot]=tag;where[slot]=idx+1;break
            if int(tags[slot])==tag:
                compares+=1
                if refs[id1-1]==bits:idx=id1-1;break
            collisions+=1;slot=(slot+1)&(capacity-1)
        bucket=idx>>8
        if bucket==len(low_logs):low_logs.append(bytearray())
        high_log.append(bucket);low_logs[bucket].append(idx&255)
    def padded(block):
        return bytes(block)+bytes(align(len(block))-len(block))
    # Append-only logs and exact prototypes are published into independently aligned arrays.
    counts=[len(log) for log in low_logs];nb=len(counts)
    directory_wire=padded(struct.pack('<4I',1,n,len(refs),nb)+np.r_[0,np.cumsum(counts)].astype('<u8').tobytes())
    high_wire=padded(high_log);low_wire=b''.join(padded(x) for x in low_logs);prototype_wire=b''.join(refs)
    # The query uses only these physical serialized fields.
    version,nn,unique,nb=struct.unpack_from('<4I',directory_wire)
    assert (version,nn,unique,nb)==(1,n,len(refs),len(low_logs))
    digits=np.frombuffer(directory_wire,dtype='<u8',offset=16,count=nb+1).astype('i8')
    stored_counts=np.diff(digits);assert digits[0]==0 and digits[-1]==n and stored_counts.tolist()==counts
    hi=np.frombuffer(high_wire,dtype='u1',count=n)
    low_stream=[];start=0
    for count in stored_counts:
        low_stream.append(np.frombuffer(low_wire,dtype='u1',count=int(count),offset=start))
        start+=align(int(count))
    assert start==len(low_wire)
    dictionary=np.frombuffer(prototype_wire,dtype='<u2').reshape(unique,D)
    directory=len(directory_wire);idread=len(high_wire)+len(low_wire);repbytes=len(prototype_wire)
    # Independent construction auditor in chronological order.
    ids=np.empty(n,dtype='u2');cursor=np.zeros(nb,dtype='i8')
    for i,b in enumerate(hi):
        ids[i]=256*int(b)+int(low_stream[int(b)][cursor[b]])
        cursor[b]+=1
    assert np.array_equal(cursor,stored_counts) and np.array_equal(dictionary[ids],raw)
    token_ids=np.stack([tok,ids],axis=1)
    unique_pairs=len(np.unique(token_ids,axis=0))
    token_n=len(np.unique(tok))
    build=dict(raw_v_input=256*n,dictionary_write=repbytes,id_write=idread,directory_write=directory,
        hash_capacity=capacity,hash_workspace_alloc=slots.nbytes,hash_slot_reads_logical=16*visits,
        hash_slot_writes_logical=16*len(refs),hash_slot_probes=visits,hash_collisions=collisions,
        raw_compare_read=256*compares,hashed_bytes=256*n,classes=len(refs),tokens=token_n,token_value_pairs=unique_pairs,
        dictionary_sha256=hashlib.sha256(prototype_wire).hexdigest(),ids_sha256=hashlib.sha256(high_wire+low_wire).hexdigest(),
        directory_sha256=hashlib.sha256(directory_wire).hexdigest(),token_determines_value=unique_pairs==token_n,value_determines_token=unique_pairs==len(refs),buckets=nb)
    return dictionary,hi,low_stream,build

class StripedSpool:
    def __init__(self,counts,dtype):
        self.dtype=np.dtype(dtype)
        lengths=[align(int(c)*H*self.dtype.itemsize) for c in counts]
        self.starts=np.r_[0,np.cumsum(lengths)]
        self.arena=bytearray(int(self.starts[-1]));self.buffers=[bytearray() for _ in counts]
        self.offsets=list(map(int,self.starts[:-1]));self.counts=counts
    def emit(self,b,records):
        buf=self.buffers[b];buf.extend(np.ascontiguousarray(records,dtype=self.dtype).tobytes())
        end=len(buf)//LINE*LINE
        if end:
            s=self.offsets[b];self.arena[s:s+end]=buf[:end];self.offsets[b]+=end;del buf[:end]
    def close(self):
        for b,buf in enumerate(self.buffers):
            if buf:
                s=self.offsets[b];self.arena[s:s+len(buf)]=buf;self.offsets[b]+=LINE;buf.clear()
            assert self.offsets[b]==self.starts[b+1]
    def get(self,b):
        return np.frombuffer(self.arena,dtype=self.dtype,count=self.counts[b]*H,offset=int(self.starts[b])).reshape(-1,H)

def seen(dom,enc,lo,hi):
    s=np.asarray(enc,dtype=float)
    dom[0][:]=np.minimum(dom[0],np.min(ci.down(lo-s),axis=1))
    dom[1][:]=np.maximum(dom[1],np.max(ci.up(hi-s),axis=1))
    dom[2][:]=np.maximum(dom[2],s.max(axis=1))

def approx_score(q,k,lo,hi):
    # This is an arbitrary point checked separately against the interval.
    return np.einsum('hd,nd->hn',q,k,optimize=False)/math.sqrt(D)

def round_score(s,mode):
    if mode=='f64':return s.copy()
    return np.clip(np.rint(s*64),-32768,32767).astype('<i2')

def actual(s,mode):
    return s.astype(float)/64 if mode=='i16' else s

def positive_parts(scores,shift):
    lo,hi=ci.exp_bounds(ci.down(scores-shift[:,None]),ci.up(scores-shift[:,None]))
    return lo,hi

def quotient(parts, words, shift, st):
    # Bound all live score and floating prototype temporaries independently of the bucket row count.
    scores_by_class,local_ids,encoding=parts
    h=len(scores_by_class);u=len(words);center=np.zeros((h,u))
    d_lo=np.zeros(h);d_hi=np.zeros(h);width=np.zeros(h)
    for left in range(0,len(local_ids),128):
        stop=min(left+128,len(local_ids))
        ss=actual(scores_by_class[:,left:stop],encoding)
        wl,wh=positive_parts(ss,shift); ids=local_ids[left:stop]
        for head in range(h):
            center[head]+=np.bincount(ids,weights=wl[head],minlength=u)
        d_lo=np.maximum(0.,ci.down(d_lo+ci.positive_sum_bounds(wl)[0]))
        d_hi=add(d_hi,ps(wh));width=add(width,ps(np.maximum(0.,ci.up(wh-wl))))
    nmax=len(local_ids)
    # This covers the positive per-class reductions and their block merges.
    extra=ci._slack(2*nmax+4)
    u_lo=np.maximum(0.,ci.down(center*(1-extra)));u_hi=ci.up(center*(1+extra))
    lower=np.zeros(h);nom=np.zeros((h,D));vmax=0.
    for left in range(0,u,16):
        stop=left+16;v=decode(words[left:stop])
        v_lo,v_hi=ci.norm_bounds(v);vmax=max(vmax,float(v_hi.max()))
        energy=np.maximum(0.,ci.down(v_lo*v_lo))
        lower=np.maximum(0.,ci.down(lower+ci.positive_sum_bounds(np.maximum(0.,ci.down(u_lo[:,left:stop]*energy[None])))[0]))
        nom+=center[:,left:stop]@v
    bucket_error=prod(vmax,add(width,ps(np.maximum(0.,ci.up(u_hi-u_lo)))))
    numeric=add(prod(prod(ci._slack(2*u+10),ps(u_hi)),vmax),prod(2.**-620,max(1.,vmax)))
    st['num']+=nom;st['z']+=center.sum(1)
    st['zl']=np.maximum(0.,ci.down(st['zl']+d_lo));st['zh']=add(st['zh'],d_hi)
    st['qlo']=np.maximum(0.,ci.down(st['qlo']+lower))
    st['err']=add(st['err'],add(bucket_error,numeric));st['mag']=add(st['mag'],prod(ps(u_hi),vmax))

def run_query(q,kw,vw,pool,ws,ids,loids,build,packed,modes):
    n=len(kw);kt=decode(kw[pool:]);ref=np.einsum("hd,d->h",q,kt[0],optimize=False)[:,None]/math.sqrt(D)
    l,h=ci.scores(q,kt);tail=approx_score(q,kt,l,h)-ref;tl,th=ci.down(l-ref),ci.up(h-ref);del kt
    counts=[len(x) for x in loids];nb=len(counts)
    sp={m:StripedSpool(counts, '<f8' if m=='f64' else '<i2') for m in modes}
    dom={m:[np.full(H,np.inf),np.full(H,-np.inf),np.full(H,-np.inf)] for m in modes}
    for start in range(0,pool,128):
        # This continuous K tile is loaded exactly once whichever scored arm is run.
        k=decode(kw[start:start+128]);u,v=ci.scores(q,k);point=approx_score(q,k,u,v)-ref
        u,v=ci.down(u-ref),ci.up(v-ref)
        hi=ids[start:start+len(k)]
        for m in modes:
            enc=round_score(point,m);seen(dom[m],actual(enc,m),u,v)
            for b in np.unique(hi):
                sp[m].emit(int(b),enc[:,hi==b].T)
    for m in modes:sp[m].close();seen(dom[m],tail,tl,th)
    result={}
    for mode in modes:
        lower,upper,shift=dom[mode]
        st=dict(num=np.zeros((H,D)),z=np.zeros(H),zl=np.zeros(H),zh=np.zeros(H),qlo=np.zeros(H),err=np.zeros(H),mag=np.zeros(H))
        # The local exact tail is intentionally not represented by a dictionary.
        quotient((tail,np.arange(n-pool),"f64"),vw[pool:],shift,st)
        for bucket,local in enumerate(loids):
            tile=ws[bucket*256:(bucket+1)*256];enc=sp[mode].get(bucket)
            quotient((enc.T,local,mode),tile,shift,st)
        x=st['num']/st['z'][:,None]
        scale=np.maximum(0.,ci.down(rootlo(st['qlo'])*rootlo(st['zl'])))
        ze=np.maximum(ci.up(st['z']-st['zl']),ci.up(st['zh']-st['z']))
        # This includes binary64 unsigned and signed cross-bucket reductions and emitted quotient.
        mag=add(st['err'],add(prod(ci._slack(nb+4),st['mag']),prod(2.**-620,max(1.,float(nrm(x).max())))))
        nev=add(mag,add(prod(ze,nrm(x)),rounded_residual(st['num'],st['z'],x)))
        num_bound=ci.up(nev/scale)
        half=ci.up(ci.up(upper-lower)*.5)
        eplus=ci.exp_bounds(half,half)[1];emin=ci.exp_bounds(-half,-half)[0]
        # p=true, ptilde=softmax(staged score); ||ptilde-p||_{1/p} <= sinh(span/2).
        pressure=add(ci.up(.5*ci.up(eplus-emin)),prod(eplus,num_bound))
        passed=bool(np.all(np.isfinite(pressure)&(pressure<=ci.down(.05))))
        if not passed and mode=='f64':
            raise ArithmeticError('full binary64 replay requires a dense exact-shift retry on this input')
        fallback=not passed
        if fallback:
            # Independent full-pass fallback for an overflowing or inaccurate fixed grid.
            # The two arms share logic but each standalone charged strategy funds every pass it needs.
            x=full64.copy();pressure=np.asarray(result['f64']['pressure'])
        elif mode=='f64':
            full64=x.copy()
        k=decode(kw);val=decode(vw)
        rw=q@k.T/math.sqrt(D);rw=np.exp(rw-rw.max(1)[:,None]);den=rw.sum(1)
        err=np.linalg.norm(x-rw@val/den[:,None],axis=1)/np.sqrt(rw@np.einsum('nd,nd->n',val,val)/den)
        assert np.all(err<=pressure+1.e-11)
        sc=2*len(sp[mode].arena)
        value=build['dictionary_write']+256*(n-pool)
        meta=build['id_write']+build['directory_write']
        extra=result['f64']['packed_kv_total'] if fallback else 0
        extra_raw=result['f64']['raw_kv_total'] if fallback else 0
        result[mode]=dict(n=n,pool=pool,key=packed,exact_values=value,ids_directory=meta,spool_write_read=sc,fallback=fallback,fallback_extra=extra,
            packed_kv_total=packed+value+meta+sc+extra,raw_kv_total=256*n+value+meta+sc+extra_raw,
            max_logit_interval_span=float(np.max(upper-lower)),pressure=pressure.tolist(),observed=err.tolist(),
            local_score_buffer_bytes=128*len(counts),max_class_accum_bytes=256*H*8,score_stored_bytes=sp[mode].dtype.itemsize)
    return result

def main():
    ap=argparse.ArgumentParser()
    for n in ['capture','manifest','formats','out']:ap.add_argument(n,type=Path)
    ap.add_argument('--prompt',nargs='*');args=ap.parse_args()
    m=json.loads(args.manifest.read_bytes()); fmt=json.load(gzip.open(args.formats,'rt'))
    arena={(r['prompt'],r['layer'],r['group'],r['pool']):r['layouts']['deflate']['packed'] for r in fmt['layouts']}
    rows=[];st=[]
    for pr in m['prompts']:
        if args.prompt and pr['id'] not in args.prompt:continue
        pos=pr['query_positions'];pool=max(0,(pos[0]+1-64)//128)*128;ids=np.load(args.capture/pr['id']/'token_ids.npy',allow_pickle=False)
        assert hashlib.sha256(ids.astype('<u4').tobytes()).hexdigest()==pr['token_ids_sha256_le_u32']
        path=args.capture/pr['id']/'layer_00.npz';assert sha(path)==pr['layer_file_sha256']['layer_00.npz']
        with np.load(path) as n:kk,qq,vv=n['k'],n['q'],n['v']
        for g in range(2):
            ws,high,low,bd=pack_dictionary(vv[:pool,g],ids[:pool]);st.append(dict(prompt=pr['id'],group=g,pool=pool,**bd))
            for j in m['primary_offsets']:
                if j>=len(pos):continue
                n=pos[j]+1;pk=arena[pr['id'],0,g,pool]+256*(n-pool)
                part=run_query(decode(qq[j,g*6:g*6+6]),kk[:n,g],vv[:n,g],pool,ws,high,low,bd,pk,('f64','i16'))
                rows.append(dict(prompt=pr['id'],workload=pr['workload'],layer=0,group=g,offset=j,**part))
        print(pr['id'],flush=True)
        doc=dict(source=sha(Path(__file__)),helper=sha(Path(ci.__file__)),manifest=sha(args.manifest),formats=sha(args.formats),numpy=np.__version__,construction=st,rows=rows)
        args.out.write_bytes(gzip.compress((json.dumps(doc,separators=(',',':'))+'\n').encode(),mtime=0))
if __name__=='__main__':main()
