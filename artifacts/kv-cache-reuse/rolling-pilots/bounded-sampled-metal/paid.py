import argparse
from collections import OrderedDict
from fractions import Fraction
import gc
import inspect
import tracemalloc
from types import SimpleNamespace
from common import *
from device import Metal,Fused,timing

LINE=128
SLOTS=4*1024*1024//LINE
BLOCK=256

class LineCache:
    def __init__(self):
        self.cache=OrderedDict()
        self.requests=self.misses=self.peak=self.unique=0

    def fetch(self,stream,i):
        self.requests+=1
        key=(stream.label,i)
        val=self.cache.get(key)
        if val is not None:
            self.cache.move_to_end(key)
            return val
        val=bytes(stream.source[i*LINE:(i+1)*LINE])
        assert len(val)==LINE
        self.misses+=1
        mask=1<<(i%8)
        if not stream.seen[i//8]&mask:
            self.unique+=1
            stream.seen[i//8]|=mask
        if len(self.cache)==SLOTS:
            self.cache.popitem(last=False)
        self.cache[key]=val
        self.peak=max(self.peak,len(self.cache))
        return val

class Stream:
    def __init__(self,source,cache,label):
        assert len(source)%LINE==0
        self.source=memoryview(source).toreadonly()
        self.seen=bytearray((len(source)//LINE+7)//8)
        self.cache,self.label=cache,label
    def __len__(self):
        return len(self.source)
    def __getitem__(self,sl):
        assert isinstance(sl,slice) and sl.step is None
        a,b=int(sl.start),int(sl.stop)
        assert 0<=a<=b<=len(self.source)
        if a==b:
            return b""
        first=a//LINE
        lines=[self.cache.fetch(self,i) for i in range(first,(b-1)//LINE+1)]
        return b"".join(lines)[a-first*LINE:b-first*LINE]

def device_issuer(s):
    source=inspect.getsource(s.paid_query)
    old="x = emitted(head, j, ticks, nominal, v, hot)"
    new="x = resident_emit(head, j, nominal, hits, hot, nominal_tail, m)"
    assert source.count(old)==1
    env={**s.paid_query.__globals__}
    exec(compile(source.replace(old,new),str(HERE/"paid.py")+"[device issuer]","exec"),env)
    return env

def candidate(w,s,env,gpu,q,k_tail,v,seed):
    details={"submissions":0,"device_us":0.,"explicit_staging_B":0,"summed_logical_V_B":0,
             "peak_rows_in_dispatch":0,"partials_write_read_B":0}
    def emit(h,level,nominal,hits,hot,tail,m):
        tail_count=tail.shape[1]
        ids=np.concatenate((np.arange(m,m+tail_count,dtype="<u4"),hits.astype("<u4")))
        coeff=np.concatenate((tail[h],np.where(hot,nominal,s.p.GRID[level])))[:,None]
        parts=min(64,(len(ids)+31)//32)*129*8
        words,us=gpu.emit_split(ids,gpu.split(coeff))
        details["submissions"]+=1
        details["device_us"]+=us
        details["explicit_staging_B"]+=len(ids)*12+512+32
        details["summed_logical_V_B"]+=len(ids)*256
        details["peak_rows_in_dispatch"]=max(len(ids),details["peak_rows_in_dispatch"])
        details["partials_write_read_B"]+=2*parts
        return words[0]
    env["resident_emit"]=emit
    fc=LineCache()
    streams={name:Stream(getattr(w,name),fc,i) for i,name in enumerate(("base","fine","rank"))}
    state=SimpleNamespace(**streams, offsets=tuple(w.offsets),pool=w.pool,vmax=w.vmax,producer=w.producer)
    s.gate.poisson_out.cache_clear()
    res,work=env["paid_query"](state,q,k_tail,v,s.TapeOracle(w.pool,seed))
    assert details["submissions"]==sum(x+1 for x in res["stops"])
    price=res["bill"]
    overhead=price["directory_B"]+price["K_tail_B"]
    assert fc.unique*LINE+overhead==price["paid_K_B"]
    details.update(physical_line_cache_payload_capacity_B=SLOTS*LINE,
                   occupied_line_payload_B=fc.peak*LINE,
                   measured_miss_K_B=fc.misses*LINE+overhead,
                   no_retention_K_request_B=fc.requests*LINE+overhead,
                   distinct_K_B=price["paid_K_B"],distinct_V_B=price["V_B"],
                   norm_read_B=price["norm_read_B"],host_gate_cache_current_size=s.gate.poisson_out.cache_info().currsize,
                   source_seen_diagnostic_B=sum(len(x.seen) for x in streams.values()),
                   score_cert_and_event_arrays_B=price["score_cert_and_event_arrays_B"],
                   sampled_V_rows=price["V_union_rows"],dense_source_V_seen_by_host_guard_B=price["V_B"])
    bounds=[max(z["ratio_upper"] for z in h[-1]["endpoints"]) for h in res["head_checks"]]
    return work[5],details,res["stops"],res["transcript"],bounds

def dense_guard(q,k,v,out,s,block=BLOCK):
    # Compute moments of exact, unshifted exp(q.k/sqrt(128)) in bounded row blocks.
    # This fixed assay has finite exponentials and positive lower mass and energy.
    iv=s.iv; gate=s.gate
    dlo=np.zeros(4); dhi=np.zeros(4); qlo=np.zeros(4)
    nlo=np.zeros((4,128)); nhi=nlo.copy()
    for start in range(0,len(k),block):
        keys=s.p.prior.decode(k[start:start+block])
        vals=s.p.prior.decode(v[start:start+block])
        wl,wh=iv.exp_bounds(*iv.scores(q,keys))
        assert np.all(np.isfinite(wh))
        dlo=np.maximum(0.,iv.down(dlo+iv.positive_sum_bounds(wl,axis=1)[0]))
        dhi=iv.up(dhi+iv.positive_sum_bounds(wh,axis=1)[1])
        energy=np.maximum(0.,iv.down(iv.norm_bounds(vals)[0]**2))
        qlo=np.maximum(0.,iv.down(qlo+iv.positive_sum_bounds(np.maximum(0.,iv.down(wl*energy)),axis=1)[0]))
        for h in range(4):
            a,b=gate.vector_sum(wl[h],wh[h],vals,vals)
            nlo[h],nhi[h]=iv.down(nlo[h]+a),iv.up(nhi[h]+b)
    assert np.all(dlo>0) and np.all(qlo>0)
    x=out.astype("f8")
    reslo=iv.down(nlo-iv.up(x*np.where(x>=0,dhi[:,None],dlo[:,None])))
    reshi=iv.up(nhi-iv.down(x*np.where(x>=0,dlo[:,None],dhi[:,None])))
    upper=iv.norm_bounds(np.maximum(np.abs(reslo),np.abs(reshi)))[1]
    for h in range(4):
        assert Fraction(float(upper[h]))**2 <= Fraction(float(dlo[h]))*Fraction(float(qlo[h]))/400
    return [gate.upper_ratio(a,b,c) for a,b,c in zip(upper,dlo,qlo)]

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--rounds",type=int,default=4)
    ap.add_argument("--profile",action="store_true")
    args=ap.parse_args()
    p,s=setup()
    env=device_issuer(s)
    pos,qwords,k,v=load_raw(p)
    gpu=Metal(int(pos[383])+1)
    controls=json.loads((HERE/"controls.json").read_text())
    w=p.Writer(p.load_producer(PACKET/"row_reader.py"))
    rows=[]
    for i in range(2):
        off,m,n,seed=case(p,pos,i)
        q=p.prior.decode(qwords[i])
        if i==0:
            w.advance(k,v,m)
            gpu.append(v[:n-1])
        (pub,seal_us)=timing(lambda:w.advance(k,v,m)) if w.pool!=m else (None,0.)
        (_,append_us)=timing(lambda:gpu.append(v[n-1:n]))
        fused=Fused(qwords[i],k[:n],v[:n])
        fused.run()
        ref=controls[i]
        with np.load(HERE/f"control-{off}.npz") as ctl:
            expected=ctl["cpu"].copy()
        rec={"offset":off,"n":n,"seal_publication_us":seal_us,"one_BF16_value_append_us":append_us,
             "seal_publication":pub,"candidate_persistent_streams_B":len(w.base)+len(w.fine)+len(w.rank)+p.ceil_line(len(w.offsets)*8),
             "raw_V_visible_B":n*256,"raw_K_tail_visible_B":(n-m)*256,
             "dense_guard_host_block_rows":BLOCK,"timed":[]}
        if args.profile:
            gc.collect(); tracemalloc.start(); tracemalloc.reset_peak()
            out,metrics,stops,transcript,bounds=candidate(w,s,env,gpu,q,k[m:n].copy(),v[:n],seed)
            live,peak=tracemalloc.get_traced_memory()
            tracemalloc.stop()
            assert np.array_equal(out.view("u4"),expected.view("u4")) and transcript==ref["transcript"]
            gc.collect(); tracemalloc.start(); tracemalloc.reset_peak()
            dense=fused.run(); b=dense_guard(q,k[:n],v[:n],dense,s)
            dense_live,dense_peak=tracemalloc.get_traced_memory()
            tracemalloc.stop()
            rec["tracemalloc"]={"candidate_peak_B":peak,"candidate_live_B_after_return":live,
                                "complete_peak_B":dense_peak,"complete_live_B_after_return":dense_live,
                                "candidate_exact_line_cache_payload_B":metrics["occupied_line_payload_B"]}
        else:
            for trial in range(args.rounds):
                order=("sampled","complete") if trial%2==0 else ("complete","sampled")
                obs={"trial":trial,"order":order}
                for name in order:
                    if name=="sampled":
                        ((out,metrics,stops,transcript,bounds),us)=timing(lambda:candidate(w,s,env,gpu,q,k[m:n].copy(),v[:n],seed))
                        assert stops==ref["stop"] and transcript==ref["transcript"]
                        assert np.array_equal(out.view("u4"),expected.view("u4"))
                        assert np.all(np.asarray(bounds)<=.05)
                        obs[name]={"wall_us":us,"matches_cpu_words":512,"word_sha256":p.prior.sha(out.tobytes()),
                                   "stops":stops,"transcript":transcript,"bounds":bounds,"metrics":metrics}
                    else:
                        t=time.perf_counter_ns()
                        dense,native_us=timing(fused.run)
                        bounds=dense_guard(q,k[:n],v[:n],dense,s)
                        us=(time.perf_counter_ns()-t)*.001
                        obs[name]={"wall_us":us,"native_us":native_us,"bounds":bounds,
                            "word_sha256":p.prior.sha(dense.tobytes()),"total_source_KV_each_of_GPU_and_CPU_B":n*512}
                rec["timed"].append(obs)
                print(off,trial,"paid_ms",*[round(obs[name]["wall_us"]*.001,2) for name in ("sampled","complete")],flush=True)
                save(HERE/"paid-partial.json",rows+[rec])
        rows.append(rec)
        save(HERE/("profile.json" if args.profile else "paid.json"),rows)

if __name__=="__main__":
    main()
