"""Chronological matched writer + query calls; only the writer owns a streaming raw fixture descriptor."""
import argparse
import json
import os
import struct
import sys
import time
import tracemalloc
from types import SimpleNamespace
from pathlib import Path

from packed import ARMS,OFFSETS,STATE,HERE,H,D,np,ci,fmt,sv,audit,Writer,dump
from bench import SharedGPU,run,Snapshot,T,zlib

class RawRows:
    def __init__(self,path):
        self.fd=os.open(path,os.O_RDONLY)
    def __getitem__(self,index):
        if isinstance(index,slice):
            lo,hi=index.start,index.stop
            assert index.step is None
        else:
            lo,hi=index,index+1
        b=os.pread(self.fd,(hi-lo)*D*2,lo*D*2)
        assert len(b)==(hi-lo)*D*2
        a=np.frombuffer(b,dtype="<u2").reshape(-1,D)
        return a if isinstance(index,slice) else a[0]

def live(w,n,q):
    s=Snapshot.__new__(Snapshot)
    s.arm,s.mixed=w.arm,w.arm!="complete"
    s.p,s.pool,s.n=w.count,w.count*D,n
    s.q=q
    start=s.pool%256
    end=start+n-s.pool
    # All three scheduled suffixes fit contiguous ring spans; no tail gather.
    assert end<=256
    s.tk,s.tv=w.ring_k[start:end],w.ring_v[start:end]
    s.vdir,s.kdir=w.vdir,w.kdir
    s.key=SimpleNamespace(metadata=lambda:w.kdir,stream=w.key.stream,tail=w.key.tail)
    if s.mixed:
        v=sv.SplitValues(.049,compress=True)
        v._entries=memoryview(w.vdir)[32:32+16*(s.p+1)]
        v._prefix,v._suffix=w.prefix,w.suffix
        v._metadata=memoryview(w.metadata)[:s.p*784]
    else:
        v=audit.ActualComplete.__new__(audit.ActualComplete)
        v.keys,v.tailk,v.tailv,v.pool,v.dir=s.key,s.tk,s.tv,s.pool,w.vdir
        v.vdir,v.payload=len(w.vdir),w.prefix
    s.v=v
    s.physical_B=(len(w.kdir)+len(w.key.stream)+len(w.vdir)+len(w.prefix)+len(w.suffix)+
                 len(w.metadata)+s.tk.nbytes+s.tv.nbytes)
    return s

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--reps",type=int,default=24)
    ap.add_argument("--output",type=Path,default=HERE/"integrated.json")
    ap.add_argument("--scratch-only",action="store_true")
    args=ap.parse_args()
    raw_k,raw_v=RawRows(STATE/"input-k.u16"),RawRows(STATE/"input-v.u16")
    queries=np.load(STATE/"queries.npy",mmap_mode="r")
    positions=np.load(STATE/"positions.npy",mmap_mode="r")
    gpu=SharedGPU()
    ci._exp_tables()
    records=[]
    outputs={}
    def save():
        dump(args.output,dict(device=gpu.name,numpy=np.__version__,zlib=zlib.ZLIB_RUNTIME_VERSION,
             slots=8,d=128,group_heads=4,workgroup_width=32,requested_shared_B=gpu.requested_B,
             metal_current_allocated_B=gpu.lib.gpu_allocated(),trials=records,outputs=outputs))
    if args.scratch_only:
        peaks={}
        for arm in ARMS:
            tracemalloc.start()
            w=Writer(arm)
            w.cold(raw_k,raw_v,int(positions[0])+1)
            cur,coldpeak=tracemalloc.get_traced_memory()
            for off in range(1,383):
                w.append(raw_k,raw_v,int(positions[off])+1)
            cur,_=tracemalloc.get_traced_memory()
            tracemalloc.reset_peak()
            s=live(w,int(positions[382])+1,queries[382])
            run(s,gpu)
            _,peak=tracemalloc.get_traced_memory()
            del s
            tracemalloc.stop()
            peaks[arm]=dict(cold_writer_peak_B=coldpeak,warm_writer_live_B=cur,
                            incremental_peak_for_warm_query_B=peak-cur)
            del w
        dump(args.output,dict(python_numpy_traced=peaks,fixed_Metal_buffers_B=gpu.requested_B,
                              Metal_allocator_B=gpu.lib.gpu_allocated()))
        return
    for trial in range(-1,args.reps):
        for order,arm in enumerate(ARMS if trial%2==0 else ARMS[::-1]):
            for off in range(int(OFFSETS[-1])+1):
                n=int(positions[off])+1
                phase_start=T()
                if off==0:
                    w=Writer(arm)
                    w.cold(raw_k,raw_v,n)
                else:
                    w.append(raw_k,raw_v,n)
                if off not in OFFSETS:
                    continue
                writer=T()-phase_start
                tic=T()
                s=live(w,n,queries[off])
                view=T()-tic
                stats,detail=run(s,gpu,phase_start)
                del s
                tag=f"{off}-{arm}"
                if tag in outputs:
                    assert outputs[tag]==detail
                else:
                    outputs[tag]=detail
                if trial>=0:
                    records.append(dict(rep=trial,order=order,arm=arm,offset=off,writer_s=writer,reader_view_s=view,**stats))
            del w
        print("completed matched round",trial,flush=True)
        save()
if __name__=="__main__":
    main()
