"""Fixed-size Apple Metal tile-dot batches with a paid, independent binary64 numerator for certification."""
import argparse
from collections import Counter
import ctypes as C
import hashlib
import json
import math
from pathlib import Path
import time
import tracemalloc
from types import SimpleNamespace
import zlib

from packed import (HERE,OFFSETS,ARMS,D,H,np,fmt,rolling,ci,stream,sv,audit,
                    snapshot_dir,dump,digest)
T=time.perf_counter
B=8

class SharedGPU:
    def __init__(self):
        lib=C.CDLL(str(HERE/"tile.dylib"))
        lib.gpu_init.restype=C.c_char_p
        device=lib.gpu_init()
        if not device:
            raise RuntimeError("MTLCreateSystemDefaultDevice returned no device")
        self.name=device.decode()
        lib.gpu_buffer.argtypes=[C.c_uint]
        lib.gpu_buffer.restype=C.c_void_p
        lib.gpu_batch.argtypes=[C.c_uint]
        lib.gpu_batch.restype=C.c_double
        lib.gpu_allocated.restype=C.c_size_t
        self.lib=lib
        def view(i,shape,ty):
            storage=(ty*math.prod(shape)).from_address(lib.gpu_buffer(i))
            return np.ctypeslib.as_array(storage).reshape(shape)
        self.w=view(0,(B,H,D),C.c_float)
        self.v=view(1,(B,D,D),C.c_float)
        self.c=view(2,(B,D),C.c_float)
        self.s=view(3,(B,),C.c_uint32)
        self.o=view(4,(B,H,D),C.c_float)
        self.requested_B=sum(x.nbytes for x in (self.w,self.v,self.c,self.s,self.o))
        self.reset()

    def reset(self):
        self.num=np.zeros((H,D),dtype="f8")
        self.count=0
        self.counters=Counter()

    def flush(self):
        slots=self.count
        if not slots:
            return
        tic=T()
        elapsed=self.lib.gpu_batch(slots)
        if elapsed<0:
            raise ArithmeticError("Metal command failed")
        self.counters["gpu_command_s"]+=elapsed
        self.counters["submit_and_wait_s"]+=T()-tic
        self.counters["synchronizations"]+=1
        for slot in range(slots):
            self.num+=self.o[slot]
        self.counters["partial_result_B"]+=slots*H*D*4
        self.count=0

    def stage(self,weights,values,center):
        for first in range(0,len(values),D):
            r=min(D,len(values)-first)
            slot=self.count
            self.w[slot,:,:r]=weights[:,first:first+r]
            self.v[slot,:r,:]=values[first:first+r]
            if center is not None:
                self.c[slot]=center
                self.counters["stage_center_B"]+=D*4
            self.s[slot]=r|((center is not None)<<16)
            self.counters["stage_shape_B"]+=4
            self.counters["stage_weights_B"]+=r*H*4
            self.counters["stage_values_B"]+=r*D*4
            self.count+=1
            if self.count==B:
                self.flush()

class Snapshot:
    def __init__(self,arm,off):
        self.arm=arm
        self.mixed=arm!="complete"
        p=snapshot_dir(arm,off)
        def mapped(name):
            return np.memmap(p/name,mode="r",dtype="u1")
        self.kdir=mapped("kdir")
        self.key=SimpleNamespace(metadata=lambda:self.kdir,stream=mapped("key"),
                                 tail=np.empty((0,D),dtype="<u2"))
        self.pool=int.from_bytes(memoryview(self.kdir)[:8],"little")
        self.p=self.pool//D
        self.vdir=mapped("vdir")
        self.q,self.tk,self.tv=[np.load(p/(n+".npy"),mmap_mode="r") for n in ("query","tail-k","tail-v")]
        self.n=self.pool+len(self.tk)
        if self.mixed:
            v=sv.SplitValues(.049,compress=True)
            v._entries=memoryview(self.vdir)[32:32+16*(self.p+1)]
            v._prefix=mapped("value")
            v._suffix=mapped("suffix")
            cert=mapped("certificate")
            v._metadata=memoryview(cert)[:self.p*784]
            self.physical_B=len(self.kdir)+len(self.key.stream)+len(self.vdir)+len(v._prefix)+len(v._suffix)+len(cert)+self.tk.nbytes+self.tv.nbytes
        else:
            v=audit.ActualComplete.__new__(audit.ActualComplete)
            v.keys,v.tailk,v.tailv,v.pool,v.dir=self.key,self.tk,self.tv,self.pool,self.vdir
            v.vdir,v.payload=len(self.vdir),mapped("value")
            self.physical_B=len(self.kdir)+len(self.key.stream)+len(v.dir)+len(v.payload)+self.tk.nbytes+self.tv.nbytes
        self.v=v

orig_decompress=zlib.decompress
orig_obj=zlib.decompressobj
class ZFrames:
    """Count payloads that actually pass through zlib, including the key block's outer zero padding."""
    def __enter__(self):
        self.c=Counter()
        def infl(*a,**kw):
            tic=T()
            out=orig_decompress(*a,**kw)
            self.c["zlib_s"]+=T()-tic
            self.c["zlib_frames"]+=1
            self.c["zlib_input_B"]+=len(a[0])
            self.c["zlib_output_B"]+=len(out)
            return out
        owner=self
        class Wrapped:
            def __init__(self,*a,**kw):
                self.impl=orig_obj(*a,**kw)
            def decompress(self,b):
                tic=T()
                r=self.impl.decompress(b)
                owner.c["zlib_s"]+=T()-tic
                owner.c["zlib_frames"]+=1
                owner.c["zlib_input_B"]+=len(b)
                owner.c["zlib_key_padding_B"]+=len(self.impl.unused_data)
                owner.c["zlib_output_B"]+=len(r)
                return r
            def flush(self):
                tic=T()
                r=self.impl.flush()
                owner.c["zlib_s"]+=T()-tic
                owner.c["zlib_output_B"]+=len(r)
                return r
            def __getattr__(self,k):
                return getattr(self.impl,k)
        zlib.decompress,zlib.decompressobj=infl,Wrapped
        return self
    def __exit__(self,*unused):
        zlib.decompress,zlib.decompressobj=orig_decompress,orig_obj

def bf16_rne(f32):
    u=np.ascontiguousarray(f32,dtype="<f4").view("<u4")
    bits=((u+np.uint32(0x7fff)+((u>>16)&1))>>16).astype("<u2")
    return bits,rolling.decode(bits)

def run(state,gpu,phase_started=None):
    """Use a fresh physical scan for both the guard and returned vector. No frozen decisions are inputs."""
    tic0=T()
    stats=Counter()
    n,p,v,mixed=state.n,state.p,state.v,state.mixed
    gpu.reset()
    q=rolling.decode(state.q)
    if mixed:
        reader=fmt.DeflateReader(state.key)
        assert bytes(state.vdir[:8])==b"KVVSPL01"
        value_read=v.directory_bytes+state.tv.nbytes
    else:
        v.begin()
        reader=v.reader
    z=zl=zh=ql=bound=we=rounding_scale=None
    cap=0.
    mask=hashlib.sha256()
    num=np.zeros((H,D))
    omitted=0
    max_block=0
    pages=reversed(range(p)) if mixed else range(p)
    from itertools import chain
    with ZFrames() as frames:
        for j in chain((None,),pages):
            tail=j is None
            center=None
            tic=T()
            if tail:
                k=rolling.decode(state.tk)
            else:
                bits,widths=reader.peek(j)
                k=rolling.decode(reader.reveal(j,bits,widths,fmt.packed.REGIONS))
                del bits,widths
            stats["key_decode_s"]+=T()-tic
            tic=T()
            if tail:
                shift=ci.scores(q,k)[1].max(1,keepdims=True)
            wl,wu=rolling.weight_interval(q,k,shift)
            del k
            stats["score_exp_intervals_s"]+=T()-tic
            if mixed and not tail:
                tic=T()
                center,mu,sigma,energy,error=v.get_fields(j)
                ll,hh,qq,full_charge,coarse_charge=rolling.blend_margin(wl,wu,energy,error,mu,sigma)
                zl,zh,ql=rolling.add(zl,ll,ci.down),rolling.add(zh,hh,ci.up),rolling.add(ql,qq,ci.down)
                prefix_scale=np.maximum(0.,ci.down(rolling.root_lower(zl)*rolling.root_lower(ql)))
                allowed=np.maximum(0.,ci.down(ci.down(.049)*prefix_scale))
                proposal=ci.up(bound+coarse_charge)
                skippable=v.suffix_bytes(j)>0
                coarse=skippable and bool(np.all(proposal<=allowed))
                bound=proposal if coarse else ci.up(bound+full_charge)
                mask.update(bytes([coarse]))
                omitted+=coarse
                if not coarse:
                    center=None
                stats["directed_gate_fields_s"]+=T()-tic
                tic=T()
                vals=v.decode(j,coarse)
                value_read+=v.prefix_bytes(j)+(0 if coarse else v.suffix_bytes(j))
            else:
                tic=T()
                if tail:
                    vals=rolling.decode(state.tv)
                else:
                    vals=v.value(j*D,(j+1)*D)
            stats["value_decode_s"]+=T()-tic
            tic=T()
            max_block=max(max_block,len(vals))
            vl,vh=ci.norm_bounds(vals)
            block_cap=float(vh.max())
            if center is not None:
                block_cap=float(ci.up(block_cap+ci.norm_bounds(center[None])[1][0]))
            cap=max(cap,block_cap)
            local_z=wl.sum(1)
            if tail or not mixed:
                ll,hh=ci.positive_sum_bounds(wl)[0],ci.positive_sum_bounds(wu)[1]
                qq=rolling.positive_dot(wl,np.maximum(0.,ci.down(vl*vl)),ci.down,0)
            gap=ci.positive_sum_bounds(np.maximum(0.,ci.up(wu-wl)))[1]
            if mixed:
                if tail:
                    zl,zh,ql=ll,hh,qq
                    z=local_z.copy()
                    bound=np.zeros(H)
                    rounding_scale=ci.up(hh*block_cap)
                    we=ci.up(gap*block_cap)
                else:
                    z+=local_z
                    we=ci.up(we+ci.up(gap*block_cap))
                    rounding_scale=ci.up(rounding_scale+ci.up(hh*block_cap))
            else:
                if tail:
                    zl,zh,ql,z,we,signal=(np.zeros(H) for _ in range(6))
                zl,zh,ql=stream.lsum(zl,ll),stream.usum(zh,hh),stream.lsum(ql,qq)
                z+=local_z
                we=stream.usum(we,gap)
                present=(vals!=0).any(1)
                if present.any():
                    signal=stream.usum(signal,ci.positive_sum_bounds(wu[:,present])[1])
            stats["norm_weight_guard_s"]+=T()-tic
            tic=T()
            point=wl@vals
            if center is not None:
                point+=local_z[:,None]*center
            num+=point
            stats["cpu_duplicate_numerator_s"]+=T()-tic
            tic=T()
            gpu.stage(wl,vals,center)
            stats["metal_stage_submit_reduce_s"]+=T()-tic
            del vals,wl,wu
    tic=T()
    gpu.flush()
    stats["metal_stage_submit_reduce_s"]+=T()-tic
    tic=T()
    upper_scale=np.maximum(0.,ci.down(rolling.root_lower(zl)*rolling.root_lower(ql)))
    assert np.all(np.isfinite(upper_scale)&(upper_scale>0)) and np.all(zl>0)
    den_error=np.maximum(ci.up(z-zl),ci.up(zh-z))
    def cert(x):
        xnorm=ci.norm_bounds(x)[1]
        residual=rolling.rounded_residual(num,z,x)
        emission=ci.up(residual+ci.up(den_error*xnorm))
        if mixed:
            magnitude=ci.up(rounding_scale+ci.up(zh*xnorm))
            fp=ci.up(ci.up(ci._slack(8*n+8*D+4096)*magnitude)+2.**-620*max(1.,cap))
            err=ci.up(ci.up(bound+we)+ci.up(fp+emission))
            return ci.up(err/upper_scale)
        rr=stream.usum(stream.uprod(ci._slack(4*n+2048),stream.uprod(zh,cap)),
                       stream.uprod(2.**-620,max(1.,cap)))
        err=stream.usum(stream.usum(stream.uprod(we,cap),rr),emission)
        pressure=ci.up(err/upper_scale)
        return stream.usum(stream.uprod(ci.up(1.+.049),pressure),.049)
    gpu_f32=(gpu.num/z[:,None]).astype("<f4")
    dtype="fp32"
    words=gpu_f32.view("<u4")
    x=gpu_f32.astype("f8")
    upper=cert(x)
    if not np.all(np.isfinite(upper)&(upper<=.05)):
        raise ArithmeticError("neither emitted cast certified on this pilot")
    key_read=reader.fixed+reader.prefix+reader.suffix+reader.raw+state.tk.nbytes
    if not mixed:
        value_read=v.value_read+state.tv.nbytes
    cert_read=(v.metadata_payload_bytes+127)//128*128 if mixed else 0
    stats["actual_cast_and_final_guard_s"]+=T()-tic
    elapsed=T()-tic0
    phase_elapsed=T()-phase_started if phase_started is not None else elapsed
    # The following checks and serialization are deliberately outside query timing.
    ref=num/z[:,None]
    ref_upper=cert(ref)
    bfwords,bfx=bf16_rne(gpu_f32)
    bf_upper=cert(bfx)
    stats.update(gpu.counters)
    stats.update(frames.c)
    stats["elapsed_s"]=elapsed
    stats["published_call_elapsed_s"]=phase_elapsed
    stats["source_key_B"]=key_read
    stats["source_value_B"]=value_read
    stats["source_certificate_B"]=cert_read
    stats["max_host_rows"]=max_block
    stats["max_staging_rows_per_slot"]=D
    stats["host_guard_reads_weights_values_B"]=n*(D+H)*8
    stats["host_point_output_B"]=(p+1)*H*D*8
    detail=dict(pages=p,visible=n,omitted=omitted,mask_sha256_reverse_bytes=mask.hexdigest() if mixed else None,
                dtype=dtype,words_hex=words.tobytes().hex(),gpu_f32_sha256=digest(gpu_f32.tobytes()),
                cpu_f64_sha256=digest(ref.astype("<f8").tobytes()),cpu_f64_hex=ref.astype("<f8").tobytes().hex(),
                reference_upper=ref_upper.tolist(),emitted_upper=upper.tolist(),physical_snapshot_B=state.physical_B,
                diagnostic_bf16_words_hex=bfwords.tobytes().hex(),diagnostic_bf16_upper=bf_upper.tolist(),
                max_metal_pre_bf16_coordinate_gap=float(abs(gpu_f32-ref).max()))
    return dict(stats),detail

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--reps",type=int,default=20)
    ap.add_argument("--output",type=Path,default=HERE/"timing.json")
    ap.add_argument("--scratch",action="store_true")
    args=ap.parse_args()
    g=SharedGPU()
    states={(off,arm):Snapshot(arm,off) for off in OFFSETS for arm in ARMS}
    ci._exp_tables()
    raw=[]
    details={}
    def save():
        dump(args.output,dict(device=g.name,numpy=np.__version__,zlib=zlib.ZLIB_RUNTIME_VERSION,
             workgroup_width=32,slots=B,requested_shared_B=g.requested_B,metal_allocated_B=g.lib.gpu_allocated(),
             trials=raw,outputs=details))
    for rep in range(-1,args.reps):
        for phase in range(3):
            off=OFFSETS[(phase+max(0,rep))%3]
            order=ARMS if (rep+phase)%2==0 else ARMS[::-1]
            for seq,arm in enumerate(order):
                key=f"{off}-{arm}"
                stats,detail=run(states[off,arm],g)
                if key in details:
                    assert detail==details[key]
                else:
                    details[key]=detail
                if rep>=0:
                    raw.append(dict(rep=rep,offset=off,arm=arm,order=seq,**stats))
        print("finished pair round",rep,"ms",round(stats["elapsed_s"]*1000),flush=True)
        save()
    if args.scratch:
        peaks={}
        for arm in ARMS:
            tracemalloc.start()
            run(states[382,arm],g)
            _,peak=tracemalloc.get_traced_memory()
            tracemalloc.stop()
            peaks[arm]=peak
        dump(args.output.with_name("scratch.json"),dict(offset=382,python_numpy_tracemalloc_peak_B=peaks,
               fixed_shared_Metal_requested_B=g.requested_B,total_Metal_currentAllocatedSize_B=g.lib.gpu_allocated()))
if __name__=="__main__":
    main()
