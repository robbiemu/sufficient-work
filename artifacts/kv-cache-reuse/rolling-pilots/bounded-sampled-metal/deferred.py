"""Defer the exact same Metal vector at levels ruled out by the reviewed radius term."""
from common import *
from device import Metal,Fused,timing
import paid
import argparse
import ctypes as ct
import gc
import inspect
from textwrap import dedent
from types import SimpleNamespace

def replace(src,old,new):
    assert src.count(old)==1,old
    return src.replace(old,new)

def build_driver():
    src=(HERE/"driver.m").read_text()
    src=replace(src,"full_weights=[device newBufferWithLength:max_rows*HEADS*8 options:MTLResourceStorageModeShared];","full_weights=nil;")
    src=replace(src,"|| !full_weights ","")
    src=replace(src,"if(!count || !heads","if(!gather) return -4;\n        if(!count || !heads")
    (HERE/"driver-sampled.m").write_text(src)

class SparseMetal(Metal):
    pass

# Same binding and Metal math, with the sampled-only shared-buffer reservation.
_init=replace(dedent(inspect.getsource(Metal.__init__)),'HERE/"driver.dylib"','HERE/"driver-sampled.dylib"')
_env={**Metal.__init__.__globals__}
exec(compile(_init,str(HERE/"deferred.py")+"[sparse Metal allocation]","exec"),_env)
SparseMetal.__init__=_env["__init__"]

class Pending:
    def __init__(self,issue):
        self.issue=issue
        self.words=None
    def materialize(self):
        assert self.words is None
        self.words=self.issue()
        return self.words

def make_issuer(s,defer):
    original=inspect.getsource(s.paid_query)
    original=replace(original,"    ticks = nominal_tail.sum(1), nominal_tail @ value.tail\n","")
    now="resident_emit(head, j, nominal, hits, hot, nominal_tail, m)"
    source=replace(original,"x = emitted(head, j, ticks, nominal, v, hot)",
                   "x = Pending(lambda: "+now+")" if defer else "x = "+now)
    env={**s.paid_query.__globals__,"Pending":Pending}
    if defer:
        gate=inspect.getsource(s.gate.check)
        before="    x = out32.astype(np.float64)"
        gate=replace(gate,before,
            "    if frac(b)**2 > frac(dlo)*frac(qlo)/400:\n"
            "        return dict(passed=False, skipped_by_radius=True), anchor\n"
            "    out32 = out32.materialize()\n"+before)
        g_env={**s.gate.check.__globals__}
        exec(compile(gate,str(HERE/"deferred.py")+"[radius precheck]","exec"),g_env)
        env["gate"]=SimpleNamespace(**{**vars(s.gate),"check":g_env["check"]})
        source=replace(source,"= j, x, True","= j, x.words, True")
    exec(compile(source,str(HERE/"deferred.py")+"[paid adaptive]","exec"),env)
    return env

# The original runner audits exactly one submission per level. The new runner
# counts all levels, requires one materialized accepted vector per head and
# charges every optional GPU submission on the actual execution path.
_scope={**paid.candidate.__globals__}
_candidate=replace(inspect.getsource(paid.candidate),
   'assert details["submissions"]==sum(x+1 for x in res["stops"])',
   'details["evaluated_head_levels"]=sum(x+1 for x in res["stops"])\n'
   '    assert len(res["stops"])<=details["submissions"]<=details["evaluated_head_levels"]\n'
   '    details["skipped_by_radius"]=sum(r.get("skipped_by_radius",False) for h in res["head_checks"] for r in h)\n'
   '    assert details["evaluated_head_levels"]==details["submissions"]+details["skipped_by_radius"]')
exec(compile(_candidate,str(HERE/"deferred.py")+"[count real submissions]","exec"),_scope)
candidate=_scope["candidate"]

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--build-driver",action="store_true")
    ap.add_argument("--trials",type=int,default=6)
    args=ap.parse_args()
    if args.build_driver:
        build_driver()
        return
    import mlx.core as mx
    import itertools
    p,s=setup()
    envs={k:make_issuer(s,d) for k,d in (("eager_trim",False),("deferred",True))}
    pos,qwords,k,v=load_raw(p)
    gpu=SparseMetal(int(pos[383])+1)
    w=p.Writer(p.load_producer(PACKET/"row_reader.py"))
    controls=json.loads((HERE/"controls.json").read_text())
    orderings=list(itertools.permutations(("deferred","eager_trim","complete")))
    assert args.trials%len(orderings)==0
    rows=[]
    for i in range(2):
        off,m,n,seed=case(p,pos,i)
        q=p.prior.decode(qwords[i])
        if i==0:
            w.advance(k,v,m)
            gpu.append(v[:n-1])
        (publication,seal_us)=timing(lambda:w.advance(k,v,m)) if w.pool!=m else (None,0.)
        _,append_us=timing(lambda:gpu.append(v[n-1:n]))
        gc.collect()
        mx.synchronize()
        mx.clear_cache()
        before=mx.get_active_memory()
        fused=Fused(qwords[i],k[:n],v[:n])
        fused.run()
        rec={"offset":off,"pool":m,"n":n,"publication":publication,"seal_us":seal_us,"append_us":append_us,
             "sparse_driver_allocated_at_init_B":gpu.alloc,"sparse_driver_explicit_fixed_workspace_B":2048*36+64*4*129*8+2048,
             "common_raw_V_capacity_B":(int(pos[383])+1)*256,
             "native_live_before_B":before,"native_live_with_inputs_B":fused.allocated,
             "native_input_delta_B":fused.allocated-before,"native_after_warmed_and_output_released_B":mx.get_active_memory(),"trials":[]}
        with np.load(HERE/f"control-{off}.npz") as zz:
            expected=zz["cpu"].copy()
        control=controls[i]
        for t in range(args.trials):
            order=orderings[t % len(orderings)]
            obs={"order":order,"trial":t}
            for name in order:
                if name=="complete":
                    start=time.perf_counter_ns()
                    out,native_us=timing(fused.run)
                    bound=paid.dense_guard(q,k[:n],v[:n],out,s)
                    us=(time.perf_counter_ns()-start)*.001
                    obs[name]={"wall_us":us,"native_us":native_us,"bounds":bound,
                               "word_sha256":p.prior.sha(out.tobytes())}
                else:
                    ((out,metrics,stops,tr,bound),us)=timing(lambda:candidate(w,s,envs[name],gpu,q,k[m:n].copy(),v[:n],seed))
                    assert np.array_equal(out.view("u4"),expected.view("u4")) and tr==control["transcript"]
                    assert stops==control["stop"] and bound==control["issuer_upper"]
                    obs[name]={"wall_us":us,"bounds":bound,"metrics":metrics,"stops":stops,"transcript":tr,
                               "matches_CPU_FP32_words":512,"word_sha256":p.prior.sha(out.tobytes())}
            rec["trials"].append(obs)
            print(off,t,[(n,round(obs[n]["wall_us"]*.001,2)) for n in order],
                  "emits",obs["deferred"]["metrics"]["submissions"],flush=True)
            save(HERE/"deferred-partial.json",rows+[rec])
        # Release the native graph and both complete raw banks before the next
        # constructor so the per-offset active-byte deltas describe one arm.
        del fused
        mx.synchronize()
        gc.collect()
        rec["native_after_releasing_this_phase_B"]=mx.get_active_memory()
        assert rec["native_after_releasing_this_phase_B"]==before
        rows.append(rec)
        save(HERE/"deferred.json",rows)

if __name__=="__main__":
    main()
