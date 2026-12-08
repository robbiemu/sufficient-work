import argparse
import itertools
from common import *
from device import Metal,Fused,timing

def stats(a):
    v=sorted(a)
    return {"median":float(np.median(v)), "p95":v[math.ceil(.95*len(v))-1], "min":min(v), "max":max(v)}

def loop(names,actions,trials,expected):
    orders=list(itertools.permutations(names))
    records=[]
    for t in range(-len(orders),trials):
        order=orders[t%len(orders)]
        row={}
        for name in order:
            (result,device_us),wall=timing(actions[name])
            assert np.array_equal(result.view("u4"),expected[name].view("u4")), (t,name)
            row[name]={"wall_us":wall,"command_us":device_us}
        if t>=0:
            records.append({"trial":t,"order":order,"values":row})
    return records

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--trials",type=int,default=24)
    args=ap.parse_args()
    assert args.trials % 6 == 0
    p,s=setup()
    pos,qwords,k,v=load_raw(p)
    maxn=int(pos[383])+1
    gpu=Metal(maxn)
    rows=[]
    for i in range(2):
        off,m,n,seed=case(p,pos,i)
        gpu.append(v[gpu.published:n])
        with np.load(HERE/f"control-{off}.npz") as c:
            ids=c["ids"]; sparse=gpu.split(c["coeff"]); reference=c["cpu"]
        q=p.prior.decode(qwords[i])
        score=q @ p.prior.decode(k[:n]).T/math.sqrt(p.D)
        weight=np.exp(score-score.max(axis=1)[:,None])
        full=gpu.split(weight.T)
        vals=p.prior.decode(v[:n])
        exact=(weight @ vals)/weight.sum(axis=1)[:,None]
        rms=np.sqrt(weight @ np.einsum("ij,ij->i",vals,vals)/weight.sum(axis=1))
        fused=Fused(qwords[i],k[:n],v[:n])
        names=("sampled","complete_value","fused_dense")
        actions={"sampled":lambda:gpu.emit_split(ids,sparse),
                 "complete_value":lambda:gpu.emit_split(None,full),
                 "fused_dense":lambda:(fused.run(),None)}
        expected={k:actions[k]()[0] for k in names}
        matches={name:int(np.count_nonzero(ref.view("u4")==expected[name].view("u4")))
                 for name,ref in (("sampled",reference),("complete_value",exact.astype("<f4")))}
        assert matches=={"sampled":512,"complete_value":512},matches
        observations=loop(names,actions,args.trials,expected)
        summary={}
        for name in names:
            us=[r["values"][name]["wall_us"] for r in observations]
            dev=[r["values"][name]["command_us"] for r in observations]
            summary[name]={"wall_us":stats(us),"command_us":stats(dev) if all(x is not None for x in dev) else None}
        pairs={}
        for other in ("complete_value","fused_dense"):
            d=[r["values"]["sampled"]["wall_us"]-r["values"][other]["wall_us"] for r in observations]
            pairs[other]={"sampled_minus_other_us":stats(d),"sampled_faster":sum(x<0 for x in d)}
        errs={name:(np.linalg.norm(out.astype("f8")-exact,axis=1)/rms).tolist() for name,out in expected.items()}
        row={"offset":off,"pool":m,"n":n,"sampled_plus_tail_rows":len(ids),"gpu":gpu.name,
             "physical_V_B":{"sampled":len(ids)*256,"complete_value":n*256,"fused_dense_KV":n*512},
             "explicit_transfer_B":{"sampled":ids.nbytes+sparse.nbytes+2048+32,
                                    "complete_value":full.nbytes+2048+32,"fused_dense_output":2048},
             "actual_final_words_matched_of_512":matches,
             "issued_sha256":{name:p.prior.sha(out.astype("<f4").tobytes()) for name,out in expected.items()},
             "observed_weighted_RMS":errs,
             "allocation":{"common_resident_raw_V_B":maxn*256,"sparse_ID_and_weight_cap_B":2048*(4+4*8),
                "complete_weight_cap_B":maxn*4*8,"shared_partials_B":64*4*129*8,"output_B":2048,
                "GPU_reported_all_buffers_together_B":gpu.alloc,"threadgroup_local_B":8*33*8,
                "mlx_active_B_including_inputs":fused.allocated},
             "summary":summary,"paired":pairs,"observations":observations}
        rows.append(row)
        save(HERE/"component.json",rows)
        print(off,"matched",matches,"wall_us",[(k,round(v["wall_us"]["median"],1)) for k,v in summary.items()],"paired",[(k,v["sampled_faster"]) for k,v in pairs.items()],flush=True)

if __name__=="__main__":
    main()
