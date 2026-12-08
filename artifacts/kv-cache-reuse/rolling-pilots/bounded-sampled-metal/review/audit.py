"""Independent ledger and sparse-word audit, using only stored observations and group-0 fixture rows."""
import argparse
import ast
import hashlib
import itertools
import json
import math
from collections import Counter
from pathlib import Path
from statistics import median
import struct
from zipfile import ZipFile, ZIP_STORED

import numpy as np


def load(path):
    return json.loads(path.read_text())


def digest(data):
    return hashlib.sha256(data).hexdigest()


def stats(values):
    ordered = sorted(values)
    return {"median": median(values), "p95": ordered[math.ceil(len(ordered)*.95)-1],
            "min": ordered[0], "max": ordered[-1]}


def mmap_member(path, label):
    with ZipFile(path) as z:
        item = z.getinfo(label+".npy")
        assert item.compress_type == ZIP_STORED
    with open(path, "rb") as f:
        f.seek(item.header_offset)
        header = f.read(30)
        assert header[:4] == b"PK\x03\x04"
        name_len, extra_len = struct.unpack("<HH",header[26:])
        f.seek(name_len+extra_len, 1)
        npy = f.read(10)
        assert npy[:8] == b"\x93NUMPY\x01\x00"
        meta = ast.literal_eval(f.read(int.from_bytes(npy[8:],"little")).decode().strip())
        assert not meta["fortran_order"]
        return np.memmap(path,mode="r",offset=f.tell(),dtype=meta["descr"],shape=meta["shape"])


def bf16(words):
    return (np.asarray(words).astype("<u4") << 16).view("<f4")


def add_pair(a, b):
    ax,ay = a
    bx,by = b
    s = ax+bx
    v = s-ax
    err = ((ax-(s-v))+(bx-v)) + (ay+by)
    hi = s+err
    return hi,err-(hi-s)


def reduce_like_metal(weights, values):
    # A binary64 product exactly represents two binary32 factors. The residual
    # of that product minus its binary32 rounding models the shader's fma.
    n,h = weights.shape
    stripes = min(64,(n+31)//32)
    w_hi = weights.astype("<f4")
    w_lo = np.asarray(weights-w_hi,dtype="<f4")
    vx = np.column_stack((values,np.ones(n,dtype="<f4")))[:,None,:]
    exact_product = vx.astype("f8")*w_hi[:,:,None]
    p = exact_product.astype("<f4")
    err = (exact_product-p).astype("<f4") + w_lo[:,:,None]*vx
    lanes = stripes*8
    acc = (np.zeros((lanes,h,129),dtype="<f4"), np.zeros((lanes,h,129),dtype="<f4"))
    for start in range(0,n,lanes):
        count = min(n-start,lanes)
        a,b = add_pair((acc[0][:count],acc[1][:count]),(p[start:start+count],err[start:start+count]))
        acc[0][:count],acc[1][:count] = a,b
    records = [x.reshape(stripes,8,h,129) for x in acc]
    parts = (np.zeros((stripes,h,129),dtype="<f4"),np.zeros((stripes,h,129),dtype="<f4"))
    for j in range(8):
        parts = add_pair(parts,(records[0][:,j],records[1][:,j]))
    total = (np.zeros((h,129),dtype="<f4"),np.zeros((h,129),dtype="<f4"))
    for j in range(stripes):
        total = add_pair(total,(parts[0][j],parts[1][j]))
    nx,ny = total[0][:,:128],total[1][:,:128]
    dx,dy = total[0][:,128:],total[1][:,128:]
    q = nx/dx
    err = (nx.astype("f8")-q.astype("f8")*dx).astype("<f4")
    rest = (err+ny)-q*dy
    return q+rest/dx


def compare_words(actual,wanted):
    return int((np.ascontiguousarray(actual).view("<u4")==np.ascontiguousarray(wanted).view("<u4")).sum())


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("packet",type=Path)
    parser.add_argument("fixture",type=Path)
    parser.add_argument("cadence",type=Path)
    parser.add_argument("paid",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    components=load(args.packet/"component.json")
    controls=load(args.packet/"controls.json")
    paid=load(args.paid)
    cadence={obj["offset"]:obj for obj in map(json.loads,args.cadence.read_text().splitlines())}
    data={key:mmap_member(args.fixture,key) for key in ("q","k","v","query_positions")}
    records=[]
    for comp,ctl,timed in zip(components,controls,paid):
        off=comp["offset"]
        assert off==ctl["offset"]==timed["offset"]
        n,m=comp["n"],comp["pool"]
        assert n==int(data["query_positions"][off])+1
        assert m==(n-64)//128*128
        ca=cadence[off]
        assert ctl["stop"]==ca["stops"] and ctl["transcript"]==ca["transcript"]
        with np.load(args.packet/f"control-{off}.npz") as f:
            ids,cpu,coef=f["ids"],f["cpu"],f["coeff"]
            assert np.array_equal(data["q"][off,:4],f["query_words"])
            assert compare_words(cpu,cpu)==512 and cpu.dtype==np.float32
            assert np.array_equal(ids,np.unique(ids))
            hits=[f[f"hits{h}"] for h in range(4)]
            hot=[f[f"hot{h}"] for h in range(4)]
            raw_ids=np.unique(np.concatenate([np.arange(m,n),*hits]))
            assert np.array_equal(ids,raw_ids)
            assert all(np.array_equal(a,np.unique(a)) and np.all((0<=a)&(a<m)) for a in hits)
            assert all(len(np.setdiff1d(hot[h],hits[h]))==0 for h in range(4))
            assert coef.dtype==np.float64
            assert coef.shape==(len(ids),4)
            values=bf16(data["v"][ids,0])
            keys=bf16(data["k"][ids,0]).astype("f8")
            q=bf16(data["q"][off,:4]).astype("f8")
            scores=np.einsum("hd,rd->hr",q,keys,optimize=False)/math.sqrt(128)
            exact=np.exp(scores-scores.max(axis=1)[:,None])
            pos=np.searchsorted(ids,np.arange(m,n))
            observed_max_weight_rel=0.
            for h in range(4):
                known=np.searchsorted(ids,np.r_[hot[h],np.arange(m,n)])
                assert 1. in coef[known,h]
                assert np.array_equal(np.flatnonzero(coef[:,h]),np.searchsorted(ids,np.sort(np.r_[hits[h],np.arange(m,n)])))
                light=np.searchsorted(ids,np.setdiff1d(hits[h],hot[h]))
                threshold=np.exp2(-ctl["stop"][h]/4.)
                assert np.all(coef[light,h]==threshold)
                rel=np.max(abs(coef[known,h]/exact[h,known]-1))
                observed_max_weight_rel=max(observed_max_weight_rel,float(rel))
                assert rel<2e-12
            independent_sum=np.einsum("rh,rd->hd",coef,values.astype("f8"),optimize=False)/coef.sum(axis=0)[:,None]
            own=reduce_like_metal(coef,values)
            m64=compare_words(independent_sum.astype("<f4"),cpu)
            msh=compare_words(own,cpu)
            serial=[]
            for h in range(4):
                ordered=np.searchsorted(ids,np.r_[np.arange(m,n),hits[h]])
                serial.append(reduce_like_metal(coef[ordered,h:h+1],values[ordered])[0])
            mpaid=compare_words(np.stack(serial),cpu)
            assert m64==msh==mpaid==512
            cpuhash=digest(cpu.tobytes())
            assert cpuhash==ctl["output_sha256"]==comp["issued_sha256"]["sampled"]
        cmpstats={}
        observations=comp["observations"]
        for i,e in enumerate(observations):
            assert e["trial"]==i
        names=("sampled","complete_value","fused_dense")
        counts=Counter(tuple(r["order"]) for r in observations)
        assert counts=={order:len(observations)//6 for order in itertools.permutations(names)}
        for key in names:
            x=stats([o["values"][key]["wall_us"] for o in observations])
            assert x==comp["summary"][key]["wall_us"]
            cmd=[o["values"][key]["command_us"] for o in observations]
            if key=="fused_dense":
                assert all(v is None for v in cmd)
            else:
                assert stats(cmd)==comp["summary"][key]["command_us"]
            entry={"wall_us":x}
            if key!="sampled":
                dif=[o["values"]["sampled"]["wall_us"]-o["values"][key]["wall_us"] for o in observations]
                assert stats(dif)==comp["paired"][key]["sampled_minus_other_us"]
                assert sum(v<0 for v in dif)==comp["paired"][key]["sampled_faster"]
                entry.update(paired_delta=stats(dif),wins=sum(v<0 for v in dif))
            cmpstats[key]=entry
        assert comp["explicit_transfer_B"]["sampled"]==len(ids)*(4+4*8)+512*4+2*16
        assert comp["explicit_transfer_B"]["complete_value"]==n*4*8+512*4+2*16
        assert comp["physical_V_B"]=={"sampled":256*len(ids),"complete_value":256*n,"fused_dense_KV":512*n}
        assert comp["allocation"]["GPU_reported_all_buffers_together_B"]>=sum(comp["allocation"][x] for x in
                ("common_resident_raw_V_B","complete_weight_cap_B","sparse_ID_and_weight_cap_B","output_B","shared_partials_B"))
        rounds=timed["timed"]
        densehash=comp["issued_sha256"]["fused_dense"]
        for i,obs in enumerate(rounds):
            assert obs["trial"]==i
            assert obs["order"]==(["complete","sampled"] if i%2 else ["sampled","complete"])
            sam,den=obs["sampled"],obs["complete"]
            assert sam["matches_cpu_words"]==512 and sam["word_sha256"]==cpuhash
            assert den["word_sha256"]==densehash and den["total_source_KV_each_of_GPU_and_CPU_B"]==512*n
            assert sam["stops"]==ctl["stop"] and sam["transcript"]==ctl["transcript"]
            assert sam["bounds"]==ctl["issuer_upper"]
            assert max(sam["bounds"]+den["bounds"])<.05
            metrics=sam["metrics"]
            assert metrics["distinct_K_B"]==ctl["unique_read_B"]["paid_K_B"]==ca["paid_K_B"]
            assert metrics["distinct_V_B"]==256*len(ids)==ca["common_V_B"]
            assert metrics["measured_miss_K_B"]>=metrics["distinct_K_B"]
            assert metrics["occupied_line_payload_B"]<=metrics["physical_line_cache_payload_capacity_B"]
            assert metrics["explicit_staging_B"]==12*(metrics["summed_logical_V_B"]//256)+metrics["submissions"]*(512+32)
            assert metrics["partials_write_read_B"]%(2*129*8)==0
        s=[x["sampled"]["wall_us"] for x in rounds]
        c=[x["complete"]["wall_us"] for x in rounds]
        d=[a-b for a,b in zip(s,c)]
        records.append({"offset":off,"QKV_rows":[n,m,n-m],"sparse_rows":len(ids),"nonzero_coeffs_by_head":list(map(int,np.count_nonzero(coef,axis=0))),
                "relative_heavy_tail_weight_difference":observed_max_weight_rel,"returned_fp32_sha256":cpuhash,
                "raw_cpu_vs_shader_reimplementation_words":msh,"raw_cpu_vs_float64_ratio_words":m64,
                "raw_cpu_vs_per_head_tail_first_shader_words":mpaid,
                "component_rounds":len(observations),"component_calculated":cmpstats,
                "paid_rounds":len(rounds),"paid_sampled_us":stats(s),"paid_complete_us":stats(c),
                "paid_native_us":stats([x["complete"]["native_us"] for x in rounds]),
                "paid_paired_us":stats(d),"paid_sampled_faster":sum(x<0 for x in d),
                "sampled_all_gate_levels":sum(x+1 for x in ctl["stop"]),
                "sampled_max_final_cert":max(ctl["issuer_upper"]),"complete_max_final_cert":max(rounds[0]["complete"]["bounds"]),
                "sampled_metrics":rounds[0]["sampled"]["metrics"]})
    args.output.write_text(json.dumps(records,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    main()

