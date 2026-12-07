"""Check all outputs, masks, published frames and billed reads against the frozen layer; summarize paired runs."""
import argparse
import hashlib
import math
from pathlib import Path
import numpy as np

from packed import HERE,STATE,REPO,PACKET,OFFSETS,ARMS,H,D,ci,rolling,audit,receipt,dump,digest,json

def quant(a,q):
    z=sorted(a)
    return z[max(0,math.ceil(len(z)*q)-1)]

def stats(a):
    return {"p05":quant(a,.05),"median":float(np.median(a)),"p95":quant(a,.95),"min":min(a),"max":max(a)}

def dense(off,kw,vw,qs,positions):
    n=int(positions[off])+1
    q=rolling.decode(qs[off])
    maximum=np.full((len(q),1),-np.inf)
    for j in range(0,n,256):
        k=rolling.decode(kw[j:min(j+256,n)])
        s=q@k.T/np.sqrt(D)
        maximum=np.maximum(maximum,s.max(1,keepdims=True))
    num=np.zeros((H,D))
    z=np.zeros(H)
    energy=np.zeros(H)
    for j in range(0,n,256):
        k=rolling.decode(kw[j:min(j+256,n)])
        v=rolling.decode(vw[j:min(j+256,n)])
        w=np.exp(q@k.T/np.sqrt(D)-maximum)
        num+=w@v
        z+=w.sum(1)
        energy+=w@np.einsum("ij,ij->i",v,v)
    return num/z[:,None],np.sqrt(energy/z)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("timings",type=Path)
    ap.add_argument("output",type=Path)
    ap.add_argument("--writer",type=Path,default=HERE/"writer.json")
    a=ap.parse_args()
    raw=json.loads(a.timings.read_bytes())
    wr=json.loads(a.writer.read_bytes())
    ledger=receipt()
    pairs={(r["offset"],arm):r["arms"][arm] for r in ledger["rows"] if r["group"]==0 and r["offset"] in OFFSETS for arm in ARMS}
    wire=ledger["wire"][0]
    assert wr["frozen_final_certificate_sha256"]==wr["snapshots"]["spectral-rolling"][-1]["certificate_sha256"]
    assert wr["snapshots"]["complete"][-1]["mode_counts"]==wire["complete_mode"]
    kw,vw=[np.memmap(STATE/f"input-{k}.u16",dtype="<u2",mode="r").reshape(-1,D) for k in ("k","v")]
    qs=np.load(STATE/"queries.npy",mmap_mode="r")
    positions=np.load(STATE/"positions.npy",mmap_mode="r")
    summaries={}
    checks={}
    gates={}
    for off in OFFSETS:
        target,rms=dense(off,kw,vw,qs,positions)
        paired={}
        for arm in ARMS:
            k=f"{off}-{arm}"
            out=raw["outputs"][k]
            old=pairs[off,arm]
            bill=old["bill"]
            assert not old["fallback"] and not old["exact_score_retry"] and old["terminal_uncertified"] is None
            assert out["omitted"]==old["omitted_refinements"] and out["cpu_f64_sha256"]==old["output_sha256"]
            assert out["physical_snapshot_B"]==old["capacity_B"]
            if old["mask_hex"]:
                x=np.frombuffer(bytes.fromhex(old["mask_hex"]),dtype="u1")
                choices=np.unpackbits(x,bitorder="little")[:out["pages"]]
                assert digest(choices[::-1].tobytes())==out["mask_sha256_reverse_bytes"]
            assert out["reference_upper"]==old["bound"]
            assert out["dtype"]=="fp32"
            emitted=np.frombuffer(bytes.fromhex(out["words_hex"]),dtype="<f4").reshape(H,D).astype(float)
            cpu=np.frombuffer(bytes.fromhex(out["cpu_f64_hex"]),dtype="<f8").reshape(H,D)
            bf=rolling.decode(np.frombuffer(bytes.fromhex(out["diagnostic_bf16_words_hex"]),dtype="<u2").reshape(H,D))
            observed=np.linalg.norm(emitted-target,axis=1)/rms
            observed_cpu=np.linalg.norm(cpu-target,axis=1)/rms
            observed_bf=np.linalg.norm(bf-target,axis=1)/rms
            assert np.all(observed<=out["emitted_upper"]) and np.all(np.array(out["emitted_upper"])<=.05)
            assert np.all(observed_bf<=out["diagnostic_bf16_upper"])
            assert np.max(np.abs(np.asarray(old["observed"])-observed_cpu))<1e-11
            rows=sorted([r for r in raw["trials"] if r["offset"]==off and r["arm"]==arm],key=lambda r:r["rep"])
            assert len(rows)>=2 and [r["rep"] for r in rows]==list(range(len(rows)))
            paired[arm]=rows
            count=len(rows)
            assert sum(r["order"]==0 for r in rows)==count//2
            sources={"source_key_B":bill["key_read"],"source_value_B":bill["value_read"],
                     "source_certificate_B":bill.get("certificate_read",0)}
            for field in sources:
                assert all(r[field]==sources[field] for r in rows)
            size_fields=[name for name in rows[0] if name.endswith("_B") or name in
                         ("zlib_frames","synchronizations","max_host_rows","max_staging_rows_per_slot")]
            assert all(len(set(r[name] for r in rows))==1 for name in size_fields)
            byte_stats={name:rows[0][name] for name in size_fields}
            byte_stats.update(frozen_reader_B=sum(sources.values()),frozen_writer_bill={k:v for k,v in bill.items()
                if k not in ("key_read","value_read","certificate_read","fallback_read")},frozen_all_phase_B=old["bytes"],
                raw_fixture_input_B=(out["visible"]*512 if off==0 else 512),
                sealed_ring_input_B=(65536 if off==383 else 0),
                publication_ring_write_B=(512*(out["visible"]-out["pages"]*128) if off==0 else 512))
            stage=sum(r for t,r in byte_stats.items() if t in ("stage_weights_B","stage_values_B","stage_center_B","stage_shape_B"))
            byte_stats["explicit_shared_exchange_B"]=stage+byte_stats["partial_result_B"]
            columns=[x for x in rows[0] if x.endswith("_s")]
            summaries[k]=dict(samples=count,first_in_pair=sum(r["order"]==0 for r in rows),
                  ms={field:stats([1000*r[field] for r in rows]) for field in columns},bytes=byte_stats)
            checks[k]=dict(mask_matches=(True if old["mask_hex"] else None),pages=out["pages"],omitted=out["omitted"],
                   reference_hash_matches=True,reference_bound_matches=True,query_bills_and_capacity_match=True,
                   cpu_observer_max_difference_from_frozen=float(abs(observed_cpu-old["observed"]).max()),
                   fp32_sha256=out["gpu_f32_sha256"],fp32_observed=observed.tolist(),fp32_upper=out["emitted_upper"],
                   bf16_observed=observed_bf.tolist(),bf16_upper=out["diagnostic_bf16_upper"],
                   bf16_certified=bool(np.all(np.array(out["diagnostic_bf16_upper"])<=.05)),
                   candidate_device_vs_host_max_coordinate=out["max_metal_pre_bf16_coordinate_gap"],
                   maximum_fp32_device_vs_host_weighted_rms_ratio=float(np.max(np.linalg.norm(emitted-cpu,axis=1)/rms)),
                   fp32_components_different_from_cast_cpu=int(np.count_nonzero(emitted.astype("<f4").view("<u4")!=cpu.astype("<f4").view("<u4"))))
        aa,bb=paired[ARMS[0]],paired[ARMS[1]]
        assert [(r["rep"],r["order"]) for r in aa]==[(r["rep"],1-r["order"]) for r in bb]
        gates[str(off)]={}
        for f in ("elapsed_s","writer_s","published_call_elapsed_s"):
            dif=[1000*(x[f]-y[f]) for x,y in zip(aa,bb)]
            ratios=[x[f]/y[f] for x,y in zip(aa,bb)]
            gates[str(off)][f]=dict(adaptive_minus_complete_ms=stats(dif),adaptive_over_complete=stats(ratios),
                    faster_count=sum(x<0 for x in dif),paired_count=len(dif))
    dump(a.output,dict(checks=checks,timing=summaries,paired=gates,method="empirical nearest-rank p05/p95; arithmetic median; paired adaptive minus complete",
         source_revision=wr["revision"],capture_sha256=ledger["capture_sha256"],
         receipt_sha256=audit.digest(PACKET/"holdout/smollm3-pg19-65536-L17.json.gz"),
         source_hashes={name:audit.digest(HERE/name) for name in ("packed.py","bench.py","integrated.py","tile.m","verify.py")},
         trial_sha256=audit.digest(a.timings),final_metadata_sha256=wr["frozen_final_certificate_sha256"],
         complete_mode_counts=wire["complete_mode"]))
if __name__=="__main__":
    main()
