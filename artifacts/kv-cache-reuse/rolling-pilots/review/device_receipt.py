"""Check endpoint words, timing counter identities, archived decisions and time summaries."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import statistics
import struct

def json_bytes(path):
    data=path.read_bytes()
    return gzip.decompress(data) if data.startswith(b"\x1f\x8b") else data

def sha(buf):
    return hashlib.sha256(buf).hexdigest()

def main(receipt,device,verified):
    with gzip.open(receipt) as f:
        old=json.load(f)
    measured=json.loads(json_bytes(device))
    out=[]
    assert measured["requested_shared_B"]==8*(4*128+128*128+128+1+4*128)*4
    for key,rec in measured["outputs"].items():
        off,arm=key.split("-",1)
        off=int(off)
        base=next(r for r in old["rows"] if r["group"]==0 and r["offset"]==off)["arms"][arm]
        assert rec["dtype"]=="fp32"
        words=bytes.fromhex(rec["words_hex"])
        assert len(words)==4*128*4 and sha(words)==rec["gpu_f32_sha256"]
        narrowed=[]
        for (w,) in struct.iter_unpack("<I",words):
            h,l=divmod(w,65536)
            narrowed.append(h+int(l>32768 or (l==32768 and h%2)))
        assert struct.pack("<512H",*narrowed).hex()==rec["diagnostic_bf16_words_hex"]
        assert max(rec["emitted_upper"])<=.05
        assert sha(bytes.fromhex(rec["cpu_f64_hex"]))==rec["cpu_f64_sha256"]==base["output_sha256"]
        assert max(abs(x-y) for x,y in zip(rec["reference_upper"],base["bound"]))<=5e-15
        if arm!="complete":
            packed=bytes.fromhex(base["mask_hex"])
            reverse=bytes((packed[j//8]>>(j%8))&1 for j in reversed(range(rec["pages"])))
            assert sha(reverse)==rec["mask_sha256_reverse_bytes"] and sum(reverse)==rec["omitted"]
        trials=[t for t in measured["trials"] if (t["arm"],t["offset"])==(arm,off)]
        assert len(trials)==len(set(t["rep"] for t in trials))
        n,p=rec["visible"],rec["pages"]
        for t in trials:
            assert t["source_key_B"]==base["bill"]["key_read"]
            assert t["source_value_B"]==base["bill"]["value_read"]
            assert t["source_certificate_B"]==base["bill"].get("certificate_read",0)
            slices=p+math.ceil((n-p*128)/128)
            assert t["synchronizations"]==math.ceil(slices/8) and t["partial_result_B"]==slices*4*128*4
            assert t["stage_weights_B"]==n*4*4 and t["stage_values_B"]==n*128*4
            assert t["stage_shape_B"]==slices*4 and t.get("stage_center_B",0)==rec["omitted"]*128*4
            assert t["cpu_duplicate_numerator_s"]>0 and t["submit_and_wait_s"]>0 and t["gpu_command_s"]>0
            total=t["writer_s"]+t["reader_view_s"]+t["elapsed_s"]
            assert total<=t["published_call_elapsed_s"]+1e-5
        times=sorted(t["published_call_elapsed_s"]*1000 for t in trials)
        out.append(dict(offset=off,arm=arm,repetitions=len(times),phase_median_ms=statistics.median(times),
                        phase_nearest_rank_p95_ms=times[math.ceil(.95*len(times))-1],
                        max_bound=max(rec["emitted_upper"]),diagnostic_bf16_max_bound=max(rec["diagnostic_bf16_upper"])))
    paired=[]
    comparison=json.loads(json_bytes(verified))
    for off in (0,382,383):
        by_rep={}
        for t in measured["trials"]:
            if t["offset"]==off:
                by_rep.setdefault(t["rep"],{})[t["arm"]]=t
        assert sorted(by_rep)==list(range(24))
        assert sum(t["complete"]["order"] for t in by_rep.values())==12
        assert all(t["complete"]["order"]+t["spectral-rolling"]["order"]==1 for t in by_rep.values())
        delta=sorted(1000*(t["spectral-rolling"]["published_call_elapsed_s"]-t["complete"]["published_call_elapsed_s"]) for t in by_rep.values())
        summary=comparison["paired"][str(off)]["published_call_elapsed_s"]
        count=sum(x<0 for x in delta)
        assert summary["faster_count"]==count and summary["paired_count"]==24
        assert summary["adaptive_minus_complete_ms"]["median"]==statistics.median(delta)
        assert summary["adaptive_minus_complete_ms"]["p95"]==delta[22]
        paired.append(dict(offset=off,faster=count,paired_median_delta_ms=statistics.median(delta),paired_p95_delta_ms=delta[22]))
    return dict(arms=out,paired=paired,sha256=sha(json_bytes(device)))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("receipt","device","verified"):p.add_argument(k,type=Path)
    print(json.dumps(main(**vars(p.parse_args())),indent=2))
