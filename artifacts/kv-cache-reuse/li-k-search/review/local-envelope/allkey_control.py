"""Full BF16 key + exact original score ranking and the same three output policies."""
import argparse
from functools import lru_cache
import json
from pathlib import Path

import numpy as np

from common import DIM, ROW, Source, Tickets, decode, digest, dumps, grid, integer_dot, read_layer
from nested import codec
from probability import ValueObserver, weight_bounds
from static import Read, closure


def run(layer,subject):
    data=read_layer(layer)
    calls=[]
    for j,pos in enumerate(data["query_positions"]):
        n=int(pos)+1;k=data["key_words"][:n];v=data["value_words"][:n]
        qwords=data["query_words"][j];qg=grid(qwords);q=decode(qwords,qg)
        kw=k.astype("<u2").tobytes()
        @lru_cache(maxsize=None)
        def score(e,buf):
            return integer_dot(decode(np.frombuffer(buf,"<u2")[None],e),q)[0]
        score.pool_grid=grid(k[:(n-64)//128*128])
        r=Read(Source(kw,v.astype("<u2").tobytes(),n),q,None,score)
        num=Tickets(qg+r.e)
        assert r.s.k.charged==ROW*n
        low=num.floors(r.effective,r.maximum)
        wl,wh=weight_bounds(num,r.effective,r.maximum)
        vobs=ValueObserver(v)
        obs=[vobs.dense_audit(wl[:,h],wh[:,h]) for h in range(2)]
        compressed=codec(kw)
        old=subject["calls"][j]
        assert old["actual_whole_native_K_codec"]==compressed
        out={"rows":n,"globally_packed_BF16_K_B":compressed["smaller_sequential_B"],"criteria":{}}
        for kind in ("mass_1_over_40","RMS_mass","RMS_value"):
            # The ordinary procedure also issues a vector in this variant. Verify that word separately below.
            result=closure(r,num,low,kind,vobs,obs,rank_dots=True,pool_norms=True)
            pub=old["criteria"][kind]
            packed=result["source_index_B"]-r.s.k.charged+compressed["smaller_sequential_B"]
            assert (result["source_index_B"],packed,result["V_B"],result["norm_B"])==tuple(pub[key] for key in (
                "cold_raw_score_index_and_KV_B","cold_whole_packed_K_plus_norm_and_V_B","original_V_B","value_norm_metadata_B"))
            for h,(a,b) in enumerate(zip(result["heads"],pub["heads"])):
                assert a["pool_retained"]==b["pool_retained"] and a["original_ID_sha256"]==b["retained_ID_order_sha256"]
                order=sorted(range(r.p),key=lambda i:(-int(r.effective[i,h]),i))
                ids=order[:a["pool_retained"]]+r.tail
                words=vobs.output_words(ids,low[ids,h])
                assert digest(words.tobytes())==b["FP32_sha256"]
                bound=obs[h].ceiling(words,require_target=kind.startswith("RMS"))
                assert bound<=10000*b["dense_original_RMS_error_upper_times_1e8"]
                a["FP32_sha256"]=digest(words.tobytes());a["RMS_error_upper_times_1e12"]=bound
            result["globally_packed_K_plus_norm_V_B"]=packed
            out["criteria"][kind]=result
        calls.append(out)
    return {"layer":layer,"calls":calls}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--layer",type=int,choices=(0,13,27),required=True)
    p.add_argument("--subject",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    dumps(a.output,run(a.layer,json.loads(a.subject.read_text())["result"]))
