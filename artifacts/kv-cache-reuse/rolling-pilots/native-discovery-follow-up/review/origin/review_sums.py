import json
from pathlib import Path
import math, statistics
import sys
def load(x): return json.loads(Path(x).read_bytes())
base=load(sys.argv[1]+"/paid.json"); oldv=load(sys.argv[1]+"/verification.json")["rows"]; comp=load(sys.argv[1]+"/summary.json")["rows"]
new=load(sys.argv[2]+"/paid.json")["cases"][0]; newv=load(sys.argv[2]+"/verification.json")["cases"][0]["rows"]
assert len(new["rows"])==len(base["rows"])==len(comp)==len(newv)==22
assert new["archive_sha256"]==base["archive_sha256"]
assert new["publication"]==[{k:v for k,v in s.items() if k!="value_norm_write_B"} for s in base["publication"]]
def stats(x):
    return {"sum":sum(x),"p95":sorted(x)[math.ceil(.95*len(x))-1],"max":max(x),"median":statistics.median(x),"min":min(x)}
for x,y,v,w,cm in zip(base["rows"],new["rows"],oldv,newv,comp,strict=True):
    assert x["offset"]==y["offset"]==v["offset"]==w["offset"]==cm["offset"]
    assert y["stops"]==x["stops"]
    assert y["emitted_FP32_le_hex"]==x["emitted_FP32_le_hex"]
    assert y["resident_K"]==x["resident_K"] and y["norm_B"]==x["norm_B"]==128
    assert y["V_B"]==x["V_B"]==cm["signed_and_split_paid_V_B"]
    assert y["score_origin_rows"]==x["pivot"]==w["true_earliest_max"]
    assert y["origin_reads"]["fine_rows"]==0 and y["origin_pool_rows"]==1
    assert y["origin_reads"]["exact_rows"]==1+x["visible"]-x["pool"]
    assert v["transcript"]==w["transcript"] and v["shared_mark_sha256"]==w["shared_mark_sha256"]
    assert x["paid_K_B"]==cm["query_K_B"]["candidate"]
    assert y["paid_K_B"]==sum(y["ledger"].values())+sum(y["packed_exact_K_ledger"].values())
    assert cm["query_K_B"]["full"]==y["visible"]*256
    assert v["exact_K_row_IDs_sha256"]==w["exact_K_row_IDs_sha256"]
    assert v["directed_realized_RMS_billionths"]==w["directed_realized_RMS_billionths"]
    assert max(y["upper_RMS"])<=.05 and max(w["directed_realized_RMS_billionths"])<=5e7
    assert all(a<=b for a,b in zip(w["ordinary_unopened_fraction_directed"],w["ordinary"]["ordinary_upper"]))
rows=new["rows"]
q=[y["paid_K_B"] for y in rows]
res=dict(paid=stats(q),fine=stats([y["native_rows_with_fine_codes"] for y in rows]),old_to_new=stats([x["paid_K_B"]-y["paid_K_B"] for x,y in zip(base["rows"],rows,strict=True)]),full_fine=sum(y["pool"]==y["native_rows_with_fine_codes"] for y in rows),near_fine=sum(y["native_rows_with_fine_codes"]>=.999*y["pool"] for y in rows),exact_pool=stats([y["unique_pool_rows"] for y in rows]),origin_full=stats([y["origin_reads"]["K_B"] for y in rows]),max_ordinary_upper=stats([max(w["ordinary"]["ordinary_upper"]) for w in newv]),max_ordinary_realized=stats([max(w["ordinary_unopened_fraction_directed"]) for w in newv]),b0_learned_receipt=base["derived_paid_source_sha256"])
for name in ["signed","split","full","candidate"]:
    other=[r["query_K_B"][name] for r in comp]
    res[name]=dict(**stats(other),wins=sum(c<o for c,o in zip(q,other,strict=True)),ties=sum(c==o for c,o in zip(q,other,strict=True)),sum_query_margin=sum(other)-sum(q))
res["paid_KV_all"]=stats([y["paid_K_B"]+y["V_B"]+128 for y in rows])
res["total_query_fused_key_bytes"]=sum(q)+load(sys.argv[1]+"/summary.json")["lifecycle"]["costs"]["candidate"]["fused_K_publishing_B"]
Path(sys.argv[3]).write_text(json.dumps(res,indent=2,sort_keys=True)+"\n")
print(json.dumps(res,indent=1))
