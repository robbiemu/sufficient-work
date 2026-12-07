"""Find the actual paired-p95 receipts and decompose their extra KV bytes."""
from collections import defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path
import sys


def delta(a,b):
    keys=set(a)|set(b)
    categories={
        "exact_key_read": {"key_read"},
        "synopsis_read": {"synopsis_read"},
        "synopsis_publication": {"synopsis_write"},
        "value_read": {"value_read"},
        "static_summary_read": {"static_read"},
        "routing_and_region_scratch": {"router_order","regional_aggregates","regional_priority_and_mask"},
        "fallback": {"static_retry","fallback_read"},
        "append_and_seal": {k for k in keys if k.startswith(("seal_","append_","cold_"))},
    }
    categories["value_selection_scratch"] = keys-set().union(*categories.values())
    parts={name:sum(a.get(k,0)-b.get(k,0) for k in subset) for name,subset in categories.items()}
    assert sum(parts.values())==sum(a.values())-sum(b.values())
    return parts


def main():
    run,original,output = map(Path,sys.argv[1:])
    cells=defaultdict(list)
    for p in sorted(run.glob("*.json")):
        if p.name=="run.json":
            continue
        case=json.loads(p.read_bytes())
        path=original/(case["id"]+".json.gz")
        base=json.loads(gzip.decompress(path.read_bytes()))
        matching={(r["group"],r["offset"]):r["arms"]["static"] for r in base["rows"]}
        for r in case["rows"]:
            if r["group"]!=1:
                continue
            control=matching[1,r["offset"]]
            assert r["static_bytes"]==control["bytes"]
            pieces=delta(r["paid"]["bill"],control["bill"])
            row={"id":case["id"],"offset":r["offset"],"phase":r["phase"],
                 "closed":r["paid"]["closed_pages"],"candidates":r["paid"].get("candidates",0),
                 "joint_raw_B":1024*r["rows"],"delta_B":sum(pieces.values()),"delta_parts_B":pieces}
            assert row["delta_B"]==r["paid"]["bytes"]-r["static_bytes"]
            for k in ("all",case["workload"],f'{case["workload"]}/{case["context"]}'):
                cells[k].append(row)
    result={}
    for key,rows in sorted(cells.items()):
        result[key]={}
        for label,subset in (("all",rows),("warm",[r for r in rows if r["phase"]=="warm"])):
            n=len(subset)
            metric=lambda r:Fraction(r["delta_B"],r["joint_raw_B"])
            rank=sorted(subset,key=metric)
            row=rank[(95*n+99)//100-1]
            result[key][label]={"paired_p95_pp":float(100*metric(row)),"receipt":row,
                                "number_of_positive_deltas":sum(v["delta_B"]>0 for v in subset),
                                "total_parts_B":{k:sum(v["delta_parts_B"][k] for v in subset)
                                                  for k in row["delta_parts_B"]}}
    output.write_text(json.dumps(result,indent=2)+"\n")
    for key,cell in result.items():
        hit=cell["all"]["receipt"]
        print(key,round(cell["all"]["paired_p95_pp"],6),hit["id"],hit["offset"],hit["phase"],hit["closed"],hit["delta_parts_B"])


if __name__=="__main__":
    main()
