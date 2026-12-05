"""Summarize frozen controls and post-freeze virtual forecast sensitivity."""
from collections import defaultdict
import gzip
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parent
ADAPTIVE=("stream/mask3","eager/mask3","full/mask3","stream/repair1","stream/repair3")
COSTS=("resident","amortized","sealing","spill")


def open_rows(name):
    plain = ROOT / name
    if plain.exists():
        return plain.open()
    return gzip.open(ROOT / (name + ".gz"), mode="rt")


def load(stem, sensitivity):
    rows=[json.loads(s) for s in open_rows(stem + ".jsonl")]
    for suffix in sensitivity:
        extra=[json.loads(s) for s in open_rows(stem + "-" + suffix + ".jsonl")]
        assert len(rows)==len(extra)
        for a,b in zip(rows,extra):
            assert a["id"]==b["id"]
            for key,value in b["policy"].items():
                if key in a["policy"]:
                    assert a["policy"][key]["open_order_sha"]==value["open_order_sha"]
                    assert a["policy"][key]["amortized"]==value["amortized"]
                a["policy"][key]=value
    output=defaultdict(list)
    for r in rows:
        workload=r["id"][0].split("-")[0]
        length=r["id"][0].split("-")[-1]
        output["/".join((workload,length))].append(r)
    output["all"]=rows
    return output


def static(name):
    return name in ("fixed","once","once2") or "/v" in name or "/dry" in name


def compute(sensitivity):
    result={}
    for fmt in ("7","8"):
        screen=load("s"+fmt,sensitivity)
        for tier,panel in (("screen",screen),("heldout",load("h"+fmt,sensitivity))):
            for cell,evaluation in panel.items():
                guide=screen[cell.split("/")[0]+"/32768"] if cell!="all" else screen[cell]
                assert len(evaluation)>0
                fixed=[k for k in evaluation[0]["policy"] if static(k)]
                chosen={k:min(fixed,key=lambda p:sum(r["policy"][p][k] for r in guide)) for k in COSTS}
                dense=sum(r["dense_append_stop"] for r in evaluation)
                packed=sum(r["packed_append_stop"] for r in evaluation)
                bucket=dict(groups=len(evaluation),dense=dense,packed=packed,fixed_forecast=chosen,selectors={})
                extras=("prefix/mask3",) if "prefix" in sensitivity else ()
                for label in (*ADAPTIVE,*extras,*dict.fromkeys(chosen.values())):
                    pol=[r["policy"][label] for r in evaluation]
                    total=lambda k:sum(r[k] for r in pol)
                    counters=lambda k:sum(r["ledger"].get(k,0) for r in pol)
                    out=dict(opens=total("opens"),refreshes=total("refresh"),repairs=total("repairs"),
                             max_bound=max(r["bound"] for r in pol),raw_open_bytes=counters("exact_open_bytes"),
                             retirement_pages=counters("retirement_pages"),invalidated=counters("invalidated"),
                             reactivations=counters("reactivation_full"),coeff_read_bytes=counters("rank_coeff_bytes"),
                             sort_bytes=counters("sort_access_bytes"),winner_scan_bytes=counters("winner_scan_bytes"),
                             score_winner_write_bytes=counters("score_winner_write_bytes"))
                    for cost,baseline in chosen.items():
                        win_raw,win_pack=[],[]
                        total_bytes=total(cost)
                        chosen_bytes=sum(r["policy"][baseline][cost] for r in evaluation)
                        for row,p in zip(evaluation,pol):
                            f,m=min((row["policy"][x][cost],x) for x in fixed)
                            if p[cost]<min(f,row["dense_append_stop"]):
                                e=dict(id=row["id"],i=row["i"],best_fixed=m,fixed_bytes=f,actual=p[cost],
                                       opens=p["opens"],fixed_opens=row["policy"][m]["opens"])
                                win_raw.append(e)
                                if p[cost]<row["packed_append_stop"]:
                                    win_pack.append(e)
                        out[cost]=dict(bytes=total_bytes,raw_percent=100*total_bytes/dense,
                                       packed_percent=100*total_bytes/packed,
                                       delta_screen_fixed=total_bytes-chosen_bytes,
                                       paired_raw=win_raw,paired_packed=win_pack)
                    bucket["selectors"][label]=out
                result["/".join((fmt,tier,cell))]=bucket
    return result


if __name__=="__main__":
    print(json.dumps(dict(frozen=compute(()),sensitivity=compute(("sense",)),prefix=compute(("sense","prefix"))),indent=2,allow_nan=False))
