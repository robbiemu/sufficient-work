"""Pair the two groups before ranking and preserve the construction bill."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path


def p95(values):
    return sorted(values)[(95*len(values)+99)//100-1]


def summaries(paths):
    pools=defaultdict(list)
    controls=0
    for path in paths:
        with gzip.open(path,"rt") as f:
            doc=json.load(f)
        source=doc["source"]
        controls+=doc["physical_controls"]
        pairs=defaultdict(dict)
        for r in doc["rows"]:
            pairs[r["offset"]][r["group"]]=r
        labels=("all",source["workload"],f'{source["workload"]}/{source["context"]}',f'case/{source["id"]}')
        for offset,group in pairs.items():
            a,b=group[0],group[1]
            assert len(group)==2 and (a["rows"],a["phase"],a["sealed"])==(b["rows"],b["phase"],b["sealed"])
            assert set(a["arms"])==set(b["arms"])
            for nm in a["arms"]:
                ga,gb=a["arms"][nm],b["arms"][nm]
                bill=Counter(ga["bill"])
                bill.update(gb["bill"])
                n=ga["bytes"]+gb["bytes"]
                assert sum(bill.values())==n
                item={"id":source["id"],"offset":offset,"layer":source["layer"],"phase":a["phase"],
                      "dense_bytes":a["rows"]*1024,"model_KV_bytes":n,"bill":bill,
                      "max_bound":max(*ga["bound"],*gb["bound"]),"max_observed":max(*ga["observed"],*gb["observed"]),
                      "retry":int(ga["fallback"])+int(gb["fallback"]),"sealed":a["sealed"],
                      "unqueried_append_bytes":doc["unseen_append_bytes_equal_in_all_arms"] if offset==0 else 0}
                for label in labels:
                    pools[source["layer"],label,nm].append(item)
    summary={}
    for (layer,label,nm),rows in sorted(pools.items()):
        if nm=="static":
            continue
        local=summary.setdefault(f"{layer:02}",{}).setdefault(label,{}).setdefault(nm,{})
        assert list((r["id"],r["offset"]) for r in rows)==list((r["id"],r["offset"]) for r in pools[layer,label,"static"])
        for phase in ("all","warm","cold","seal"):
            comps=[(c,s) for c,s in zip(rows,pools[layer,label,"static"]) if phase=="all" or s["phase"]==phase]
            if not comps:
                continue
            diff=Counter()
            lives=Counter()
            cmax=smax=cobs=sobs=0.
            cretry=sretry=0
            deltas=[]
            static=[]
            complete=[]
            for c,s in comps:
                diff.update(s["bill"])
                diff.subtract(c["bill"])
                delta=s["model_KV_bytes"]-c["model_KV_bytes"]
                raw=s["dense_bytes"]
                lives[s["id"]]+=delta
                deltas.append(Fraction(100*delta,raw))
                static.append(Fraction(100*s["model_KV_bytes"],raw))
                complete.append(Fraction(100*c["model_KV_bytes"],raw))
                cmax,smax=max(cmax,c["max_bound"]),max(smax,s["max_bound"])
                cobs,sobs=max(cobs,c["max_observed"]),max(sobs,s["max_observed"])
                cretry,sretry=cretry+c["retry"],sretry+s["retry"]
            assert sum(diff.values())==sum(lives.values())
            unqueried=sum(s["unqueried_append_bytes"] for c,s in comps)
            ctotal=sum(c["model_KV_bytes"] for c,s in comps)+unqueried
            stotal=sum(s["model_KV_bytes"] for c,s in comps)+unqueried
            item=dict(calls=len(comps),wins=sum(d<0 for d in deltas),ties=sum(d==0 for d in deltas),
                      paired_p95_pp=float(p95(deltas)), min_pp=float(min(deltas)), max_pp=float(max(deltas)),
                      static_p95_pct=float(p95(static)),complete_p95_pct=float(p95(complete)),
                      difference_B=sum(lives.values()), ratio_total=stotal/ctotal,
                      static_total_B=stotal,complete_total_B=ctotal,unqueried_equal_append_bytes=unqueried,
                      phase_difference_bytes=dict(sorted(diff.items())),history_deltas=dict(lives),
                      max_bound={"static":smax,"complete":cmax},max_realized={"static":sobs,"complete":cobs},
                      retries={"static":sretry,"complete":cretry})
            local[phase]=item
    return {"physical_controls":controls,"layers":summary}


def orient(summary):
    for nm in ("complete_0.045","complete_0.049"):
        all_stats=[]
        print(nm)
        for layer,labels in sorted(summary["layers"].items()):
            if nm not in labels["all"]: continue
            rows=[labels[name][nm] for name in ("all","pg19","ruler") if name in labels]
            tags=[f'{r["all"]["paired_p95_pp"]:+7.3f}/{r["warm"]["paired_p95_pp"]:+7.3f}' for r in rows]
            overall=rows[0]["all"]
            print(layer,f'{overall["wins"]:3d}/{overall["calls"]:3d}',f'{overall["difference_B"]/1.e6:+7.2f}',
                  *tags)
            all_stats.append((layer,rows))
        if not all_stats:
            continue
        for phase in ("all","warm"):
            seen=[(i,rows) for i,rows in all_stats if len(rows)==3]
            p95win=[i for i,rs in seen if all(row[phase]["paired_p95_pp"]<0 for row in rs[1:])]
            pooled=[i for i,rows in all_stats if rows[0][phase]["paired_p95_pp"]<0]
            print(phase,"pooled p95 wins",len(pooled),pooled,"both workloads",len(p95win),p95win)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("receipts",type=Path)
    ap.add_argument("summary",type=Path)
    args=ap.parse_args()
    summary=summaries(sorted(args.receipts.glob("*.json.gz")))
    args.summary.write_text(json.dumps(summary,indent=2,sort_keys=True)+"\n")
    orient(summary)


if __name__=="__main__":
    main()
