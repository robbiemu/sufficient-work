#!/usr/bin/env python3
"""Aggregate the frozen group split from its measured development group receipts."""
import argparse
import gzip
import json
import math
from pathlib import Path


METHOD = "drop4-keep24-budget0.005"


def quantile(xs, fraction):
    return sorted(xs)[math.ceil(len(xs)*fraction)-1]


def summarize(histories):
    calls = []
    for h in histories:
        for c in h["calls"]:
            baseline = c["methods"]["full"]
            exact0, exact1 = baseline["groups"]
            stage1 = c["methods"][METHOD]["groups"][1]
            f, s = exact1["components"], stage1["components"]
            for same in ("ids","header","value_norms","exact_tail"):
                assert f[same]==s[same]
            id_bytes = f["ids"]
            whole = sum(exact0["components"].values())+sum(s.values())-128-id_bytes
            key_save = f["keys"]-s["coarse_keys"]-s["residual_keys"]
            value_extra = s["values"]-f["values"]
            delta = whole-baseline["layer_bytes"]
            assert delta==value_extra-key_save
            assert max(stage1["bound"])<=.05 and max(exact0["bound"])<=.05
            calls.append(dict(history=h["id"],offset=c["offset"],full=baseline["layer_bytes"],
                staged=whole,k_saved=key_save,extra_v=value_extra,delta=delta,delta_pp=100*delta/c["dense_bytes"]))
    ds = [d["delta"] for d in calls]
    return dict(calls=len(calls),wins=sum(d<0 for d in ds),ties=sum(d==0 for d in ds),
        paired_p95_pp=quantile([c["delta_pp"] for c in calls],.95),mean_delta_bytes=sum(ds)/len(ds),
        min_delta_bytes=min(ds),max_delta_bytes=max(ds),median_k_saved=quantile([c["k_saved"] for c in calls],.5),
        median_extra_v=quantile([c["extra_v"] for c in calls],.5),per_call=calls)


def main(args):
    doc=json.loads(gzip.decompress(args.input.read_bytes()))
    hs=doc["histories"]
    assert len(hs)==6 and sum(len(h["calls"]) for h in hs)==66
    for h in hs:
        for group in h["keys_by_group"]:
            paid=group["control_layout_keys"]
            assert group["full_comparator_keys"]==min(group["published_keys"],*[
                paid[f"drop{b}-keep0"] for b in range(1,5)])
    output={"all":summarize(hs)}
    for w in sorted({h["workload"] for h in hs}):
        output[w]=summarize([h for h in hs if h["workload"]==w])
    args.output.write_text(json.dumps(output,indent=2)+"\n")
    for w,row in output.items():
        print(w,row["wins"],"/",row["calls"],"p95 pp",round(row["paired_p95_pp"],5),
              "mean B",round(row["mean_delta_bytes"]))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    p.add_argument("output",type=Path)
    main(p.parse_args())
