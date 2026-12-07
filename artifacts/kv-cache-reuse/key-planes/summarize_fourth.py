#!/usr/bin/env python3
"""Independently recompute fourth-panel cost summaries from the per-group receipts."""
import argparse
from collections import Counter
import gzip
import json
import math
from pathlib import Path
import struct


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def select(mask, n):
    raw = bytes.fromhex(mask)
    assert len(raw) == (n+7)//8
    assert not int.from_bytes(raw,"little") >> n
    return {i for i in range(n) if raw[i//8] & (1 << (i%8))}


def pcts(seq):
    xs = sorted(seq)
    return dict(min=xs[0],median=xs[math.ceil(len(xs)*.5)-1],p95=xs[math.ceil(len(xs)*.95)-1],
                max=xs[-1],mean=sum(xs)/len(xs))


def audit(doc):
    for h in doc["histories"]:
        g0,g1 = h["key_and_value_formats"]
        stage = g1["stage"]
        mode,drop,record,classes,coarse,residual,page,mask = struct.unpack(
            "<BBHIIIIQ",bytes.fromhex(stage["stage_descriptor_hex"]))
        assert mode == stage["mode"] and drop==4 and record==40 and page==128
        assert stage["page_classes"]==3 and classes==stage["classes"]
        assert coarse==stage["coarse_bytes"] and residual==stage["complete_residual_bytes"]
        assert [i for i in range(64) if mask & (1 << i)]==stage["protected_planes"]
        assert len(stage["protected_planes"])==24
        n_pages = (classes+2)//3
        assert residual==128*n_pages
        for fmt in (g0,g1):
            exact = fmt["full"]
            assert exact["bytes"]==min(exact["complete_layout_bytes"].values())
            assert exact["bytes"]==exact["complete_layout_bytes"][str(exact["mode"])]
        for c in h["calls"]:
            assert c["dense_bytes"]==1024*c["n"]
            assert c["full"]["groups"][0]==c["staged"]["groups"][0]
            sg = c["staged"]["groups"][1]
            initial = select(sg["initial_page_mask"],n_pages)
            paid = select(sg["paid_page_mask"],n_pages)
            assert initial <= paid
            assert sg["all_pages"]==n_pages and sg["initial_pages"]==len(initial)
            assert sg["paid_pages"]==len(paid)
            assert sg["components"]["residual_keys"]==128*len(initial)
            assert sg["components"]["retry_keys"]==128*len(paid-initial)
            assert sg["components"]["coarse_keys"]==coarse
            assert sg["unopened_classes"]==classes-sum(min(3,classes-3*i) for i in paid)
            assert 0<=sg["unopened_repeating_classes"]<=sg["unopened_classes"]
            for name in ("full","staged"):
                costs = c[name]
                combined = Counter()
                keys = values = retries = 0
                for group,fmt in zip(costs["groups"],(g0,g1)):
                    parts = group["components"]
                    assert parts["header"]==128
                    assert all(0<=obs<=bound+1e-13 and 0<=bound<=.05
                               for obs,bound in zip(group["observed"],group["bound"]))
                    assert parts["values"]==group["initial_raw_value_bytes"]+group["initial_packed_value_bytes"]
                    assert parts["retry_values"]==group["retry_raw_value_bytes"]+group["retry_packed_value_bytes"]
                    assert parts["value_norms"]==fmt["value_norms"]
                    assert parts["exact_tail"]==512*(c["n"]-h["pool"])
                    if "keys" in parts:
                        assert parts["keys"]==fmt["full"]["bytes"]
                    keys += parts.get("keys",0)+parts.get("coarse_keys",0)+parts.get("residual_keys",0)+parts["retry_keys"]
                    values += parts["values"]+parts["retry_values"]
                    retries += parts["retry_keys"]+parts["retry_values"]
                    assert parts["values"]+parts["retry_values"]==group["total_value_bytes"]
                    combined.update(parts)
                assert combined["ids"]%2==0
                assert (costs["layer_bytes"],costs["key_bytes"],costs["value_bytes"],costs["retry_bytes"]) == (
                    sum(combined.values()) - 128 - combined["ids"]//2,keys,values,retries)
            assert c["staged"]["layer_bytes"]-c["full"]["layer_bytes"] == (
                c["staged"]["key_bytes"]-c["full"]["key_bytes"]+c["staged"]["value_bytes"]-c["full"]["value_bytes"])
        for method in ("full","staged"):
            a = h["aggregates"][method]
            assert sum(h["publication_writes"][method].values())==a["publication_bytes"]
            assert a["transcode_bytes"]==sum(h["source_read"].values())+a["publication_bytes"]
            assert a["cold_first_call_bytes"]==a["transcode_bytes"]+h["calls"][0][method]["layer_bytes"]
            assert a["transcode_and_warm_queries_bytes"]==a["transcode_bytes"]+sum(c[method]["layer_bytes"]
                                                                               for c in h["calls"])


def summarize(hs):
    calls = [c for h in hs for c in h["calls"]]
    warm = [c["staged"]["layer_bytes"]-c["full"]["layer_bytes"] for c in calls]
    key = [c["full"]["key_bytes"]-c["staged"]["key_bytes"] for c in calls]
    v = [c["staged"]["value_bytes"]-c["full"]["value_bytes"] for c in calls]
    cold = {}
    for name in ("publication_bytes","cold_first_call_bytes","transcode_and_warm_queries_bytes"):
        delta = [h["aggregates"]["staged"][name]-h["aggregates"]["full"][name] for h in hs]
        cold[name] = dict(total_delta=sum(delta),wins=sum(x<0 for x in delta),
            ties=sum(x==0 for x in delta),per_source=dict(zip((h["id"] for h in hs),delta)))
    staged = [c["staged"]["groups"][1] for c in calls]
    keys = [g["components"] for g in staged]
    return dict(histories=len(hs),calls=len(calls),wins=sum(x<0 for x in warm),
        ties=sum(x==0 for x in warm),losses=sum(x>0 for x in warm),
        own_p95_pct={method:pcts([100*c[method]["layer_bytes"]/c["dense_bytes"]
                       for c in calls])["p95"] for method in ("full","staged")},
        warm_delta_bytes=pcts(warm),paired_dense_pp=pcts([100*d/c["dense_bytes"] for d,c in zip(warm,calls)]),
        key_saving_bytes=pcts(key),value_extra_bytes=pcts(v),relative_warm_bytes={
          "median_pct":pcts([100*c["staged"]["layer_bytes"]/c["full"]["layer_bytes"] for c in calls])["median"]},
        direct_full_key_group0_bytes=pcts([c["full"]["groups"][0]["components"]["keys"] for c in calls]),
        direct_full_key_group1_bytes=pcts([c["full"]["groups"][1]["components"]["keys"] for c in calls]),
        staged_coarse_group1_key_bytes=pcts([k["coarse_keys"] for k in keys]),
        staged_residual_group1_key_bytes=pcts([k["residual_keys"] for k in keys]),
        group1_key_headroom_with_free_exact_mass_bytes=pcts([g["free_exact_mass_key_headroom"] for g in staged]),
        group1_unopened_classes=pcts([g["unopened_classes"] for g in staged]),
        group1_unopened_repeating_classes=pcts([g["unopened_repeating_classes"] for g in staged]),
        retry_calls={method:sum(c[method]["retry_bytes"]>0 for c in calls) for method in ("full","staged")},
        retry_bytes={method:sum(c[method]["retry_bytes"] for c in calls) for method in ("full","staged")},
        maximum_certified_error=max(max(g["bound"]) for c in calls for g in c["staged"]["groups"]),
        maximum_observed_error=max(max(g["observed"]) for c in calls for g in c["staged"]["groups"]),
        cold=cold)


def main(args):
    doc = load(args.input)
    audit(doc)
    if not doc["fixture"]:
        assert len(doc["histories"])==8
        assert doc["offsets"]==[0,9,18,27,36,45,54,63]
        for h in doc["histories"]:
            assert [c["offset"] for c in h["calls"]]==doc["offsets"]
    out = {"all":summarize(doc["histories"])}
    for w in sorted({h["workload"] for h in doc["histories"]}):
        out[w] = summarize([h for h in doc["histories"] if h["workload"]==w])
    out["per_history"] = {h["id"]:summarize([h]) for h in doc["histories"]}
    args.output.write_text(json.dumps(out,indent=2)+"\n")
    for w,m in out.items():
        if w=="per_history": continue
        print(w,m["wins"],"/",m["calls"],"paired p95 pp",round(m["paired_dense_pp"]["p95"],5),
              "median key/V",m["key_saving_bytes"]["median"],m["value_extra_bytes"]["median"],
              "cold/lifetime deltas",m["cold"]["cold_first_call_bytes"]["total_delta"],
              m["cold"]["transcode_and_warm_queries_bytes"]["total_delta"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    p.add_argument("output",type=Path)
    main(p.parse_args())
