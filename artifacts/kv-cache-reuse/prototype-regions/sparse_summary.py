"""Summarize the matched full-key versus regional-key selective-value control."""
import argparse
import gzip
import json
from pathlib import Path
from summarize import compare,load,sha,shares


def oracle_budgets(oracle,paid):
    actual={(h["id"],c["offset"]):c["methods"]["full"] for h in load(paid)["histories"] for c in h["calls"]}
    cohorts={}
    for h in load(oracle)["histories"]:
        for c in h["calls"]:
            reader=actual[h["id"],c["offset"]];g=reader["groups"]
            components=[x["components"] for x in g]
            # Full, free current class mass needs the same norm fields and
            # selected V payload as the actual full-key reader. It omits
            # the complete exact K banks and the one shared ID stream.
            key_budget=sum(x["keys"] for x in components)+components[0]["ids"]
            row=dict(dense=c["exact_dense_bytes"],paid=reader["layer_bytes"],
               free_class_mass_sparse_v=reader["layer_bytes"]-key_budget,class_summary_headroom=key_budget,
               free_all_stats_headroom=reader["layer_bytes"]-c["exact_tail_bytes"])
            for k,v in c["layouts"].items():
                for m,r in v.items():row[k+"_"+m]=r["layer_bytes"]
            for label in (h["workload"],f'{h["workload"]}-{h["context"]}'):
                cohorts.setdefault(label,[]).append(row)
    return {k:dict(class_summary_headroom_bytes=shares([x["class_summary_headroom"] for x in rows]),
        full_moment_oracle_headroom_bytes=shares([x["free_all_stats_headroom"] for x in rows]),
        paired={col:compare(rows,col,"paid","dense") for col in rows[0] if
            col.startswith(("chronological_","prototype_","free_class_mass_"))}) for k,rows in cohorts.items()}


def analyze(path,matched=None):
    data=load(path)
    selectors={}
    if matched:
        selectors={(h["id"],c["offset"]):c for h in load(matched)["histories"] for c in h["calls"]}
    observations={}
    exemplar=[]
    for h in data["histories"]:
        for call in h["calls"]:
            row=dict(dense=1024*call["n"])
            for mode,arm in call["methods"].items():
                row[mode]=arm["layer_bytes"]
                g=arm["groups"]
                for x in g:
                    assert x["group_bytes"]==sum(x["components"].values())
                    assert all(y<=u+1e-13 and u<=.05 for y,u in zip(x["observed"],x["bound"]))
                row[f"{mode}_v"]=sum(x["read_value_bytes"] for x in g)
                row[f"{mode}_max_bound"]=max(max(x["bound"]) for x in g)
                row[f"{mode}_max_observed"]=max(max(x["observed"]) for x in g)
                row[f"{mode}_selected_classes"]=sum(x["used_value_classes"] for x in g)
            if selectors:
                old=selectors[h["id"],call["offset"]]
                assert old["n"]==call["n"]
                row["all_values"]=old["methods"]["near_pairs"]["layer_bytes"]
                row["complete"]=old["complete_compressed_bytes"]
            delta=row["regional"]-row["full"]
            vdelta=row["regional_v"]-row["full_v"]
            exemplar.append(dict(id=h["id"],offset=call["offset"],net_extra=delta,extra_v=vdelta,
                key_route_and_other_diff=delta-vdelta,full_v=row["full_v"],regional_v=row["regional_v"],
                full=row["full"],regional=row["regional"]))
            observations.setdefault(h["workload"],[]).append(row)
    summary={}
    for name,rows in observations.items():
        checks=dict(matched=compare(rows,"regional","full","dense"),
            smallest_regional_excess=min(r["regional"]-r["full"] for r in rows),
            largest_regional_excess=max(r["regional"]-r["full"] for r in rows),
            excess_value_read_range=[min(r["regional_v"]-r["full_v"] for r in rows),max(r["regional_v"]-r["full_v"] for r in rows)],
            max_bounds={k:max(r[f"{k}_max_bound"] for r in rows) for k in ("regional","full")},
            max_observed={k:max(r[f"{k}_max_observed"] for r in rows) for k in ("regional","full")})
        if selectors:
            checks.update(full_key_sparse_v_vs_frozen_all_v=compare(rows,"full","all_values","dense"),
                          regional_sparse_v_vs_frozen_all_v=compare(rows,"regional","all_values","dense"))
        summary[name]=checks
    return dict(sha256=sha(path),cohorts=summary,smallest_gap=min(exemplar,key=lambda x:x["net_extra"]),
                largest_gap=max(exemplar,key=lambda x:x["net_extra"]))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("packet",type=Path)
    a=ap.parse_args().packet
    result=dict(development=analyze(a/"sparse-values.json.gz",a/"development.json.gz"),
        prior_transfer=analyze(a/"sparse-transfer.json.gz",a/"transfer.json.gz"),fresh=analyze(a/"sparse-fresh.json.gz"),
        budgets={f:analyze(a/f"frontier{f}.json.gz") for f in (".005",".015",".03",".045")},
        oracle_vs_full_key_sparse_values=oracle_budgets(a/"oracle.json.gz",a/"sparse-values.json.gz"))
    (a/"sparse-summary.json").write_text(json.dumps(result,indent=2)+"\n")

