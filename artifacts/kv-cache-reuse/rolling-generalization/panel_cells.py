"""Per-history stack traffic on all fixed-length calls and strictly before first stop."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import json
from pathlib import Path
from report import data, extent, ranks


def score(case, receipts, stop, policy):
    offsets=[i for i in receipts[0]["offsets"] if i<stop]
    result=dict(visible_generation_steps=stop,offsets=offsets,stack_calls=len(offsets))
    if not offsets:
        return dict(result,complete_B=0,candidate_B=0,delta_B=0,negative_p95_layers=[])
    stacks=defaultdict(Counter)
    layer_rows=defaultdict(list)
    history_peaks=defaultdict(Counter)
    bills={a:Counter() for a in ("complete",policy)}
    counts=Counter()
    errors,upper=[],[]
    for x in receipts:
        assert x["case"]==case["id"] and x["query_positions"]==case["query_positions"]
        assert x["arms"]==[policy] and x["manifest_sha256"]==case["manifest_sha256"]
        lgroup=defaultdict(Counter)
        for row in x["rows"]:
            i=row["offset"]
            if i>=stop:continue
            c=row["arms"]["complete"]
            a=row["arms"][policy]
            for name in ("complete",policy):bills[name].update(row["arms"][name]["bill"])
            for accumulator in (lgroup[i],stacks[(i,row["phase"])]):
                accumulator.update(raw=512*(row["position"]+1),delta=a["bytes"]-c["bytes"],base=c["bytes"],paid=a["bytes"])
            counts.update(group_calls=1,eligible=a["eligible_refinements"],omitted_tiles=a["omitted_refinements"],
                          omitted_bytes=a["omitted_B"],fallbacks=int(a["fallback"]),uncertified=int(a["terminal_uncertified"] is not None),
                          complete_fallbacks=int(c["fallback"]),complete_uncertified=int(c["terminal_uncertified"] is not None))
            upper.extend(a.get("bound",[]))
            errors.extend(a.get("observed",[]))
        assert len(lgroup)==len(offsets)
        layer_rows[x["layer"]]=list(lgroup.values())
        # The two arms see exactly the same uncompacted warm appends.
        for name in bills:
            bills[name]["unmeasured_append_write"]+=(stop-len(offsets))*x["groups"]*512
        for wire in x["wire"]:
            for phase in wire["capacity_states"]:
                if phase["first"]>=stop:continue
                last=min(phase["last"],stop-1)
                for name in bills:
                    history_peaks[last][name]+=phase["capacity_at_last"][name]-(phase["last"]-last)*512
    totals={k:sum(v.values()) for k,v in bills.items()}
    for kind in ("cold","seal","warm","all"):
        subset=[r for (_,phase),r in stacks.items() if kind=="all" or phase==kind]
        if subset:result[kind]=ranks(subset)
    result.update(complete_B=totals["complete"],candidate_B=totals[policy],delta_B=totals[policy]-totals["complete"],
                  delta_pct_complete=100*(totals[policy]-totals["complete"])/totals["complete"],
                  bills={k:dict(sorted(v.items())) for k,v in bills.items()},counts=counts,
                  negative_p95_layers=[l for l,rows in sorted(layer_rows.items()) if ranks(rows)["paired_p95_B"]<0],
                  peak_stack_capacity_B={name:max(s[name] for s in history_peaks.values()) for name in bills},
                  peak_stack_extra_B=max(s[policy]-s["complete"] for s in history_peaks.values()),
                  emitted_heads=len(upper),upper=extent(upper),observed=extent(errors),
                  limit_minus_bound=extent([.05-u for u in upper]),
                  bound_minus_observed=extent([u-e for u,e in zip(upper,errors,strict=True)]))
    assert result["all"]["delta_B"]==result["delta_B"]
    return result


def main():
    parser=ArgumentParser(description=__doc__)
    for name in ("capture","receipts","freeze","output"):
        parser.add_argument(name,type=Path)
    args=parser.parse_args()
    plan=json.loads(args.freeze.read_bytes())
    from hashlib import sha256
    histories={}
    for cell in plan["cells"]:
        model,workload,context=cell["id"].split("-")
        manifest=args.capture/"raw"/model/f"{workload}-{context}"/"manifest.json"
        if not manifest.is_file():continue
        mb=manifest.read_bytes()
        case=json.loads(mb)
        case["manifest_sha256"]=sha256(mb).hexdigest()
        paths=sorted(args.receipts.glob(f'{cell["id"]}-L*.json.gz'))
        if len(paths)!=case["layers"]:continue
        receipts=[data(p) for p in paths]
        assert [r["layer"] for r in receipts]==list(range(case["layers"]))
        assert all(r["source_sha256"]==plan["reader_sha256"] and r["offsets"]==cell["offsets"] for r in receipts)
        fields=("model","model_key","nominal_context","workload","first_eos_offset","pre_eos_call_count","stop_token_offsets",
                "extrapolates_configured_max","config_max_position_embeddings","layers","kv_heads","query_heads")
        rec={name:case[name] for name in fields}
        steps=len(case["query_positions"])
        rec["all"]=score(case,receipts,steps,plan["policy"])
        rec["pre_first_stop"]=(score(case,receipts,case["pre_eos_call_count"],plan["policy"])
                               if case["pre_eos_call_count"]!=steps else rec["all"])
        histories[cell["id"]]=rec
    common={}
    for model in ("qwen2","qwen3","smollm3"):
        for ctx in (16384,32768,65536):
            pg=histories.get(f"{model}-pg19-{ctx}")
            ru=histories.get(f"{model}-ruler-{ctx}")
            if pg and ru:
                common[f"{model}-{ctx}"]={key:sorted(set(pg[key]["negative_p95_layers"]) & set(ru[key]["negative_p95_layers"]))
                                         for key in ("all","pre_first_stop")}
    output=dict(model_context_workload_histories=histories,both_workload_negative_p95_layers=common,
                planned_histories=len(plan["cells"]),complete_histories=len(histories))
    args.output.write_text(json.dumps(output,sort_keys=True,indent=2,allow_nan=False)+"\n")
    for case,r in histories.items():
        f,p=r["all"],r["pre_first_stop"]
        print(case, f["delta_B"],f["all"]["paired_p95_B"],f["counts"]["uncertified"],r["first_eos_offset"],
              p["stack_calls"],p.get("all",{}).get("paired_p95_B"))


if __name__=="__main__":
    main()
