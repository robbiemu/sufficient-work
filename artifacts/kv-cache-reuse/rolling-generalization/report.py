"""Aggregate fully paired cold-line and emitted-vector receipts by history, phase and layer."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path


def quantile(samples, numerator, denominator=100):
    if not samples:
        return None
    return sorted(samples)[(len(samples)*numerator+denominator-1)//denominator-1]


def ranks(rows):
    vals = [r["delta"] for r in rows]
    relative = [Fraction(r["delta"],r["raw"]) for r in rows]
    return dict(calls=len(rows),wins=sum(v<0 for v in vals),ties=sum(v==0 for v in vals),
                delta_B=sum(vals),paired_p50_B=quantile(vals,50),paired_p95_B=quantile(vals,95),
                paired_p95_pp_dense=100*float(quantile(relative,95)),max_delta_B=max(vals))


def extent(values):
    if not values: return None
    return dict(min=min(values),median=quantile(values,50),p95=quantile(values,95),max=max(values))


def data(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def report(directory):
    files=sorted(directory.glob("*.json.gz"))
    arms=None
    cases={}
    ledgers=defaultdict(Counter)
    budgets=defaultdict(Counter)
    uncertified=defaultdict(list)
    perhead={arm:defaultdict(list) for arm in ("upper","observed","bound_minus_observed","limit_minus_bound")}
    stack=defaultdict(list)
    layer=defaultdict(list)
    capacity=defaultdict(Counter)
    group_peak=Counter()
    sources=set()
    checksums={}
    for path in files:
        x=data(path)
        sources.add(x["source_sha256"])
        checksums[path.name]=sha256(path.read_bytes()).hexdigest()
        members=("complete",*x["arms"])
        if arms is None: arms=members
        assert arms==members
        case,layer_id=x["case"],x["layer"]
        rec=cases.setdefault(case,dict(model=x["model"],workload=x["workload"],nominal_context=x["nominal_context"],
                groups=x["groups"],sharing_heads=x["sharing_heads"],steps=len(x["query_positions"]),offsets=x["offsets"],
                query_positions=[x["query_positions"][0],x["query_positions"][-1]],layers=[],manifest_sha256=x["manifest_sha256"]))
        assert layer_id not in rec["layers"] and rec["offsets"]==x["offsets"]
        rec["layers"].append(layer_id)
        for arm in members:
            ledgers[arm]["unmeasured_append_write"]+=x["unmeasured_append_B"]
        for wire in x["wire"]:
            for state in wire["capacity_states"]:
                for arm,amount in state["capacity_at_last"].items():
                    capacity[(case,state["last"])][arm]+=amount
                    group_peak[arm]=max(group_peak[arm],amount)
        measured=defaultdict(list)
        for row in x["rows"]:
            assert all(row["arms"][a]["bytes"]==sum(row["arms"][a]["bill"].values()) for a in members)
            measured[row["offset"]].append(row)
            for arm,a in row["arms"].items():
                ledgers[arm].update(a["bill"])
                budgets[arm].update(group_calls=1,fallbacks=int(a["fallback"]),exact_retries=int(a["exact_score_retry"]),
                    omitted_tiles=a["omitted_refinements"],omitted_bytes=a["omitted_B"],eligible_tiles=a["eligible_refinements"])
                if a["terminal_uncertified"] is not None:
                    uncertified[arm].append([case,layer_id,row["offset"],row["group"],a["terminal_uncertified"]])
                    continue
                assert all(o<=u<=.05 for o,u in zip(a["observed"],a["bound"],strict=True))
                perhead["upper"][arm].extend(a["bound"])
                perhead["observed"][arm].extend(a["observed"])
                perhead["bound_minus_observed"][arm].extend(u-o for u,o in zip(a["bound"],a["observed"],strict=True))
                perhead["limit_minus_bound"][arm].extend(.05-u for u in a["bound"])
        for ix,rs in measured.items():
            assert len(rs)==x["groups"] and len({r["phase"] for r in rs})==1
            for arm in members:
                total=sum(r["arms"][arm]["bytes"] for r in rs)
                control=sum(r["arms"]["complete"]["bytes"] for r in rs)
                point=dict(raw=x["groups"]*512*(rs[0]["position"]+1),delta=total-control,phase=rs[0]["phase"],
                           case=case,layer=layer_id,offset=ix)
                stack[(arm,case,ix)].append(point)
                layer[arm].append(point)
    assert files and len(sources)==1
    summary=dict(cases=cases,source_sha256=next(iter(sources)),ledger_set_sha256=sha256(
        "".join(f"{v}  {k}\n" for k,v in sorted(checksums.items())).encode()).hexdigest(),arms={})
    for rec in cases.values():rec["layers"].sort()
    for arm in arms:
        strata=defaultdict(list)
        for (a,case,ix),rows in stack.items():
            if a!=arm:continue
            rec=cases[case]
            assert len(rows)==len(rec["layers"])
            point=dict(raw=sum(r["raw"] for r in rows),delta=sum(r["delta"] for r in rows))
            phase=rows[0]["phase"]
            base=f'{rec["model"]}/{rec["nominal_context"]}/{rec["workload"]}'
            for label in ("all",f"phase/{phase}",f"workload/{rec['workload']}",f"case/{case}",
                          f"case/{case}/{phase}",f"cell/{base}",f"cell/{base}/{phase}"):
                strata[label].append(point)
        layer_strata=defaultdict(list)
        for r in layer[arm]:
            m=cases[r["case"]]
            layer_strata[f'{m["model"]}/{m["nominal_context"]}/{m["workload"]}/{r["layer"]}'].append(r)
        report_arm=dict(total_B=sum(ledgers[arm].values()),delta_vs_complete_B=sum(ledgers[arm].values())-sum(ledgers["complete"].values()),
                        ledger=dict(sorted(ledgers[arm].items())),counts=budgets[arm],terminal_uncertified=uncertified[arm],
                        head={k:extent(bank[arm]) for k,bank in perhead.items()},emitted_heads=len(perhead["upper"][arm]),
                        stack={k:ranks(v) for k,v in sorted(strata.items())},
                        layer={k:ranks(v) for k,v in sorted(layer_strata.items())},
                        peak_group_capacity_B=group_peak[arm],peak_stack_capacity_B=max(s[arm] for s in capacity.values()),
                        peak_stack_extra_vs_complete_B=max(s[arm]-s["complete"] for s in capacity.values()),
                        history_peak_stack_capacity_B={case:max(s[arm] for (c,_),s in capacity.items() if c==case) for case in cases})
        summary["arms"][arm]=report_arm
    allowed=[a for a in arms if a!="complete" and not uncertified[a]]
    def key(arm):
        s=summary["arms"][arm]
        return (s["total_B"],max(v["paired_p95_B"] for k,v in s["stack"].items() if k.startswith("workload/")),arm)
    summary["lowest_cost_certified_policy"]=min(allowed,key=key) if allowed else None
    return summary


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("receipts",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    result=report(args.receipts)
    args.output.write_text(json.dumps(result,sort_keys=True,indent=2,allow_nan=False)+"\n")
    for arm,a in result["arms"].items():
        print(arm,a["total_B"],a["delta_vs_complete_B"],a["counts"]["omitted_tiles"],a["counts"]["omitted_bytes"],
              a["counts"]["fallbacks"],len(a["terminal_uncertified"]),a["stack"]["all"]["paired_p95_B"],flush=True)
