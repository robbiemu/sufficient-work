"""Matched KV traffic by layer, workload and complete decoded invocation."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import gzip
import json


def p95(values):
    return sorted(values)[(95*len(values)+99)//100-1]


def stats(calls):
    d = [r["delta"] for r in calls]
    case = defaultdict(int)
    for r in calls:
        case[r["case"]] += r["delta"]
    return dict(calls=len(calls), histories=len(case),
                wins=sum(x<0 for x in d), lifetime_wins=sum(x<0 for x in case.values()),
                paid_B=sum(r["paid"] for r in calls), complete_B=sum(r["base"] for r in calls),
                delta_B=sum(d), phase_delta_B={phase:sum(r["delta"] for r in calls if r["phase"]==phase)
                                  for phase in ("cold","seal","warm")},
                paired_p95_B=p95(d), paired_p95_pp=100*float(p95([Fraction(r["delta"],r["raw"]) for r in calls])),
                paid_p95_pct=100*float(p95([Fraction(r["paid"],r["raw"]) for r in calls])),
                complete_p95_pct=100*float(p95([Fraction(r["base"],r["raw"]) for r in calls])),
                coarse_range=[min(r["coarse"] for r in calls),max(r["coarse"] for r in calls)],
                fallbacks=sum(r["retries"] for r in calls), maximum_output_bound=max(r["bound"] for r in calls),
                maximum_observed_error=max(r["observed"] for r in calls))


def summary(directory):
    grouped, full_invocations = defaultdict(list), defaultdict(list)
    seen = set()
    for path in sorted(directory.glob("*.json.gz")):
        source = json.loads(gzip.decompress(path.read_bytes()))
        case = source["source"]["id"]
        layer = source["source"]["layer"]
        workload = source["source"]["workload"]
        assert (case,layer) not in seen
        seen.add((case,layer))
        offsets = defaultdict(list)
        for row in source["rows"]:
            for arm in ("rolling","complete"):
                selected = row[arm]
                assert selected["bytes"]==sum(selected["bill"].values())
                assert all(0<=e<=b<=.05 for e,b in zip(selected["observed"],selected["bound"],strict=True))
            offsets[row["offset"]].append(row)
        for pos, rows in offsets.items():
            assert {r["group"] for r in rows}=={0,1}
            assert rows[0]["rows"]==rows[1]["rows"] and rows[0]["phase"]==rows[1]["phase"]
            base = sum(r["complete"]["bytes"] for r in rows)
            paid = sum(r["rolling"]["bytes"] for r in rows)
            point = dict(case=case,phase=rows[0]["phase"],raw=1024*rows[0]["rows"],base=base,
                         paid=paid,delta=paid-base,coarse=sum(r["rolling"]["coarse_tiles"] for r in rows),
                         retries=sum(r["rolling"]["retry"] for r in rows),
                         bound=max(max(r["rolling"]["bound"]) for r in rows),
                         observed=max(max(r["rolling"]["observed"]) for r in rows))
            for label in (str(layer),f"{layer}/{workload}",f"{layer}/{case}"):
                grouped[label].append(point)
            full_invocations[case,workload,pos].append(point)
    assert grouped
    completeness = sorted({len(p) for p in full_invocations.values()})
    stack = defaultdict(list)
    if len(completeness)==1:
        for (_,workload,_), per_layer in full_invocations.items():
            call = per_layer[0].copy()
            for key in ("raw","paid","base","delta","coarse","retries"):
                call[key] = sum(row[key] for row in per_layer)
            for key in ("bound","observed"):
                call[key] = max(row[key] for row in per_layer)
            stack[workload].append(call)
            stack["all"].append(call)
    return dict(layer={k:stats(v) for k,v in sorted(grouped.items())},
                warm={k:stats([r for r in v if r["phase"]=="warm"]) for k,v in sorted(grouped.items())
                      if any(r["phase"]=="warm" for r in v)},
                layers_per_decoding_call=completeness,
                stack={k:stats(v) for k,v in sorted(stack.items())})


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("summary_file",type=Path)
    args = parser.parse_args()
    report = summary(args.directory)
    args.summary_file.write_text(json.dumps(report,sort_keys=True,indent=2)+"\n")
    for k in sorted((k for k in report["layer"] if "/" not in k),key=int):
        s=report["layer"][k]
        cells=[(w,round(report["layer"][f"{k}/{w}"]["paired_p95_pp"],4)) for w in ("pg19","ruler")
               if f"{k}/{w}" in report["layer"]]
        print(k,s["calls"],s["wins"],s["delta_B"],round(s["paired_p95_pp"],4),cells,s["fallbacks"])
    for k,s in report["stack"].items():
        print("Stack",k,s)


if __name__=="__main__":
    main()
