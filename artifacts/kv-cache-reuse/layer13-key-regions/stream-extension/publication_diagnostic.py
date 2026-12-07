"""Counterfactual transfer tails with publication charges removed."""
from fractions import Fraction as F
from collections import defaultdict
import json
from pathlib import Path
import sys


def q95(numbers):
    return float(100*sorted(numbers)[(95*len(numbers)+99)//100-1])


def main():
    source, target = map(Path,sys.argv[1:])
    cells=defaultdict(list)
    for p in sorted(source.glob("*.json")):
        if p.name=="run.json":
            continue
        d=json.loads(p.read_bytes())
        for r in d["rows"]:
            if r["group"]!=1:
                continue
            arm=r["paid"]
            den=1024*r["rows"]
            delta=arm["bytes"]-r["static_bytes"]
            initial=r["phase"]!="warm"
            a=F(delta,den)
            b=F(delta-arm.get("synopsis_write",0),den)
            c=F(0) if initial else a
            for label in ("all",d["workload"],f'{d["workload"]}/{d["context"]}'):
                cells[label].append((a,b,c,initial))
    table={}
    for label,rows in sorted(cells.items()):
        a,b,c,initial=zip(*rows)
        table[label]=dict(
            paired_measured_pp=q95(a), paired_free_publication_pp=q95(b),
            paired_zero_cold_and_seal_pp=q95(c), paired_warm_only_pp=q95([v for v,i in zip(a,initial) if not i]),
            layer_invocations=len(a), warm_layer_invocations=sum(not i for i in initial),
        )
    target.write_text(json.dumps(table,indent=2)+"\n")
    print(json.dumps(table,indent=2))


if __name__=="__main__":
    main()
