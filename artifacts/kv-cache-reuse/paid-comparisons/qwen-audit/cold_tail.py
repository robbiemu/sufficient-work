"""Descriptive comparison of cold joint bytes on the new 32-position Qwen panel.
Run from artifacts/kv-cache-reuse/li-k-search with assertions enabled.
"""
import csv
import json
from pathlib import Path


def quantile(values):
    # ceil(0.95 n), one-based
    return sorted(values)[(95*len(values)+99)//100-1]


def compare(pairs):
    cap=[x for x,y in pairs]
    full=[y for x,y in pairs]
    return {"pairs":len(pairs),"cap8_wins":sum(x<y for x,y in pairs),
            "ties":sum(x==y for x,y in pairs),
            "cap8_p95_B":quantile(cap),"append_p95_B":quantile(full),
            "cap8_sum_B":sum(cap),"append_sum_B":sum(full)}


def measure():
    with Path("seal-boundary/calls.csv").open() as f:
        rows=list(csv.DictReader(f))
    layers=(0,13,27)
    positions=list(range(16439,16455))+list(range(16567,16583))
    out={}
    assert len(rows)==192
    for kind in ("mass_1_over_40","RMS_value"):
        pairs={(int(r["position"]),int(r["layer"])):(int(r["cap8"]),int(r["append_complete_blocks"]))
               for r in rows if r["criterion"]==kind}
        assert len(pairs)==96
        grouped=[tuple(map(sum,zip(*(pairs[p,l] for l in layers)))) for p in positions]
        out[kind]=dict(layer_calls=compare(list(pairs.values())),three_layers_per_position=compare(grouped))
    return out


if __name__=="__main__":
    print(json.dumps(measure(),indent=2))
