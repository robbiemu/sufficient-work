"""Match the older static-selective reader to the rolling reader on the same offsets."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import gzip
import json

from rolling_summary import p95


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def compare(rolling, collections):
    seen = set()
    cells = defaultdict(list)
    by_case = defaultdict(int)
    for source in collections:
        for path in sorted(source.glob("*.json.gz")):
            match = rolling / path.name
            if not match.exists():
                continue
            assert path.name not in seen
            seen.add(path.name)
            old = load(path)
            new = load(match)
            assert old["source"]["capture_npz_sha256"] == new["source"]["capture_sha256"]
            key_for = lambda r: (r["offset"],r["group"])
            matched = {key_for(r):r for r in new["rows"]}
            offsets = defaultdict(list)
            for reference in old["rows"]:
                r = matched[key_for(reference)]
                assert all(r[k] == reference[k] for k in ("phase","rows","sealed","offset","group"))
                s = reference["arms"]["static"]
                assert max(s["bound"]) <= .05 and max(r["rolling"]["bound"]) <= .05
                offsets[r["offset"]].append((r["rows"],r["rolling"]["bytes"],s["bytes"],r["phase"]))
            source = new["source"]
            for readings in offsets.values():
                assert len(readings)==2 and readings[0][0]==readings[1][0]
                raw = 1024*readings[0][0]
                delta = sum(rolling_B-static_B for _,rolling_B,static_B,_ in readings)
                phase = readings[0][3]
                layer,workload,case = source["layer"],source["workload"],source["id"]
                for cell in ("all",str(layer),f"{layer}/{workload}"):
                    cells[cell].append((delta,raw,phase))
                by_case[case,layer] += delta
    result = {}
    for name, points in cells.items():
        warm = [r for r in points if r[2]=="warm"]
        result[name] = dict(
            calls=len(points),warm=len(warm),wins=sum(d<0 for d,_,_ in points),
            delta_B=sum(d for d,_,_ in points),
            paired_p95_pp=100*float(p95([Fraction(d,n) for d,n,_ in points])),
            warm_p95_pp=100*float(p95([Fraction(d,n) for d,n,_ in warm])),
        )
    return dict(panels=result,case_layer_bytes=[dict(case=k[0],layer=k[1],delta_B=v)
                                               for k,v in sorted(by_case.items())])


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("rolling",type=Path)
    cli.add_argument("receipt",type=Path)
    cli.add_argument("controls",type=Path,nargs="+")
    a = cli.parse_args()
    report = compare(a.rolling,a.controls)
    a.receipt.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    cells=report["panels"]
    choices=sorted(int(k) for k in cells if k.isdigit())
    both = [k for k in choices if all(cells.get(f"{k}/{w}",dict(paired_p95_pp=1))["paired_p95_pp"]<0
                                     for w in ("pg19","ruler"))]
    print(cells["all"])
    print("Layers with matched calls:",len(choices))
    print("Lower paired p95 on both workloads:",len(both),both)
    print("Traffic savings by individual history-layer:",sum(x["delta_B"]<0 for x in report["case_layer_bytes"]),
          "of",len(report["case_layer_bytes"]))


if __name__=="__main__":
    main()
