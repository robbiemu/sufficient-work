"""Bind the two exact one-state formats and the fixed numerical examples.

Use native_prices.py replay for the matrix inequalities. This is a census
of the recorded scalar endpoints and payloads, not a substitute for replay.
"""
from collections import Counter
from pathlib import Path
import argparse
import json

import native_prices as price
import format_summary as fmt

EXAMPLES = set(range(14))|{101,157}


def census(root):
    collect = {k:{} for k in price.KEYS}
    timing = Counter()
    path = root/"native-sample.json"
    samples = json.loads(path.read_bytes())
    fmt.check_pins(samples["code"])
    assert set(samples["rows"])==set(map(str,EXAMPLES))
    assert set(samples["inputs"])=={"0","12","14","22"}
    timing.update(sample_total=samples["seconds"],sample_setup=samples["setup"])
    records,inputs,test = {},{},{}
    for j in price.T.ORDER:
        src,gram,info,_,_,receipt,pin = price.read(root,j,"exact")
        inputs[j] = dict(clip=info["clip"],gram=info["gram"],receipt=pin)
        timing["generation"] += receipt["seconds"]
        if str(j) in samples["inputs"]:
            p = samples["inputs"][str(j)]
            assert p["clip"]==info["clip"] and p["gram"]==info["gram"]
            timing["read"] += p["read"]
        for k,row in src["rows"].items():
            i = row["pos"]
            assert gram["data"][k]["pos"]==i and i not in records
            records[i] = dict(name=k,layer=j)
            for label in price.KEYS:
                case = price.native.screen(row["lattice"],label)
                entry = receipt["results"][k][label]
                assert entry["format"]==case and case["shift_bits"]==0 and case["states"]==1
                trial = entry["trial"]
                collect[label][i] = fmt.record(row,case,trial)
                timing[label+"_estimate"] += trial["estimate_seconds"]
                timing[label+"_exact"] += trial["exact_seconds"]
                if label=="cubic" and i in EXAMPLES:
                    z = samples["rows"][str(i)]
                    timing["reconstruction"] += z["sample_time"]
                    timing["regenerate"] += z["proof_time"]
                    for cost in ("assemble","decode","table"):
                        timing[cost] += z["result"].get(cost,0)
                    s = fmt.sample(samples,k,row,j,case,trial,True)
                    fixed = z["result"].get("fixed")
                    if fixed is not None:
                        assert len(fixed)==2 and min(fixed)>=0
                        s.update(all_plus=max(fixed),all_plus_pair=fixed)
                    test[i] = s
            assert collect["cubic"][i]["word"]<=collect["flat"][i]["word"]
    assert sorted(records)==list(range(168)) and set(test)==EXAMPLES
    ok = [x for x in test.values() if x["valid"]]
    stats = dict(valid=len(ok),n=len(test),
        first_try=sum(x["trial_counts"]==[1,1] for x in ok),
        all_plus_fail=sorted(i for i,x in test.items() if (x.get("all_plus") or 0)>1),
        realized_fail=sorted(x["i"] for x in ok if max(x["realized"])>.25),
        invalid=sorted(i for i,x in test.items() if not x["valid"]))
    for k in ("error","pair_error","inner","outer"):
        stats[k] = max((r[k] for r in ok),default=None)
    return dict(rows=collect,maps=records,summary={k:fmt.groups(v) for k,v in collect.items()},
                samples=test,sample_summary=stats,timing=dict(timing),sample_digest=fmt.digest(path),
                inputs=inputs,code=info["code"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root",type=Path)
    ap.add_argument("out",type=Path)
    a = ap.parse_args()
    z = census(a.root)
    raw = (json.dumps(z,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()
    if a.out.exists():
        assert a.out.read_bytes()==raw
    else:
        with a.out.open("xb") as h:
            h.write(raw)
    print(fmt.digest(a.out))
    for k,v in z["summary"].items():
        g = v["all"]
        print(k,g["screen"],g["verdict"],g["minimax"],g["worst"],g["gap"],g["missed"],g["bits"])
    print(z["sample_summary"])
    print(z["timing"])


if __name__=="__main__":
    main()
