"""Check identity, coverage and accounting of fixed-header receipts without matrix work.

This checks fields, recorded arithmetic endpoints, and the examples. Use the
separate rotated.py and finite_prices.py verifiers for the exact matrix proofs.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import json
from math import isclose,isfinite
from pathlib import Path
from statistics import median
import finite_prices as fp
import finite_shifts as fs
import rotated as rx
from summary import range3

HERE = Path(__file__).resolve().parent
NIGHT = HERE.parents[1]/"tc-overnight"
PATHS = [HERE,HERE.parent/"worker",HERE.parent/"plans",NIGHT/"shared",NIGHT/"checks",NIGHT/"t"]
if not __debug__:
    raise RuntimeError("Assertions required")


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def check_pins(d):
    for k,v in d.items():
        paths = [z/k for z in PATHS if (z/k).is_file()]
        assert len(paths)==1 and digest(paths[0])==v,k


def record(row,case,r):
    rx.valid.trial_schema(r,case)
    m = row["shape"][0]
    assert case["small"]==(case["payload"]<case["raw"]) and case["raw"]==1024*m
    assert case["sign_bits"]==m and case["payload"]==16+m+64*(4*m+512)+case.get("shift_bits",0)
    meta = row["lattice"]
    E = [w*F(2)**meta["exponent"] for w in meta["frobenius_sq"]]
    assert min(E)>0
    s2 = F(case["sigma2"])
    d = fs.header(case["word"])
    a = F(case.get("a","1"))
    assert F(case["step"])==d and s2==a*a*F(2*m,9)*d*d
    assert case["guaranteed"]==(4096*s2<=min(E))
    assert case["constant_exceeds"]==(256*s2>min(E))
    num = r["numeric"]
    cert = r["cert"]
    lo,hi = F(cert["lower"]),F(cert["upper"])
    assert 64*s2/min(E)<=lo<=hi
    verdict = "yes" if 4*hi<=1 else "no" if 4*lo>1 else "unknown"
    assert cert["resolved"]==verdict and cert["tight"]==(hi-lo<=F(1,100000))
    assert not case["guaranteed"] or 4*lo<=1
    w = num["price"]/(1<<42)
    relative = (w*num["losses"][0]+(1-w)*num["losses"][1])/(w*float(E[0])+(1-w)*float(E[1]))
    assert isclose(relative,num["relative"],rel_tol=1e-10,abs_tol=1e-14)
    assert float(lo)-1e-10<=relative<=float(hi)+1e-10
    for i in (0,1):
        assert isclose(num["losses"][i]/float(E[i]),num["ratios"][i],rel_tol=1e-10)
    equal = max(v/float(e) for v,e in zip(num["equal"],E,strict=True))
    return dict(screen=case["guaranteed"],word=case["word"],size=case["payload"],raw=case["raw"],
                small=case["small"],m=m,shift=case.get("shift_bits",0),price=w,binding=case["binding"],
                rank=num["rank"],low=float(lo),high=float(hi),gap=float(hi-lo),verdict=verdict,
                minimax=relative,equal=equal)


def sample(receipt,k,row,j,case,trial,finite):
    i = row["pos"]
    a = receipt["rows"][str(i)]
    assert j==a["layer"] and a["key"]==k and a["proof_time"]>0 and a["sample_time"]>0
    z = a["result"]
    if not z["valid"]:
        return dict(i=i,valid=False,reason=z.get("reason","test failure"))
    assert z["word"]==case["word"] and z["rank"]==trial["numeric"]["equal_rank"]
    for name in ("inner","outer"):
        v = z[name]
        assert 1<=len(v)<=32 and all(w>1 for w in v[:-1]) and 0<=v[-1]<=1
    err = max(abs(p/q-1) for p,q in zip(z["losses"],trial["numeric"]["equal"],strict=True))
    assert err<1e-8 and abs(sum(z["losses"])/(2*z["support"])-1)<1e-8
    assert all(0<=v<1e-8 for v in z["tests"].values())
    if finite:
        assert z["bits"]==case["payload"] and z["decode_errors"]==0
        assert min(z["assemble"],z["decode"])>=0
        loss = z["realized"]
        fixed = None
    else:
        for mode,extra in (("continuous",0),("finite",2048)):
            d = z[mode]
            assert d["bits"]==case["payload"]+extra and d["wrap_errors"]==0 and 0<=d["residual"]<1e-8
        loss = z["continuous"]["losses"]
        fixed = max(z["fixed"])
    assert len(loss)==2 and all(isfinite(v) and v>=0 for v in loss)
    meta = row["lattice"]
    E = [float(w*F(2)**meta["exponent"]) for w in meta["frobenius_sq"]]
    return dict(i=i,valid=True,outer=max(z["outer"][-1:]),inner=max(z["inner"][-1:]),
                trial_counts=[len(z[x]) for x in ("inner","outer")],
                error=max(z["tests"].values()),pair_error=err,all_plus=fixed,
                realized=[v/e for v,e in zip(loss,E,strict=True)])


def groups(a):
    out = {}
    for name,left,right in (("all",0,168),("development",0,14),("comparison",14,168)):
        group = {i:a[i] for i in range(left,right)}
        g = list(group.values())
        out[name] = dict(maps=len(g),screen=sum(x["screen"] for x in g),
            screen_fail=[i for i,x in group.items() if not x["screen"]],
            verdict=dict(Counter(t["verdict"] for t in g)),gap=max(t["gap"] for t in g),
            missed=[i for i,x in group.items() if x["verdict"]!="yes"],
            minimax=range3([x["minimax"] for x in g]),equal=range3([x["equal"] for x in g]),
            equal_meets=sum(x["equal"]<=.25 for x in g),rank=range3([x["rank"] for x in g]),
            price=range3([x["price"] for x in g]),worst=max(group,key=lambda i:group[i]["high"]),
            largest_upper=max(t["high"] for t in g),bits=sum(x["size"] for x in g),
            raw=sum(x["raw"] for x in g),small=sum(x["small"] for x in g),
            signs=sum(x["m"] for x in g),shifts=sum(x["shift"] for x in g))
    return out


def census(root,finite):
    fields = fp.KEYS if finite else ("rotated",)
    collect = {k:{} for k in fields}
    receipts = {}
    timing = Counter()
    test = {}
    inputs = {}
    path = root/("finite-sample.json" if finite else "rotation-sample.json")
    examples = json.loads(path.read_bytes())
    check_pins(examples["code"])
    assert set(examples["rows"])==set(map(str,range(14)))
    assert set(examples["inputs"])=={"0","12"}
    timing.update(sample_total=examples["seconds"],sample_setup=examples["setup"])
    for j in rx.T.ORDER:
        if finite:
            src,gram,seed,info = fp.data(root,j)
            receipt,pin = rx.T.load(root/f"finite-prices/finite-{j:02}.json.gz")
        else:
            src,gram,info = rx.load(root,j)
            receipt,pin = rx.T.load(root/f"rotated/bound-{j:02}.json.gz")
        assert receipt["inputs"]==info and receipt["seconds"]>0 and receipt["peak"]>0
        assert receipt["results"].keys()==src["rows"].keys()
        inputs[j] = dict(clip=info["clip"],gram=info["gram"],receipt=pin,seed=info.get("seed"))
        timing["generation"] += receipt["seconds"]
        if j in (0,12):
            p = examples["inputs"][str(j)]
            assert p["clip"]==info["clip"] and p["gram"]==info["gram"]
            timing["read"] += p["read"]
        for k,row in src["rows"].items():
            i = row["pos"]
            assert gram["data"][k]["pos"]==i and i not in receipts
            r = receipt["results"][k]
            receipts[i] = dict(name=k,layer=j)
            if finite:
                assert set(r["cases"])==set(fields)
                receipts[i]["same_header"] = r["same"]
                timing["subspace"] += r["setup"]
            for label in fields:
                if finite:
                    if label=="space":
                        case = fp.require(row["lattice"],r["envelope"])
                        if r["same"]:
                            assert case==r["cases"]["1"]["format"]
                            assert r["cases"]["space"]=={"use":"1"}
                            collect[label][i] = collect["1"][i]
                            continue
                        assert case["word"]<r["cases"]["1"]["format"]["word"]
                    else:
                        case = fs.screen(row["lattice"],int(label))
                    entry = r["cases"][label]
                else:
                    case = rx.rotation.screen(row["lattice"])
                    entry = r
                assert entry["format"]==case
                trial = entry["trial"]
                collect[label][i] = record(row,case,trial)
                timing[label+"_estimate"] += trial["estimate_seconds"]
                timing[label+"_exact"] += trial["exact_seconds"]
                if label==fields[0] and j in (0,12):
                    z = examples["rows"][str(i)]
                    timing["reconstruction"] += z["sample_time"]
                    timing["regenerate"] += z["proof_time"]
                    if finite:
                        timing["assemble"] += z["result"].get("assemble",0)
                        timing["decode"] += z["result"].get("decode",0)
                    test[i] = sample(examples,k,row,j,case,trial,finite)
    assert sorted(receipts)==list(range(168)) and sorted(test)==list(range(14))
    ok = [r for r in test.values() if r["valid"]]
    stats = dict(valid=len(ok),n=len(test),
                 first_try=sum(z["trial_counts"]==[1,1] for z in ok),
                 all_plus_fail=[z["i"] for z in ok if (z["all_plus"] or 0)>1],
                 realized_fail=[z["i"] for z in ok if max(z["realized"])>.25])
    for k in ("error","pair_error","inner","outer"):
        stats[k] = max((r[k] for r in ok),default=None)
    return dict(rows=collect,maps=receipts,summary={k:groups(v) for k,v in collect.items()},
                samples=test,sample_summary=stats,timing=dict(timing),sample_digest=digest(path),
                inputs=inputs,code=info["code"])


def main():
    p = argparse.ArgumentParser()
    p.add_argument("root",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--finite",action="store_true")
    a = p.parse_args()
    z = census(a.root,a.finite)
    raw = (json.dumps(z,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()
    if a.out.exists():
        assert a.out.read_bytes()==raw
    else:
        with a.out.open("xb") as h:
            h.write(raw)
    print(digest(a.out))
    for k,v in z["summary"].items():
        g = v["all"]
        print(k,g["screen"],g["verdict"],g["minimax"],g["worst"],g["gap"],g["missed"],g["bits"])
    if a.finite:
        print("smaller header",sum(not x["same_header"] for x in z["maps"].values()))
    print(z["sample_summary"])
    print(z["timing"])


if __name__=="__main__":
    main()
