"""Matched parameter states on fixed loss panels. No additional gradient calls."""
import argparse
from hashlib import sha256
from pathlib import Path
from statistics import median
import json
import numpy as np
import policy as p
import attention as att
from evaluate import emit, poll

BRANCHES = ("head","attention45")
LABELS = ("raw","mean","center")
PINS = {"trajectory":"pythia.json","late":"late.json"}


def energy(g):
    w = g[:,:64,:64]
    raw = w.diagonal(axis1=1,axis2=2).mean(1)
    mean = w.mean((1,2))
    center = raw-mean
    assert min(mean) >= 0 and min(center) >= 0
    return {s:y.tolist() for s,y in zip(LABELS,(raw,mean,center))}


def signature(item):
    return [item["proxy_order"],
            {k:[v[i] for i in ("approved","sample","good","wrong","full")]
             for k,v in item["decision"].items()}]


def lite(item,refs):
    a = item["targets"].copy()
    assert a["cos"] is not None
    d = item["decision"]
    keys = d["kendall"]["sample"]
    a["sub"] = p.inversions(*[[i for i in r if i in keys]
                               for r in (item["proxy_order"],refs)])
    assert (a["sub"]<=48)==d["kendall"]["approved"]
    a["order"] = item["proxy_order"]
    a["gates"] = {k:[v[i] for i in ("approved","good","wrong","full")] for k,v in d.items()}
    return a


def aggregate(rows,idx,loss,q):
    tags = [u+str(i)+"-"+loss for i in idx for u in p.CORPORA]
    sample = [rows[k] for k in tags]
    out = {}
    for name in LABELS+("query",):
        a = np.asarray([v[name] if name!="query" else v[q][name] for v in sample])
        b = np.stack([a[:,0], a[:,11]+a[:,13], a.sum(1)],axis=1)
        assert np.all(b>0)
        out[name] = dict(absolute=np.median(b,axis=0).tolist(),
                         fraction=np.median(b[:,:2]/b[:,2:],axis=0).tolist())
    for name in BRANCHES:
        b = [r[q][name] for r in sample]
        counts = {k:[sum(t) for t in zip(*(u["gates"][k] for u in b))] for k in p.BUDGET}
        out[name] = dict(gates=counts, n=len(b),
            medians=[median(v[k] for v in b) for k in ("tau","overlap","cos","raw")],
            sample_le_48_49_51=[sum(x["sub"]<=t for x in b) for t in (48,49,51)])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("base",type=Path)
    ap.add_argument("plans",type=Path)
    ap.add_argument("output",type=Path)
    ap.add_argument("--primary",default="grams")
    a = ap.parse_args()
    draws = json.loads((a.plans/"draws.json").read_bytes())
    data = {}
    compared = {}
    for kind,file in PINS.items():
        states = json.loads((a.plans/file).read_bytes())
        for name,pin in states.items():
            extra = kind=="late"
            idx = (2,) if extra else (2,3)
            folder = a.base/kind
            old = None if extra else json.loads((folder/(name+".json")).read_bytes())["rows"]
            rows = {}
            for key,loss in p.tasks(idx[-1]+1)[16:]:
                poll()
                stem = key+"-"+loss
                f = folder/(name+"-"+stem+".json.gz")
                z,g = p.read(f)
                assert z["key"]==key and z["loss"]==loss and z["ids"]==list(range(68))
                assert z["stop"] is None and z["checkpoint"]["pin"]==pin
                for k,d in z["code"].items():
                    if k.endswith(".json"):
                        assert sha256((a.plans/k).read_bytes()).hexdigest()==d
                if name=="step143000":
                    orig,h = p.read(a.base/a.primary/(stem+".json.gz"))
                    assert z["checkpoint"]["diffs_from_primary"]=={}
                    compared[stem] = dict(loss=z["losses"]==orig["losses"],
                                          grams=bool(np.array_equal(g,h)))
                row = energy(g)
                for q in p.QUERIES:
                    tag = stem+"-"+q
                    t = att.compare(g,q,draws[tag])
                    order = p.order(p.score(g.sum(0),q))
                    n = 1 if q=="single" else 4
                    e = g[:,64:64+n,64:64+n].mean((1,2))
                    row[q] = dict(query=e.tolist(),full=order)
                    for m in BRANCHES:
                        row[q][m] = lite(t[m],order)
                        if old:
                            assert old[tag]["full_order"]==order
                            assert signature(t[m])==signature(old[tag][m])
                row["sha256"] = sha256(f.read_bytes()).hexdigest()
                rows[stem] = row
            cohorts = {"matched":(2,)}
            if not extra:
                cohorts.update(original=idx)
            sums = {kind2+"-"+l+"-"+q:aggregate(rows,ix,l,q)
                    for kind2,ix in cohorts.items() for l in p.LOSSES for q in p.QUERIES}
            data[name] = dict(rows=rows, summary=sums, pin=pin)
    assert len(data)==11 and len(compared)==16
    emit(a.output,dict(states=data, last=compared, groups=p.GROUPS,
                       gates=["approved","good","wrong","full_rows"],
                       energy=["head","attention4+5","total"], medians=["tau","overlap","cos","raw"]))


if __name__=="__main__":
    assert __debug__
    main()
