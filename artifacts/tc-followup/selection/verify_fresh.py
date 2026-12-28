"""Replay prospective 90% policy, sampled keys and complete resident clocks."""
import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
import energy_policy as ep
from evaluate import emit, poll
import policy as p
import transfer_policy as tp
from verify_transfer import provenance, verify_decisions

KINDS=("bool","math","extract","same")
PLANS=Path(__file__).resolve().parents[1]/"plans"


def check_preparation(root):
    pins=json.loads((PLANS/"fresh.json").read_bytes())
    data=json.loads((root/"fresh-inputs.json").read_bytes())
    assert set(data["panels"])==set(KINDS)
    fields={}
    for key in KINDS:
        u=data["panels"][key]
        assert 1<=u["distinct"]<=68 and len(u["rows"])==68
        rows=u["rows"]
        for i,n in [(0,64),(64,4)]:
            name="train" if i==0 else "test" if key=="math" else "validation"
            m=u["counts"][name]
            assert m["chosen"]==n and 0<=m["repeat"]+m["invalid"]<=m["total"]-n
            ids=[z[0] for z in rows[i:i+n]]
            assert len(set(ids))==len(ids) and all(0<=j<m["total"] for j in ids)
            order=lambda j:(sha256(f"tc-final-depth-v1|{key}|{name}|{j}".encode()).digest(),j)
            assert ids==sorted(ids,key=order)
            assert ids[-1]==sorted(range(m["total"]),key=order)[m["repeat"]+m["invalid"]+n-1]
        for _,x,a,y,b in rows:
            assert 1<=x<=48 and 1<=y<=12 and a>=0 and b>=0
            assert not a or x==48
            assert not b or y==12
        fields[key]=dict(distinct=u["distinct"],excluded=sum(v["invalid"]+v["repeat"]
                for v in u["counts"].values()),inputs=sum(a>0 for _,x,a,y,b in rows),
                responses=sum(b>0 for _,x,a,y,b in rows),sha256=u["sha256"])
    assert len(pins)==4
    return fields


def verify_explicit(z,g):
    c=z["audit"]
    if z["key"]!="bool":
        assert c is None
        return None
    ids=c["ids"]
    assert ids==[0,1,16,63,64,65,66,67] and [z["losses"][j] for j in ids]==c["losses"]
    obs=g[:,ids,:][:,:,ids]
    direct=np.empty_like(obs)
    t=np.triu_indices(len(ids))
    direct[:,*t]=direct[:,t[1],t[0]]=c["direct"]
    out={}
    for method,idx in dict(full=list(range(len(g))),**tp.indices((len(g)-3)//2)).items():
        a,b=obs[idx].sum(0),direct[idx].sum(0)
        d=np.diag(a)
        out[method]=float(np.max(abs(a-b)/np.sqrt(d[:,None]*d[None,:])))
        assert np.isclose(out[method],c["errors"][method]["all"],atol=1e-13,rtol=1e-12)
    return out


def timing(rec,g,plan,outcome):
    assert rec["label"]==rec["method"]
    proposed=rec["label"]=="policy"
    info=outcome["info"]
    chosen=outcome["methods"]["chosen"]
    depth=info["selected_depth"] if proposed else info["layers"]
    c=ep.choices(g,"single",False)[0]["chosen"] if proposed else None
    ids=c if c is not None else []
    trial=plan["single"][:32] if ids else []
    good=bool(ids) and chosen["pilot"]
    assert rec["depth"]==depth and rec["selected"]==[p.GROUPS[j] for j in ids]
    assert np.allclose(info["energy"],rec["energy"],rtol=1e-9,atol=1e-13)
    assert rec["sample"]==trial and rec["pilot"]==good
    assert rec["discord"]==(chosen["inversions"] if ids else None)
    full=p.score(g.sum(0),"single")
    proxy=p.score(g[ids].sum(0),"single") if ids else None
    observed={}
    errors=[]
    for name,expected,subset in [("full",full,trial if good else list(range(64))),
                                 ("proxy",proxy,list(range(64)) if good else trial)]:
        vals={int(k):v for k,v in rec[name].items()}
        assert set(vals)==set(subset)
        observed[name]=vals
        if not subset:
            continue
        assert p.order(vals,subset)==p.order(expected,subset)
        errors.extend(abs(vals[j]-expected[j]) for j in subset)
    assert max(errors)<1e-8
    if trial:
        u=p.inversions(*(p.order(observed[j],trial) for j in ("full","proxy")))
        assert u==rec["discord"] and (u<=48)==good
    assert rec["order"]==p.order(observed["proxy" if good else "full"])==p.order(proxy if good else full)
    assert 0<=rec["draw"]<rec["setup"]<rec["cost"] and (rec["draw"]>0)==proposed
    return dict(seconds=rec["cost"],setup=rec["setup"],draw=rec["draw"],full=len(observed["full"]),
                scores=len(errors),chosen=depth,released=good,max_error=float(max(errors)),
                full_keys=observed["full"])


def audit(root,model,plans):
    p.GROUPS=tp.labels(tp.MODELS[model])
    folder=root/"fresh"
    decisions={q:{} for q in p.QUERIES}
    timings=[]
    inputs={}
    explicit={}
    totals=Counter()

    def source(z,path,key,action,label):
        assert (z["key"],z["model"],z["action"],z["label"])==(key,model,action,label)
        provenance(root,z["code"])
        inputs[path.name]=sha256(path.read_bytes()).hexdigest()

    for i,key in enumerate(KINDS):
        poll()
        path=folder/f"{model}-{key}-reference-reference.json.gz"
        rec,g=p.read(path)
        source(rec,path,key,"reference","reference")
        assert rec["ids"]==list(range(68)) and len(rec["losses"])==68
        totals.update(rec["seconds"])
        u=verify_explicit(rec,g)
        if u:
            explicit[key]=u
        for q in p.QUERIES:
            draw=plans[key][q]
            assert sorted(draw)==list(range(64))
            z=ep.measure(g,q,draw[:32],False)
            verify_decisions(rec["requests"][q],z)
            decisions[q][key]=z
        for action in ("first","second"):
            methods=["full","policy"]
            if (i%2==1)!=(action=="second"):
                methods.reverse()
            both={}
            for label in methods:
                path=folder/f"{model}-{key}-{action}-{label}.json.gz"
                t=json.loads(gzip.decompress(path.read_bytes()))
                source(t,path,key,action,label)
                both[label]=timing(t,g,plans[key],decisions["single"][key])
            direct=both["full"].pop("full_keys")
            selected=both["policy"].pop("full_keys")
            assert all(selected[j]==direct[j] for j in selected)
            timings.append(dict(key=key,rotation=action,order=methods,
                                faster=both["policy"]["seconds"]<both["full"]["seconds"],**both))
    clocks={}
    for action in ("first","second","all"):
        subset=[s for s in timings if action in ("all",s["rotation"])]
        clocks[action]=dict(n=len(subset),faster=sum(x["faster"] for x in subset),
            approved=sum(x["policy"]["released"] for x in subset),
            max_error=max(z[k]["max_error"] for z in subset for k in ("full","policy")),
            **{k:{t:sum(x[k][t] for x in subset) for t in ("seconds","draw","setup","full","scores")}
               for k in ("full","policy")})
    return dict(clocks=clocks,timings=timings,inputs=inputs,explicit=explicit,reference=dict(totals),
                rows=decisions,summary={q:ep.summarize(list(r.values())) for q,r in decisions.items()})


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("root",type=Path)
    ap.add_argument("out",type=Path)
    ap.add_argument("--models",nargs="+",default=list(tp.MODELS))
    a=ap.parse_args()
    a.out.mkdir(exist_ok=True,parents=True)
    draws=json.loads((PLANS/"fresh-draws.json").read_bytes())
    panels=check_preparation(a.root)
    for model in a.models:
        data=audit(a.root,model,draws)
        data["panels"]=panels
        emit(a.out/f"fresh-{model}.json",data)
        print(model,data["clocks"]["all"],data["explicit"])
        for q in p.QUERIES:
            for k,z in data["rows"][q].items():
                u=z["methods"]["chosen"]
                v=u["target"]
                print(q,k,z["info"]["selected_depth"],u["inversions"],u["pilot"],
                      v["m"],v["overlap"],v["cos"],z["methods"]["head"]["target"]["m"])


if __name__=="__main__":
    assert __debug__
    main()
