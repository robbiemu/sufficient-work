"""Reconcile each guard, packet fingerprint, paired phase and common search."""
import argparse
from collections import Counter,defaultdict
from hashlib import sha256
import gzip
import json
from math import isclose
from pathlib import Path
from statistics import median

HERE=Path(__file__).resolve().parent
ORDER=(0,12,*(i for i in range(24) if i not in (0,12)))
METHOD=("compact","repair")
if not __debug__:
    raise RuntimeError("Assertions are required")


def read(path):
    raw=path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix==".gz" else raw),sha256(raw).hexdigest()


def aggregate(items):
    result={}
    for name in METHOD:
        phase=Counter()
        actual=Counter()
        original=Counter()
        checked=0
        credit=0
        for item in items:
            u=item[name]
            phase.update(u["seconds"])
            actual[u["actual"]]+=1
            phase["search"]+=item["search"]
            phase["inter_method"]+=u["cross_check_s"]
            phase["census"]+=u.get("census_s",0.)
            checked+=int(u["cache_miss"])
            if u["extra"]:
                x=u["extra"]
                original.update(x["seconds"])
                a,b,k=x["dense_shape"]
                original["dense_macs"]+=a*b*k
                original["repairs"]+=x["repair_products"]
                credit+=x["activation_split"]+x["weight_split"]
        phase["combined"]=phase["total"]+phase["search"]
        result[name]=dict(actual=dict(actual),seconds=dict(phase),target=dict(original),
                          split_s=credit,miss=checked)
    baseline,challenger=[result[name]["seconds"]["combined"] for name in METHOD]
    speed=[(r["compact"]["seconds"]["total"]+r["search"])/(r["repair"]["seconds"]["total"]+r["search"])
           for r in items]
    result.update(n=len(items),reduction=1-challenger/baseline,median_ratio=median(speed),
                  faster=sum(t>1 for t in speed))
    return result


def audit(root):
    build,build_pin=read(root/"repair"/"build.json")
    kernels,_=read(root/"kernel-build.json")
    for k,v in build["code"].items():
        assert sha256((HERE/k).read_bytes()).hexdigest()==v
    records=[]
    cases={}
    clocks={}
    for j in ORDER:
        old,pin=read(root/"clipping"/f"layer-{j:02}.json.gz")
        new,digest=read(root/"repair"/f"measure-{j:02}.json.gz")
        assert new["clip"]==pin and new["number"]==j==old["number"]
        code=new["code"]
        assert code["build"]==build_pin and code["tiles"]==kernels["binary"]
        assert all(code[k]==v for k,v in build["code"].items())
        assert all(k in build["code"] or k in ("build","tiles") or old["code"][k]==v
                   for k,v in code.items())
        assert len(old["rows"])==7 and old["rows"].keys()==new["rows"].keys()
        clocks[j]=dict(inputs=pin,receipt=digest,**{k:new[k] for k in ("read","peak","through","setup")})
        seen=[set(),set()]
        for k,r in sorted(new["rows"].items(),key=lambda item:item[1]["pos"]):
            i=r["pos"]
            v=old["rows"][k]
            assert v["pos"]==i==len(cases)
            assert v["shape"]==r["shape"] and v["bank"]==r["bank"]
            m,d=r["shape"]
            b=v["check"]
            assert r["match"]==dict(product=b["product"],table=b["table"],packets=b["packets"]["hashes"])
            price,stamp=read(root/"curves"/f"solve-{i:03}.json.gz")
            assert price["inputs"]["source"]==pin and price["inputs"]["table"]==b["table"]
            assert price["inputs"]["name"]==k and price["inputs"]["pos"]==i
            assert price["search_s"]>0 and len(r["passes"])==2
            for turn,p in enumerate(r["passes"]):
                assert tuple(a["method"] for a in p)==(METHOD if (turn+i)%2==0 else METHOD[::-1])
                methods={a["method"]:a for a in p}
                counts=None
                for name,u in methods.items():
                    s=u["seconds"]
                    assert min(s.values())>=0 and isclose(s["through"]+s["direct_check"],s["total"],
                                                            abs_tol=1e-10)
                    assert isclose(sum(v for k,v in s.items() if k not in ("through","total")),
                                   s["total"],abs_tol=1e-10)
                    if u["actual"]=="fallback":
                        assert u["extra"] is None and s["rejected"]>0
                        assert u["cache_miss"] and b["arithmetic"]["exact_gemms"]>4
                        continue
                    assert u["cache_miss"]==(r["bank"] not in seen[turn])
                    z=u["extra"]
                    assert z["unit"]==b["unit"] and z["width"]==b["arithmetic"]["digit_bits"]
                    a,c=z["trailing"]
                    w,x=z["rows"]
                    assert w<=a<=w*d and x<=c<=x*d
                    if counts is not None:
                        assert counts==(a,c,w,x)
                    counts=(a,c,w,x)
                    go=name=="repair" and 128*a+m*c<=m*d
                    assert u["actual"]==z["used"]==("repair" if go else "compact")
                    assert z["dense_shape"]==([m,64,d] if go else [m+w,64+x,d])
                    assert z["repair_products"]==(128*a+m*c if go else 0)
                    assert sum(z["seconds"].values())<=s["original"]+1e-10
                    assert z["weight_split"]<=s["weight"] and z["activation_split"]<=s["activation"]
                assert (methods["compact"]["actual"]=="fallback")==(
                        methods["repair"]["actual"]=="fallback")
                seen[turn].add(r["bank"])
                records.append(dict(i=i,turn=turn,search=price["search_s"],**methods))
                item=dict(name=k,shape=r["shape"],actual=methods["repair"]["actual"],layer=j,
                          search=stamp,counts=counts)
                if not turn:
                    cases[i]=item
                else:
                    assert cases[i]==item
        assert len(seen[0])==4 and seen[0]==seen[1]
    assert len(cases)==168 and len(records)==672//2
    result={}
    for title,items in (("development",[r for r in records if r["i"]<14]),
                        ("comparison",[r for r in records if r["i"]>=14])):
        result[title]={}
        groups=result[title]
        for stage in (0,1,"all"):
            groups[str(stage)]=aggregate([r for r in items if stage in ("all",r["turn"])])
        for shape in sorted({tuple(cases[r["i"]]["shape"]) for r in items}):
            data=[r for r in items if tuple(cases[r["i"]]["shape"])==shape]
            groups[str(shape)]=aggregate(data)
        for route in ("repair","compact","fallback"):
            data=[r for r in items if r["repair"]["actual"]==route]
            if data:
                groups[route]=aggregate(data)
    return dict(results=result,build=build_pin,cases=cases,layers=clocks)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("root",type=Path)
    ap.add_argument("out",type=Path)
    a=ap.parse_args()
    z=audit(a.root)
    data=(json.dumps(z,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()
    if a.out.exists():
        assert a.out.read_bytes()==data
    else:
        with a.out.open("xb") as f:
            f.write(data)
    for tag,part in z["results"].items():
        for k,u in part.items():
            print(tag,k,u["n"],u["faster"],*[round(u[j]["seconds"]["combined"],6) for j in METHOD],
                  round(100*u["reduction"],3))
    print("comparison compact or fallback",[(k,v["actual"]) for k,v in z["cases"].items()
                                             if v["actual"]!="repair" and k>=14])


if __name__=="__main__":
    main()
