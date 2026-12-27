"""Bind measured subjects, exact fixed-pair tests, numerical predictions and preselected depths.

Only numerical artifacts and pins. This code consumes no model or examples.
The measured reference sums groups in the same order as the acquired bank.
"""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from math import fsum,isclose,isfinite,sqrt
from pathlib import Path
from time import perf_counter
import argparse
import gzip
import json
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions required")
try:
    from night_guard import poll
except ImportError:
    def poll():
        pass


def sha(p):
    return sha256(p.read_bytes()).hexdigest()


def read(p):
    raw = p.read_bytes()
    return json.loads(gzip.decompress(raw) if p.suffix==".gz" else raw)


def exact_order(g,n):
    scores = []
    for i in range(64):
        a = sum(F(float(g[i,j])) for j in range(64,64+n))
        assert g[i,i]>0
        scores.append(a*abs(a)/F(float(g[i,i])))
    return sorted(range(64),key=lambda i:(-scores[i],i))


def inversions(a,b):
    pos = {z:i for i,z in enumerate(b)}
    return sum(pos[i]>pos[j] for k,i in enumerate(a) for j in a[k+1:])


def integer_gram(g):
    pairs = [[x.as_integer_ratio() for x in row] for row in g[:64,:64]]
    common = max(d for row in pairs for _,d in row)
    a = np.array([[n*(common//d) for n,d in row] for row in pairs],dtype=object)
    assert np.array_equal(a.T,a) and type(a[0,0]) is int
    return a


def bits(mask):
    return [i for i in range(64) if (mask>>i)&1]


def angles(m):
    # Center by expanding the submatrix sums against the sums on all rows.
    rows,total = m.sum(axis=1),m.sum()
    sets = {}
    def meta(key):
        if key not in sets:
            ids = bits(key)
            assert len(ids)==16
            a = m[ids,:].sum(axis=0)
            sets[key] = ids,sum(rows[ids]),a,sum(a[ids])
        return sets[key]
    def both(a,b):
        i,p,x,l = meta(a)
        j,q,_,r = meta(b)
        out = []
        for h in (1,0):
            X = 16*l+h*(total-8*p)
            Y = 16*r+h*(total-8*q)
            Z = 16*sum(x[j])+h*(total-4*(p+q))
            assert min(X,Y)>0 and Z*Z<=X*Y
            out += [Z/sqrt(X*Y),Z>=0 and 25*Z*Z>=16*X*Y]
        return out
    return both


def numerical(rec,g):
    a = rec["audit"]
    assert [z["index"] for z in a["control"]]==[0,60,64]
    assert len(a["partial"])==len(a["times"])==17 and len(a["layers"])==24
    assert all(z["count"]==4 for z in a["partial"])
    full = g.sum(0)
    err,block = [],[]
    for z in a["control"]:
        u = z["index"]
        assert len(z["values"])==4
        for d,row in enumerate(z["values"]):
            i = u+d
            assert len(row)==29
            denom = sqrt(full[u,u]*full[i,i])
            got = g[:,u,i]
            expected = [*row[:2],row[2]+row[3],*row[4:]]
            measured = [*got[:4],*map(sum,zip(got[4::2],got[5::2]))]
            err.append(abs(fsum(row)-full[u,i])/denom)
            block.append(max(abs(x-y) for x,y in zip(expected,measured,strict=True))/denom)
    # The acquisition used its Python version's built-in sum. Check
    # independently with fsum. Keep both values and the original cutoff.
    assert isclose(max(err),a["max_error"],abs_tol=2e-15) and max(block)==a["max_piece_error"]
    assert 0<=a["max_error"]<1e-9
    assert max(err+block)<1e-9
    cost = {k:a[k] for k in ("acquire","load","contract","front","bytes")}
    for k in ("write","check","model"):
        cost[k] = fsum(z[k] for z in a["times"])
    for k in ("reverse","forward","prepare","factors"):
        cost[k] = fsum(z[k] for z in a["partial"])
    return dict(reported=a["max_error"],direct=max(err),components=max(block),controls=len(err),peak=rec["peak"],cost=cost)


def case(g,d,query,draw,both):
    n = 1 if query=="single" else 4
    assert sorted(draw)==list(range(64))
    sample = set(draw[:32])
    ref = exact_order(g.sum(0),n)
    # Use the exact dyadics of the group tables here. Ignore only the cross
    # term when selecting depth. Keep it in the full reference.
    e = [sum(F(float(x)) for x in a[64:64+n,64:64+n].flat) if i!=2 else F(0)
         for i,a in enumerate(g)]
    assert min(e)>=0 and sum(e)>0
    def stack(layers):
        return [0,*range(52-2*layers,52)]
    depth = next((j for j in range(24) if 10*sum(e[i] for i in stack(j))>=9*sum(e)),24)
    assert depth==d["info"]["selected_depth"]
    mask = dict(full=None,head=[0],suffix=stack(8),attention=[0,48,50],
                chosen=stack(depth) if depth<24 else None)
    for label,m in mask.items():
        z = d["methods"][label]
        assert z["pre"]==("query" if m is None else None)
        a = ref if m is None else exact_order(g[m].sum(0),n)
        assert z["selected"]==a[:16] and z["reference"]==ref[:16]
        x = z["target"]
        assert x["m"]==inversions(a,ref) and x["overlap"]==len(set(a[:16])&set(ref[:16]))
        count = None if m is None else inversions([i for i in a if i in sample],
                                                  [i for i in ref if i in sample])
        assert z["inversions"]==count and z["pilot"]==(count is not None and count<=48)
        cosine,good,raw,r_ok = both(*[sum(1<<i for i in r[:16]) for r in (a,ref)])
        assert abs(x["cos"]-cosine)<1e-10 and abs(x["raw"]-raw)<1e-10
        assert good==(x["cos"]>=.8) and r_ok==(x["raw"]>=.8)
    return depth


def verify(root,script,pins):
    tables = ["qwen-rays.json.gz","energy-qwen.json","orientation-qwen.json"]
    rays,energy,orientation = [read(root/v) for v in tables]
    archive = read(script/"rays.json")
    draws = read(script/"query-policy-draws.json")
    assert sha(script/"rays.json")=="b989f8f565820657b635c3923eba33661e13580693722657f842673c4f4c3b10"
    assert sha(script/"query-policy-draws.json")=="c9efcc48f90f6aac5193e79528e30ac3d1fd4dda8832c4c569351e45464e86a2"
    rows,totals,clocks = {},Counter(),Counter()
    errors = []
    assert len(rays["data"])==len(archive)==len(draws)==26
    for i,item in enumerate(rays["data"]):
        poll()
        name = f"final-{i:02}"
        path = root/"qwen"/(name+".json.gz")
        rec = read(path)
        assert sha(path)==item["sha256"]
        assert rec["idx"]==item["idx"]==i==archive[i]["idx"]
        assert rec["subject"]==item["subject"]==pins["subjects"][i]==archive[i]["subject"]
        assert rec["ids"]==pins["training"][i] and rec["validation"]==pins["four"][i]
        if i==0:
            code = rec["code"]
            assert set(code)=={"night_data.py","night_guard.py","night_score.py","one_cpu.sh",
                               "qwen-pins.json","qwen.py","recover_qwen.py"}
            for k,v in code.items():
                options = [script/k,script.parent/"selection"/k,script.parent/"worker"/k,
                           script.parent/"plans"/k,script.parent.parent/"tc-overnight"/"checks"/k,
                           script.parent.parent/"tc-overnight"/"t"/k]
                assert any(z.is_file() and sha(z)==v for z in options)
        assert rec["code"]==code
        ix = np.triu_indices(68)
        g = np.empty((52,68,68))
        g[:,*ix] = g[:,ix[1],ix[0]] = rec["grams"]
        assert np.isfinite(g).all()
        out = numerical(rec,g)
        both = angles(integer_gram(g.sum(0)))
        obs = orientation["panels"][name]["pairs"]
        assert obs.keys()==item["records"].keys()==archive[i]["entries"].keys()
        for key,z in item["records"].items():
            c,good,u,raw_good = both(*map(int,key.split("-")))
            errors.append(max(abs(c-z["cos"]),abs(c-obs[key]["actual"]),abs(u-z["raw"])))
            assert errors[-1]<1e-10 and isfinite(c) and isfinite(u)
            assert z["good"]==good==obs[key]["good"] and z["raw_good"]==raw_good
            old = archive[i]["entries"][key]
            assert z["measured"]==(old["stored"] is not None)
            assert all(z["tests"][k]==v for k,v in old["flags"].items())
        dep = [case(g,energy["rows"][q][name],q,draws[i][j],both)
               for j,q in enumerate(("single","average"))]
        out.update(sha256=sha(path),depth=dep,pairs=len(obs))
        rows[i] = out
        totals.update(item["counts"])
        clocks.update(out["cost"])
    assert totals==Counter(rays["total"]) and sum(x["pairs"] for x in rows.values())==2040
    return dict(rows=rows,counts=dict(totals),clock=dict(clocks),code=code,
                inputs={v:sha(root/v) for v in tables},max_delta=max(errors),
                controls=sum(x["controls"] for x in rows.values()),
                peak=max(x["peak"] for x in rows.values()),direct=max(x["direct"] for x in rows.values()),
                components=max(x["components"] for x in rows.values()),driver=sha(Path(__file__)))


def main():
    t = perf_counter()
    ap = argparse.ArgumentParser()
    ap.add_argument("root",type=Path)
    ap.add_argument("script",type=Path)
    ap.add_argument("out",type=Path)
    args = ap.parse_args()
    pins = read(args.script/"qwen-pins.json")
    assert sha(args.script/"qwen-pins.json")=="512a37bdf064d85d1c168c526cd4968d9980d2677dee76342cc0a853ec90f9ce"
    data = verify(args.root,args.script,pins)
    wire = (json.dumps(data,sort_keys=True,allow_nan=False,separators=(",",":"))+"\n").encode()
    if args.out.exists():
        assert args.out.read_bytes()==wire
    else:
        with args.out.open("xb") as f:
            f.write(wire)
    print(sha(args.out),"time",perf_counter()-t,"controls",data["controls"],data["max_delta"])


if __name__=="__main__":
    main()
