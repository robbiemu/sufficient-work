"""Minimum fixed linear measurement menus for the two paid-bank studies."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import isqrt
from pathlib import Path
import argparse
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"span"))
import rerank as r
import robust_pairs as rp
from rerank import dot, ids, EPS, ROOT
from diagnostic import quadratic

PRIME = 65537
ORDER = "8d378e7c563e37a0e894ac5eb43a73517e089ce24e7ee2717d7b8db7caa42985"


def scaled(mask):
    return tuple(4*((mask>>i)&1)-1 for i in range(64))


def vector(first,second):
    a = scaled(first)
    if second:
        return tuple((x-y)//4 for x,y in zip(a,scaled(second),strict=True))
    return a


def names(a,b):
    return (a,0),(b,0),(min(a,b),max(a,b))


def eliminate(gram):
    """Modular elimination proves independence. Proposals for dependencies need exact checks."""
    assert all(PRIME%i for i in range(2,isqrt(PRIME)+1))
    piv = {}
    aliases = {}
    for i,g in enumerate(gram):
        row = [x%PRIME for x in g]
        co = {i:1}
        for j,x in enumerate(row):
            if x==0:
                continue
            if j not in piv:
                inv = pow(x,-1,PRIME)
                piv[j] = i,[x*inv%PRIME for x in row[j:]],{a:b*inv%PRIME for a,b in co.items()}
                break
            _,prior,expr = piv[j]
            for k,y in enumerate(prior,j):
                row[k] = (row[k]-x*y)%PRIME
            for a,b in expr.items():
                co[a] = (co.get(a,0)-x*b)%PRIME
        else:
            assert co.pop(i)==1
            def recover(z):
                return min((F((-d*z+PRIME//2)%PRIME-PRIME//2,d) for d in range(1,128)),
                           key=lambda w:abs(w.numerator)+w.denominator)
            aliases[i] = {j:recover(x) for j,x in co.items() if x}
    return [i for i,_,_ in piv.values()],aliases


def rank_menu(pairs,groups):
    """The lower rank uses only perturbations of free-class off-diagonals."""
    covered = sorted({name for a,b in pairs for name in names(a,b)})
    vectors = [vector(a,b) for a,b in covered]
    rep = r.labels(groups)
    free = sorted(set(rep[:64])-set(rep[64:]))
    classes = [[i for i in range(64) if rep[i]==j] for j in free]
    reduced = [[sum(v[i] for i in g) for g in classes] for v in vectors]
    # Ordered off-diagonal Frobenius product. Twice the upper-triangular version.
    def inner(x,y):
        values = [a*b for a,b in zip(x,y,strict=True)]
        return sum(values)**2-dot(values,values)
    gram = [[inner(x,y) for x in reduced] for y in reduced]
    basis,aliases = eliminate(gram)
    # For attainment verify the full outer-product relation, including diagonals.
    for i,expr in aliases.items():
        assert set(expr)<=set(basis)
        weight = {**expr,i:F(-1)}
        assert sum(v*w*dot(vectors[a],vectors[b])**2
                   for a,v in weight.items() for b,w in weight.items())==0
    assert sorted(basis+list(aliases))==list(range(len(covered)))
    return dict(atoms=covered,basis=basis,aliases={i:[[j,str(x)] for j,x in expr.items()]
                                                  for i,expr in aliases.items()},free=len(classes))


def dual(w,rep,a,b):
    """Successful companion at the same measurements as the adverse witness."""
    c,d = r.ar.weights(ids(a),ids(b))
    signs = [1 if x!=y or x>0 else -1 for x,y in zip(c,d,strict=True)]
    assert all(not w.hi[i] or signs[i]==signs[rep[i]] for i in range(64))
    results = []
    for vec in (c,d):
        vals = [x*y for x,y in zip(signs,vec)]
        results.append([sum(f*(lo if (f>=0)^t else hi)
                           for f,lo,hi in zip(vals,w.lo,w.hi,strict=True)) for t in (0,1)])
    (i,j),(s,t) = results
    u,v = [r.ar.combine(f,w.d) for f in (c,d)]
    p,q = [r.ar.combine(f,w.fits) for f in (c,d)]
    x,y,z = dot(u,p),dot(v,q),dot(v,p)
    assert min(i,s,z+i*s)>0
    ratio = (z+i*s)**2/((x+j*j)*(y+t*t))
    assert ratio>F(16,25)
    return isqrt(int(10**12*ratio))


def check_both(m,w,rep,a,b,shift):
    r.duplicates(w,rep)
    r.common(w,rep,a,b,shift)
    rp.witness(m,w,(a,b),shift)
    # For a fixed observed query row with no identity constraint a tiny common
    # increase in candidate squared norms creates strictly positive residuals.
    if any(x==0 and rep[i] not in rep[64:] for i,x in enumerate(w.lo)):
        assert rep==list(range(68)) and w.n==m.n and w.d==m.d and w.g==m.g
        assert all((not lo)==(i==8) for i,lo in enumerate(w.lo))
    return dual(w,rep,a,b)


def negative_bounds(m):
    """Bound the fixed sum, and each individual norm, on every completion."""
    s = r.span.prepare(m.d,m.n,m.g,EPS)
    assert s.feasible
    fits = [tuple(F(x,s.fit_scale) for x in row) for row in zip(*s.fits_by_query)]
    residual_scale = isqrt(s.moment_scale//s.length_to_moment)
    assert residual_scale**2*s.length_to_moment==s.moment_scale
    residual = [F(x,residual_scale) for x in s.residual]
    diag = [row[i] for i,row in enumerate(m.g)]
    err = [[EPS*r.root_bound(x*y,upper=True) for y in diag] for x in list(m.n)+diag]

    def bounds(c):
        u = r.ar.combine(c,fits)
        a = list(map(abs,u))
        ac = list(map(abs,c))
        v = r.ar.combine(c,m.d)
        e = r.ar.combine(ac,err[:64])
        mid = 2*dot(u,v)-quadratic(u,m.g)
        slack = 2*dot(a,e)+quadratic(a,err[64:])
        return mid-slack,mid+slack+dot(ac,residual)**2

    def impossible(a,b):
        c,d = r.ar.weights(ids(a),ids(b))
        x,y = bounds(c)[0],bounds(d)[0]
        high = bounds([i+j for i,j in zip(c,d)])[1]
        assert min(x,y)>0
        num = max(F(),(high-x-y)/2)
        assert 25*num**2<16*x*y
        return 1+isqrt(int(10**12*num**2/(x*y)))
    return impossible


def archived(z,m):
    i = z["idx"]
    wire = (ROOT/f"regions/box-{i:02}.json.gz").read_bytes()
    box = json.loads(gzip.decompress(wire))
    assert box["idx"]==i and box["subject"]==z["subject"]
    rows = box["rows"]
    assert sorted(tuple(w["masks"]) for w in rows.values())==sorted(
        {tuple(pair) for path in z["paths"] for _,_,pair in path})
    tested = []
    impossible = negative_bounds(m)
    active = []
    for row in rows.values():
        a,b = row["masks"]
        if row["status"]=="pass":
            answer = "constant_yes"
            bound = None
        elif row["status"]=="adverse" and i==14:
            answer = "constant_no"
            bound = impossible(a,b)
        else:
            assert row["status"]=="adverse"
            if row["kind"]=="original":
                w = m
            else:
                assert row["kind"]=="corner"
                w = rp.adverse_corner(m,ids(a),ids(b))
            answer = "variable"
            bound = check_both(m,w,list(range(68)),a,b,F(row["shift"]))
            active.append((a,b))
        tested.append((a,b,answer,bound))
    return dict(box=sha256(wire).hexdigest(),rows=tested,menu=rank_menu(active,[]))


def linked(z,m,record):
    assert record["idx"]==z["idx"] and record["subject"]==z["subject"]
    groups = record["identities"]
    rep = r.labels(groups)
    checked = []
    pairs = set()
    for q,item in enumerate(record["requests"]):
        a = r.mask(item["head"])
        p = item["p"]
        for choice in item["results"]:
            if choice["proof"]=="span":
                continue
            assert choice["proof"]=="adverse"
            b = choice["full"]
            if choice["source"]=="original":
                w = m
            else:
                assert choice["source"]=="stations"
                w = r.realization(r.Realization(m,p,rep),b)
            assert r.mask(r.true_order(p,w)[0])==b
            lower = check_both(m,w,rep,a,b,F(choice["shift"]))
            assert lower==choice["companion_millionths"]
            pairs.add((a,b))
            checked.append((q,a,b,lower))
    return dict(rows=checked,menu=rank_menu(pairs,groups))


def summarize(entries):
    for name in ("archive","linked","tied"):
        x = [z[name] for z in entries]
        u = [w["menu"] for w in x]
        print(name,"counts",sum(len(t["rows"]) for t in x),
              "atoms",sum(len(t["atoms"]) for t in u),"rank",sum(len(t["basis"]) for t in u),
              "max",max(len(t["basis"]) for t in u))
        if name=="archive":
            rows = [v for t in x for v in t["rows"]]
            print("answers",dict(sorted(Counter(w[2] for w in rows).items())))
            print("millionths, smallest companion",min(y for a,b,v,y in rows if v=="variable"),
                  "largest no ceiling",max(y for a,b,v,y in rows if v=="constant_no"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--save",action="store_true")
    args = ap.parse_args()
    s = (ROOT/"order-range.json").read_bytes()
    assert sha256(s).hexdigest()==ORDER
    d = json.loads(s)
    extra = {v["idx"]:v for v in d["adjusted"]}
    records = []
    print("id archive_pairs archive_atoms archive_rank linked_rank tied_rank")
    for z,g in r.cases():
        i = z["idx"]
        m = r.originals(z)
        bank = archived(z,m)
        a = linked(z,m,d["unrestricted"][i])
        b = linked(z,m,extra[i]) if g else a
        records.append(dict(idx=i,subject=z["subject"],archive=bank,linked=a,tied=b))
        print(i,len(bank["rows"]),len(bank["menu"]["atoms"]),
              *[len(w["menu"]["basis"]) for w in (bank,a,b)],flush=True)
    summarize(records)
    out = HERE/"linear.json"
    data = dict(boxes=r.PIN,orders=ORDER,prime=PRIME,records=records)
    wire = (json.dumps(data,sort_keys=True,separators=(",",":"))+"\n").encode()
    print(len(wire),sha256(wire).hexdigest())
    if args.save:
        with out.open("xb") as f:
            f.write(wire)
    else:
        assert out.read_bytes()==wire


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    main()
