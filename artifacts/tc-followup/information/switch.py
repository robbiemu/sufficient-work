"""One additional squared norm on the switched rows. Scores and masks were paid earlier."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import argparse
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"span"))
import rerank as r
import order_measure as actual
from diagnostic import dot, matvec, quadratic

LINEAR = "c2463f9badf3e6405757dbca16ef98804b9c04373fc28ac951e75e7b3e8c7d03"
RHO = F(4,5)
K = 1-RHO**2
METHODS = ("one","trial")
RADII = (F(),r.EPS)


def trials(x,y,z):
    # Look for interior peaks of the nominal squared projection. All trials are optional.
    def derivative(m,n):
        return 4*x*m**4-5*(x+z)*m**3*n+5*(y+z)*m*n**3-4*y*n**4
    yield F(1)
    if x==y==z==0:
        return
    left = derivative(16,32)
    for j in range(17,65):
        right = derivative(j,32)
        if right==0 and j<64 and j!=32:
            yield F(j,32)
        if left>0>right:
            l,h,n = j-1,j,32
            for _ in range(24):
                l,h,n = l*2,h*2,n*2
                mid = (l+h)//2
                if derivative(mid,n)>0:
                    l = mid
                else:
                    h = mid
            yield F(l+h,2*n)
        left = right


def combine(t,x,y):
    # t=m/n. Clear 5mn from both coefficients.
    a,b = t.numerator,t.denominator
    u,v = 5*a*b-4*a*a,5*a*b-4*b*b
    assert u+v>0
    return [u*i+v*j for i,j in zip(x,y,strict=True)]


def thresholds(s,head,full):
    """Return strict upper cutoffs on the *true* squared switch length.

    This function sees only archived paid observations and the two winner masks.
    s is diagnostic.prepare with the fixed 1/1024 box.
    """
    assert s.feasible
    c,f = [[4*((mask>>i)&1)-1 for i in range(64)] for mask in (head,full)]
    assert sum(c)==sum(f)==0
    p,q = [matvec(s.fits_by_query,w) for w in (c,f)]
    x,y,z = quadratic(p,s.gram),quadratic(q,s.gram),dot(p,matvec(s.gram,q))
    out = []
    for t in dict.fromkeys(trials(x,y,z)):
        v = combine(t,c,f)
        u = combine(t,p,q)
        a = list(map(abs,u))
        b = matvec(s.dots_by_query,v)
        e = matvec(s.errors_by_query,list(map(abs,v)))
        w = max(0,abs(dot(u,b))-dot(a,e))
        den = quadratic(u,s.gram)+quadratic(a,s.gram_error)
        scale = 4*5*t.numerator*t.denominator
        m = F(w*w,den*s.moment_scale*scale**2)/K if den>0 else F()
        out.append((t,m))
    assert out[0][0]==1
    return out


def decide(points,measured,radius):
    assert measured>=0 and radius>=0
    used = len(points)
    for j,(t,cut) in enumerate(points,1):
        if cut>measured*(1+radius):
            return dict(answer=True,trial=str(t),tests=j)
    return dict(answer=False,trial=None,tests=used)


def run(z,g,record):
    m = r.originals(z)
    s = r.span.prepare(m.d,m.n,m.g,r.EPS)
    assert s.feasible and record["idx"]==z["idx"] and record["subject"]==z["subject"]
    bank = record["archive"]["rows"]
    # Prepare the cutoffs before reading measured full-candidate Grams.
    plan = {(a,b):thresholds(s,a,b) for a,b,v,t in bank if v=="variable"}
    mat,scale,source = read_numerical(z,g)
    pair = actual.moments.moments(mat)
    rows = []
    for a,b,status,_ in bank:
        x,y,t = pair(a,b)
        cos,passed = actual.moments.angle(x,y,t)
        row = dict(a=a,b=b,status=status,truth=passed,cosine=round(cos,10))
        if status=="variable":
            value = F(x+y-2*t,16*scale)
            assert value>=0
            p = plan[a,b]
            labels = [[decide(test,value,e) for test in (p[:1],p)] for e in RADII]
            for one,trial in labels:
                assert not one["answer"] or trial["answer"]
                assert not trial["answer"] or passed
            assert not labels[1][1]["answer"] or labels[0][1]["answer"]
            row.update(switch=str(value),count=(a^b).bit_count(),admissions=labels,
                       points=[[str(t),str(m)] for t,m in p])
        else:
            assert status in ("constant_no","constant_yes") and passed==(status=="constant_yes")
        rows.append(row)
    return dict(idx=z["idx"],subject=z["subject"],sha256=source,rows=rows)


def read_numerical(z,g):
    # Return the dyadic scale explicitly. The order_measure helper also checks all 330 entries.
    m,source = actual.matrix(z,g)
    # Compare one nonzero entry to the left-fold component sum to recover the common scale.
    import gzip
    wire = (HERE.parent/f"selection/qwen/final-{z['idx']:02}.json.gz").read_bytes()
    assert source==sha256(wire).hexdigest()
    first = 0.
    for part in json.loads(gzip.decompress(wire))["grams"]:
        first += part[0]
    d = F(m[0][0])/F(first)
    assert d.denominator==1 and d>0
    return m,d.numerator,source


def summarize(records):
    allrows = [u for q in records for u in q["rows"]]
    rows = [u for u in allrows if u["status"]=="variable"]
    yes = len([u for u in allrows if u["status"]=="constant_yes"])
    no = len(allrows)-len(rows)-yes
    print("all",len(allrows),"good",sum(w["truth"] for w in allrows),
          "known",yes,no,"remaining",len(rows),"good",sum(w["truth"] for w in rows))
    total = sum(u["count"] for u in rows)
    print("switch terms",total,"versus",64*len(rows),"vs direct",64*len(allrows),
          "histogram",dict(sorted(Counter(u["count"] for u in rows).items())))
    print("trials precomputed",sum(len(u["points"]) for u in rows))
    for j,eps in enumerate(RADII):
        for k,method in enumerate(METHODS):
            pos = [u for u in rows if u["admissions"][j][k]["answer"]]
            tests = sum(u["admissions"][j][k]["tests"] for u in rows)
            after = sum(64-u["count"] for u in rows if not u["admissions"][j][k]["answer"])
            print(eps,method,"additional yes",len(pos),"total yes",len(pos)+yes,
                  "refused",len(rows)-len(pos),"wrong",sum(not u["truth"] for u in pos),
                  "minimum",min(u["cosine"] for u in pos),
                  "tests",tests,"extra rows",after,"with fallback",total+after)
    for item in records:
        q = [u for u in item["rows"] if u["status"]=="variable"]
        print(item["idx"],len(q),sum(w["truth"] for w in q),
              *[sum(u["admissions"][j][k]["answer"] for u in q)
                for j in range(2) for k in range(2)])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--save",action="store_true")
    arg = ap.parse_args()
    raw = (HERE/"linear.json").read_bytes()
    assert sha256(raw).hexdigest()==LINEAR
    panels = json.loads(raw)["records"]
    records = [run(z,g,rec) for (z,g),rec in zip(r.cases(),panels,strict=True)]
    summarize(records)
    data = dict(linear=LINEAR,radii=list(map(str,RADII)),columns=METHODS,panels=records)
    wire = (json.dumps(data,sort_keys=True,separators=(",",":"))+"\n").encode()
    print(len(wire),sha256(wire).hexdigest())
    out = HERE/"switch.json"
    if arg.save:
        with out.open("xb") as f:
            f.write(wire)
    else:
        assert out.read_bytes()==wire


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    main()
