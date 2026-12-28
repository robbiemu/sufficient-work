"""Check recorded evidence with Python's standard library, with assertions enabled."""
import ast
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb, fsum, isclose, sqrt
from pathlib import Path
import runpy
import sys

root = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
here = Path(__file__).resolve().parent
def read(p):
    return json.loads((root/p).read_text())
def digest(p):
    return sha256((root/p).read_bytes()).hexdigest()
def same(a, b, r=1e-11, t=2e-11):
    assert isclose(a, b, rel_tol=r, abs_tol=t), (a,b)
def constants(p):
    out = {}
    for part in ast.parse((root / p).read_bytes()).body:
        if isinstance(part, ast.Assign) and len(part.targets) == 1:
            try:
                out[part.targets[0].id] = ast.literal_eval(part.value)
            except ValueError:
                pass
    return out
def dot(A, x, y):
    return fsum(A[i][j]*s*t for i,s in enumerate(x) for j,t in enumerate(y))
def mean(A, x, y):
    return fsum(A[i][j] for i in x for j in y)/(len(x)*len(y))
def total(parts):
    return [[fsum(block[i][j] for block in parts) for j in range(len(parts[0]))]
            for i in range(len(parts[0]))]
def validate_square(A, n):
    assert len(A)==n and all(len(row)==n for row in A)
    for i,j in product(range(n),repeat=2):
        same(A[i][j], A[j][i])
        assert A[i][i]>=0.
        assert A[i][j]**2 <= A[i][i]*A[j][j]*(1.+1e-11)+1e-14

initial = {name:h for h,name in (row.split() for row in (here/"initial.sha256").read_text().splitlines())}
for name,h in initial.items():
    if name != "t/night_direction.py":
        assert digest(name) == h, name
old_tape = initial["t/night_direction.py"]
updated = "86e8f2481b121dba5525139e87e9d96aec746dc078e534b59992bdfd08fc0d22"
assert digest("t/night_direction.py") == updated
src = (root/"t/night_direction.py").read_text()
prior_src = (src[:src.index("def aggregate(")] + (here/"initial-aggregate.txt").read_text()
             + "\n\n" + src[src.index("def recover("):])
assert sha256(prior_src.encode()).hexdigest() == old_tape
nd = constants("t/night_data.py")
mps = constants("t/make_panels.py")
prior = read("../tc-decision-sprint/c-capture.json")
plan = (root/"plans/training.md").read_text()
assert nd["DIGEST"] == prior["checkpoint"] and len(nd["DIGEST"]) == 6
assert all(x in plan for x in [nd["REVISION"],*mps["DIGEST"].values()])
assert nd["LIMIT"] == 64
draw = read("plans/draws.json")
assert draw["training_plan_sha256"] == digest("plans/training.md")
assert digest("plans/draws.json") == nd["DRAW_SHA"]
assert draw["development"] == ["abstract_algebra","anatomy","business_ethics",
                               "machine_learning","world_religions"]
tasks = [s for stage in ("development","audit","final") for s in draw[stage]]
assert len(draw["audit"]) == len(draw["final"]) == 26
assert len(tasks)==len(set(tasks))==57 and set(tasks)==set(draw["pilots"])
for spec in draw["pilots"].values():
    assert sorted(spec["order"]) == list(range(64))
    assert len(spec["pairs"]) == 16 and all(0<=u<v<64 for u,v in spec["pairs"])
print("verified code and draw hashes, checkpoint digest list, splits, priorities, pair IDs")
for stage in ("development","audit","final"):
    sizes = [len(set(x for pair in draw["pilots"][s]["pairs"] for x in pair)) for s in draw[stage]]
    print(stage, "distinct pair candidates",sum(sizes),"physical in batches of 4",
          sum(4*((v+3)//4) for v in sizes), "range", min(sizes), max(sizes))

def metadata(d, driver):
    assert d["checkpoint"] == nd["DIGEST"]
    assert d["label_ids"] == [362,425,356,422]
    assert d["revision"] == nd["REVISION"] and d["subject"] in draw["development"]
    assert d["panels_sha256"] == nd["PANEL_SHA"] and d["draw_sha256"] == nd["DRAW_SHA"]
    assert d["scorer"] == digest("t/night_score.py") and d["driver"] == digest(driver)
    assert d["data_sha256"] == digest("t/night_data.py") and d["guard_sha256"] == digest("checks/night_guard.py")
    assert d["threads"]==1 and d["num_params"] == 151936*896 + 24*(896*1152+896*896+3*4864*896+1152+2*896)+896
    print(d["subject"],"recorded runtime",d["torch"],d["transformers"],d["num_params"],"parameters")

g = read("t/development-gradient.json")
metadata(g,"t/verify_gradient.py")
assert g["subject"]=="abstract_algebra" and len(g["checks"])==5
assert g["head"]["count"]==g["full"]["count"]==g["inputs"]["rows"]==4
for A in g["gram"]:
    validate_square(A,4)
W = total(g["gram"])
for i in range(4):
    same(fsum(g["tied"][i]),g["gram"][0][0][i])
    same(g["norms"][i], W[i][i])
    same(g["dots"][i], W[i][0])
    same(g["cosines"][i], W[i][0]/sqrt(W[0][0]*W[i][i]))
errors=[]
weights=[[1,0,0,0],[0,1,0,0],[1,1,0,0],[3,-1,-1,-1],[-1,3,-1,-1]]
for chk,coef in zip(g["checks"],weights,strict=True):
    assert chk["actual"]["params"]==g["num_params"] and chk["weights"]==coef
    for j,key in enumerate(["embedding","vectors","linear"]):
        ref = dot(g["gram"][j],coef,coef)
        value = chk["actual"]["values"][key]
        err = abs(value-ref)/ref
        same(err,chk["relative_errors"][j],t=1e-14)
        errors.append(err)
assert max(errors)<2e-5
print("15 explicit component quadratic forms max relative error",max(errors))
print("query self cross terms", g["tied"][0][2:],
      "relative error on their omission",abs(g['checks'][0]['actual']['values']['embedding']-sum(g['tied'][0][:2]))/sum(g['tied'][0][:2]))
print("direct 0-1 dot via polarization")
for j,k in enumerate(["embedding","vectors","linear"]):
    w0,w1,wp = [v["actual"]["values"][k] for v in g["checks"][:3]]
    pair = (wp-w0-w1)/2
    print(k, pair, "factorized", g["gram"][j][0][1])
    same(pair,g["gram"][j][0][1],r=6e-5)

def tape_check(path):
    d=read(path)
    metadata(d,"t/verify_tape.py")
    print("tape",path,d["tape"])
    assert d["tape"] in [old_tape,updated] and d["subject"]=="machine_learning"
    sets=[range(8),d["left"],d["right"]]
    assert sets[1:]==[[0,1,3],[0,2,4]]
    parts=d["pair_parts"]
    r=d["result"]
    assert len(parts)==len(r["parts"])==26
    assert r["stored_bytes"]==8*24*64*4*(896*5+1152) and r["fingerprints"]==2*2*24
    deltas=[]
    for A,B in zip(parts,r["parts"],strict=True):
        validate_square(A,8)
        validate_square(B,3)
        for i,j in product(range(3),repeat=2):
            expected=mean(A,sets[i],sets[j])
            deltas.append(abs(expected-B[i][j]))
            same(expected,B[i][j],3e-8,5e-8)
    G=total(parts)
    for i,j in product(range(3),repeat=2):
        same(mean(G,sets[i],sets[j]),r["gram"][i][j])
        same(total(r["parts"])[i][j],r["gram"][i][j])
    print("234 Gram entries max absolute difference from direct means", max(deltas))
    for key,offset in [("raw",0),("centered",1/8)]:
        a,b=[[int(i in s)/len(s)-offset for i in range(8)] for s in sets[1:]]
        c=dot(G,a,b)/sqrt(dot(G,a,a)*dot(G,b,b))
        print(key,c, "stored",r[key])
        same(c,r[key])
    return d

tape_check("t/development-tape.json")
for arg in sys.argv[2:]:
    updated_rec=tape_check(arg)
    assert updated_rec["tape"]==updated
    prior_rec=read("t/development-tape.json")
    assert prior_rec["pair_parts"]==updated_rec["pair_parts"]
    worst = max(abs(a-b)
                for x,y in zip(prior_rec["result"]["parts"], updated_rec["result"]["parts"], strict=True)
                for l,r in zip(x,y,strict=True) for a,b in zip(l,r,strict=True))
    print("identical pair Grams and maximum aggregate change between revisions", worst)
    for key in ["raw","centered"]:
        same(prior_rec["result"][key],updated_rec["result"][key])
print("gradient and tape evidence passed")

# Exhaustive count in the least-crossing null. For h wrong winners every h
# winning outsider precedes every h missed insider, yielding at least X*Y
# crossings. That bound is attained by putting retained insiders first, then
# winning outsiders, then missed insiders, then remaining outsiders.
def bad_probability(h, threshold):
    denom=comb(16,10)*comb(48,22)
    numer=0
    for i,j in product(range(11),range(23)):
        if i*j<=threshold:
            numer += comb(h,i)*comb(16-h,10-i)*comb(h,j)*comb(48-h,22-j)
    return F(numer,denom)
p=[bad_probability(h,1) for h in range(5,17)]
assert max(p)==p[0]==F(1189,25662)<F(1,20)
assert bad_probability(5,2)>F(1,20)
print("bad recall sharp pass probability",max(p),float(max(p)))
m=comb(64,2)
kp=F(m-505,m)**16
assert kp<F(3,4)**16<F(1,20)
print("bad Kendall sharp pass probability",float(kp))
bank=[F(comb(52-h,26),comb(52,26)) for h in range(6,53)]
assert max(bank)==bank[0] and 4*max(bank)<F(1,20)
print("single endpoint chance to miss >=6 fixed failures",max(bank),float(max(bank)),
      "four endpoint union bound",float(4*max(bank)))

nm=runpy.run_path(str(root/"t/night_metrics.py"))
def vals(ids):
    assert sorted(ids)==list(range(64))
    return [-ids.index(i) for i in range(64)]
def example(perm, center=.8):
    return nm["evaluate"]([0.]*64,vals(perm),[20]+[20,30]*32,
                          {"order":list(range(64)), "pairs":[[0,1]]*16}, center)
def bubble(k):
    # Convert an exact inversion tally to a permutation by insertion.
    seq=[]
    for i in range(64):
        cost=min(k,i)
        seq.insert(i-cost,i)
        k-=cost
    assert k==0
    return seq
for k in [0,504,505,2016]:
    rec=example(bubble(k))
    assert rec["ranking"]["inversions"]==k and rec["outcomes"]["order"]==(k<=504)
for h in [0,4,5,16]:
    seq=[*range(16-h),*range(16,16+h),*range(16-h,16),*range(16+h,64)]
    rec=example(seq)
    assert rec["ranking"]["overlap"]==16-h and rec["outcomes"]["top"]==(h<=4)
    assert rec["outcomes"]["direction"] and rec["outcomes"]["joint"]==(h<=4)
    if h==5:
        assert rec["tests"]["rectangle"]["approve"] and not rec["outcomes"]["top"]
for c in [None,.799999999,.8,1.]:
    rec=example(list(range(64)),c)
    assert rec["outcomes"]["direction"]==(c is not None and c>=.8)
    assert rec["outcomes"]["joint"]==rec["outcomes"]["direction"]
for k in [0,1,2]:
    seq=[*range(10-k),16,*range(10-k,16),*range(17,64)]
    rt=example(seq)["tests"]["rectangle"]
    assert rt["crossings"]==k and rt["approve"]==(k<=1)
inv=example(list(reversed(range(16)))+list(reversed(range(16,64))))
assert inv["ranking"]["exact_set"] and not inv["outcomes"]["order"]
assert not inv["tests"]["pairs"]["approve"]
same(inv["ranking"]["tau"],-5/21)
expected=draw["audit"]
records={s:{"metrics":example(list(range(64)))} for s in expected}
assert all(nm["authorize"](records,expected).values())
records[expected[0]]["metrics"]=example(list(range(64)),None)
assert nm["authorize"](records,expected)==dict(top=True,order=True,direction=False,joint=False)
for s,dr in draw["pilots"].items():
    head=[(i*19)%15 for i in range(64)]
    full=[(i*13)%11 for i in range(64)]
    ref=[i for v in sorted(set(full),reverse=True) for i,value in enumerate(full) if v==value]
    proposal=[i for v in sorted(set(head),reverse=True) for i,value in enumerate(head) if v==value]
    rr=[ref.index(x) for x in range(64)]
    rp=[proposal.index(x) for x in range(64)]
    labels=[7]+[7 if i%3==2 else 6 for i in range(64)]
    test=nm["evaluate"](head,full,labels,dr,None)
    inside=[i for i in dr["order"] if rp[i]<16][:10]
    outside=[i for i in dr["order"] if rp[i]>=16][:22]
    crossing=sum(rr[i]>rr[j] for i in inside for j in outside)
    discord=sum((rp[i]-rp[j])*(rr[i]-rr[j])<0 for i,j in dr["pairs"])
    assert test["tests"]["rectangle"]==dict(probes=32,crossings=crossing,approve=crossing<=1)
    assert test["tests"]["pairs"]==dict(probes=len({x for pair in dr["pairs"] for x in pair}),
                                        discordant=discord,approve=discord==0)
    assert test["ranking"]["inversions"]==sum((rp[i]-rp[j])*(rr[i]-rr[j])<0 for i,j in combinations(range(64),2))
    assert test["label_only"]["overlap"]==len(set(range(2,48,3))&set(ref[:16]))
print("order, ties, threshold, label, false-assurance and gate checks passed")
