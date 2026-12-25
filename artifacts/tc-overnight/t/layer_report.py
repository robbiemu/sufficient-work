"""Exact offline layer reweighting and depth controls, computed on final receipts.

Use --first and --count for compact verification batches. Evaluates the recorded
dyadic moments. No model, tape, activation or external resource is required.
"""
import argparse
from fractions import Fraction as F
from itertools import combinations
from math import isclose
import json

from selection import HERE, NAMES, digest, file, panel, read, setup
from night_metrics import compare_order
from theory.layer_math import integers, reversal, schedules, obstruction, alignment


def moments(raw):
    """Query, candidate norms, dots. Order of columns is as in Full.parts."""
    obs=digest(HERE/"night_layers.py")
    full,head=raw["full"],raw["head"]
    q=full["query"]
    assert q["profile_source"]==obs and q["observer_s"]>=0
    ns,ds=[],[]
    for j,b in enumerate(full["samples"]):
        assert b["profile_source"]==obs and b["observer_s"]>=0
        assert b["scored"]==list(range(4*j,4*j+4))
        a,c=b["components"]
        assert len(a)==len(c)==4
        ns.extend(a)
        ds.extend(c)
    data=[q["components"],*ns,*ds]
    assert len(data)==129 and all(len(u)==29 for u in data)
    assert data[0][0]==head["query"]["norm2"]
    refs=[q["norm2"]]+[row[t] for t in (0,1) for row in full["rows"]]
    hvals=[head["query"]["norm2"]]+[row[t] for t in (0,1) for row in head["rows"]]
    assert all(a[0]==y for a,y in zip(data,hvals,strict=True))
    vals,unit=integers(data)
    err=[float(abs(F(sum(z),unit)-F(x))/F(max(1.,abs(x)))) for z,x in zip(vals,refs,strict=True)]
    assert max(err)<1e-10
    return vals,max(err),q["observer_s"]+sum(b["observer_s"] for b in full["samples"])


def group(row):
    """The four terms of the tied embedding are one group."""
    return [sum(row[:4]),*row[4:]]


def rank(values):
    assert len(values)==129
    if min(values[:65])<=0:
        return None
    return sorted(range(64),key=lambda j:(-F(values[65+j]*abs(values[65+j]),values[1+j]),j))


def shape(values,reference,labels):
    ids=rank(values)
    if ids is None:
        return None
    return dict(**compare_order(ids,reference),matching=sum(labels[1+i]==labels[0] for i in ids[:16]))


def course(vals,ref,labels):
    """Extend the isolated readout without double counting the tied input."""
    result={}
    xs=[r[0] for r in vals]
    result["readout"]=shape(xs,ref,labels)
    for i in reversed(range(24)):
        xs=[v+r[i+5] for v,r in zip(xs,vals,strict=True)]
        result[f"through_{i:02d}"]=shape(xs,ref,labels)
    xs=[v+r[4] for v,r in zip(xs,vals,strict=True)]
    result["plus_small"]=shape(xs,ref,labels)
    xs=[v+sum(r[1:4]) for v,r in zip(xs,vals,strict=True)]
    assert xs==[sum(r) for r in vals]
    result["tied"]=shape(xs,ref,labels)
    return result


def robust(grouped,head,mild):
    assert len(grouped)==129 and sorted(head)==list(range(64))
    rows=[schedules(u,mild) for u in grouped]
    if min(min(z) for z in rows[:65])<=0:
        return dict(defined=False,order=False,top=False,exact_order=False,exact_set=False)
    assert all(len(z)==26 for z in rows)
    ns,ds=rows[1:65],rows[65:]
    graph=[0]*16
    count=interior=cross=0
    failures=[]
    for x,y in combinations(range(64),2):
        i,j=head[x],head[y]
        fail=reversal(list(zip(ns[i],ns[j],ds[i],ds[j],strict=True)),i>j)
        if fail is None:
            continue
        a,b=fail
        count+=1
        interior+=a!=b
        if x<16<=y:
            graph[x]|=1<<(y-16)
            cross+=1
        if len(failures)<2 or (a!=b and not any(k!=l for _,_,k,l in failures)):
            failures.append((i,j,a,b))
    bound=obstruction(graph)
    return dict(defined=True,possible=count,interior_only=interior,cross=cross,
                edges_hex=[format(mask,"x") for mask in graph],max_displaced=bound,
                tau_floor=1-2*count/2016,recall_floor=(16-bound)/16,
                order=count<=504,top=bound<=4,exact_order=count==0,exact_set=bound==0,
                first_failures=failures)


def update(parts,i,j,centered):
    """Use both sides of the bilinear form, averaging any off-diagonal roundoff."""
    assert len(parts)==26
    if any(len(g)<=max(i,j) for g in parts):
        raise ValueError("missing set")
    def row(g):
        def entry(u,v):
            assert isclose(g[u][v],g[v][u],abs_tol=1e-10)
            return (F(g[u][v])+F(g[v][u]))/2
        def v(u,w):
            if not centered:
                return entry(u,w)
            return entry(u,w)+entry(0,0)-entry(0,w)-entry(u,0)
        return v(i,i),v(j,j),v(i,j)
    # All input denominators are powers of two, including the symmetrization.
    values=[row(g) for g in parts]
    unit=max(x.denominator for row in values for x in row)
    inp=[[int(x*unit) for x in k] for k in values]
    full=[sum(z) for z in zip(*inp,strict=True)]
    out={"ordinary":alignment([full])}
    for name,mild in (("all",False),("mild",True)):
        component=[schedules(z,mild) for z in zip(*inp,strict=True)]
        vertices=list(zip(*component,strict=True))
        verdict=alignment(vertices)
        # Keep genuine arithmetic status even if rounding defeats exact PSD.
        bad=sum(c*c>a*b for a,b,c in vertices)
        out[name]=dict(**verdict,cauchy_violations=bad)
    return out


def directions(parts,i=1,j=2):
    return {key:update(parts,i,j,centered) for key,centered in (("raw",False),("centered",True))}


def profile(raw):
    vals,delta,observe=moments(raw)
    groups=[group(row) for row in vals]
    assert len(NAMES)==26
    h,f=[raw[k]["order"] for k in ("head","full")]
    ref=rank([sum(z) for z in groups])
    proposal=rank([z[0] for z in vals])
    labels=raw["labels"]
    solo={}
    omit={}
    solo_head={}
    omit_head={}
    for j,k in enumerate(NAMES):
        solo[k]=shape([u[j] for u in groups],f,labels)
        omit[k]=shape([sum(u)-u[j] for u in groups],f,labels)
        solo_head[k]=shape([u[j] for u in groups],h,labels)
        omit_head[k]=shape([sum(u)-u[j] for u in groups],h,labels)
    unit_check=0
    for column in zip(*groups,strict=True):
        unit_check+=sum(d*d>column[0]*a for a,d in zip(column[1:65],column[65:],strict=True))
    return dict(idx=raw["idx"],subject=raw["subject"],observer_s=observe,reduction_error=delta,
                same_head=proposal==h,same_full=ref==f,scalar_cauchy_violations=unit_check,
                through=course(vals,f,labels),solo=solo,omit=omit,
                through_head=course(vals,h,labels),solo_head=solo_head,omit_head=omit_head,
                all=robust(groups,h,False),mild=robust(groups,h,True),
                updates=directions(raw["direction"]["parts"]))


def study(first,count):
    d=setup()
    assert 0<=first<first+count<=26
    answers=[]
    for i in range(first,first+count):
        checked=panel(d,"final",i)
        r=read(file("final",i))
        answer=profile(r)
        assert checked["task"]==answer["subject"]
        answers.append(dict(**answer,panel=checked["sha256"]))
    return answers


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    ap=argparse.ArgumentParser()
    ap.add_argument("--first",type=int,default=0)
    ap.add_argument("--count",type=int,default=26)
    args=ap.parse_args()
    print(json.dumps(study(args.first,args.count),indent=2,sort_keys=True,allow_nan=False))
