"""Time fresh builds and repeated strict decisions on the same acquired rows.

Usage: python3.11 -B t/bench_paths.py --measure --count N > run.json
       python3.11 -B t/bench_paths.py run.json > summary.json
Either operation verifies every returned mask against the direct evaluator.
No stored timings enter a new measurement.
"""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
import platform
from statistics import median
from time import perf_counter_ns as now

from cut_cached import BUILDERS, GRID, METHODS
from four_profile import HERE4, file, ROOT, read, digest, indexed, inspect_rows, CUTOFF_PLAN

SINGLE=F(1,2)


def mask_digest(answers):
    h=sha256()
    for x in answers:
        h.update(x.to_bytes(8,"little"))
    return h.hexdigest()


def pin(rows):
    return sha256(json.dumps(rows,separators=(",",":")).encode("ascii")).hexdigest()


def source():
    return {p:digest(ROOT/"t"/p) for p in (
        "cut_cached.py","four_profile.py","theory/query_sweep.py","theory/cut_order.py","bench_paths.py")}


def schedule(i,r):
    off=(i+r)%len(METHODS)
    return METHODS[off:]+METHODS[:off]


def load(i):
    p=HERE4/f"four-{i:02d}.json"
    data=read(p)
    ref=file("final",i)
    assert data["canonical"]==digest(ref)
    ids=tuple(range(64))
    orig=read(ref)
    assert data["idx"]==i and data["subject"]==orig["subject"]
    start=now()
    tab=inspect_rows(orig,data,ids,"full")
    rows=indexed(tab)
    ns=now()-start
    return rows,dict(task=data["subject"],input_digest=pin(rows),four_sha256=digest(p),
                     final_sha256=data["canonical"]),ns


def call(method,rows,measure):
    start=now()
    run=BUILDERS[method](rows)
    after=now()
    single=run(SINGLE)
    first=now()
    answers=tuple(run(t) for t in GRID)
    end=now()
    assert single==answers[128] and all(0<=x<1<<64 for x in answers)
    result=dict(digest=mask_digest(answers),center=single)
    if measure:
        result.update(setup_ns=after-start,one_ns=first-after,grid_ns=end-first)
    return result


def measure(n):
    rows=[]
    start=now()
    for i in range(n):
        tables,meta,ns=load(i)
        attempts=[]
        for r in range(3):
            for j,table in enumerate(tables):
                # No untimed trial on those input rows. Verify after measuring.
                runs=[dict(method=k,**call(k,table,True)) for k in schedule(i,r)]
                assert len({(z["digest"],z["center"]) for z in runs})==1
                attempts.append(dict(round=r,ray=j,runs=runs))
        rows.append(dict(idx=i,coefficient_ns=ns,attempts=attempts,**meta))
    return dict(rows=rows,n=n,plan=digest(CUTOFF_PLAN),code=source(),
                system=platform.system(),machine=platform.machine(),python=platform.python_version(),
                clock="perf_counter_ns",grid=257,rounds=3,total_ns=now()-start)


def counts(z):
    assert all(type(z[k]) is int and z[k]>0 for k in ("setup_ns","grid_ns","one_ns"))
    return dict(setup=z["setup_ns"],one=z["one_ns"],grid=z["grid_ns"],
                single_total=z["setup_ns"]+z["one_ns"],repeated_total=z["setup_ns"]+z["grid_ns"])


def stats(by):
    d=by["direct"]
    fields=tuple(d[0])
    ans={}
    for k,times in by.items():
        acc={}
        for f in fields:
            zs=[a[f] for a in times]
            ref=[a[f] for a in d]
            acc[f]=dict(ns=sum(zs),median_ns=median(zs),ratio=sum(zs)/sum(ref),
                        median_paired=median(a/b for a,b in zip(zs,ref,strict=True)),
                        faster=sum(a<b for a,b in zip(zs,ref,strict=True)))
        diff_setup=acc["setup"]["ns"]-sum(y["setup"] for y in d)
        savings=sum(y["grid"] for y in d)-acc["grid"]["ns"]
        # Strictly cheaper, assuming the observed grid average for each future request.
        amortized=None if savings<=0 else max(1,1+(len(GRID)*diff_setup)//savings)
        ans[k]=dict(**acc,amortized_count=amortized)
    return ans


def verify(data):
    assert data["code"]==source() and data["plan"]==digest(CUTOFF_PLAN)
    assert data["grid"]==len(GRID)==257 and data["rounds"]==3 and data["clock"]=="perf_counter_ns"
    assert 1<=data["n"]==len(data["rows"])<=26
    by={k:[] for k in METHODS}
    cum_ns=0
    for i,d in enumerate(data["rows"]):
        tables,meta,_=load(i)
        assert d["idx"]==i and all(d[k]==v for k,v in meta.items())
        assert d["coefficient_ns"]>0
        cum_ns+=d["coefficient_ns"]
        ref=[call("direct",rows,False) for rows in tables]
        for table,answer in zip(tables,ref,strict=True):
            assert all(call(k,table,False)==answer for k in METHODS)
        assert len(d["attempts"])==12
        for pos,x in enumerate(d["attempts"]):
            r,j=divmod(pos,4)
            assert (x["round"],x["ray"])==(r,j)
            assert tuple(a["method"] for a in x["runs"])==schedule(i,r)
            for z in x["runs"]:
                assert all(z[k]==v for k,v in ref[j].items())
                a=counts(z)
                cum_ns+=a["repeated_total"]+a["one"]
                by[z["method"]].append(a)
    assert cum_ns<=data["total_ns"]
    ratios=stats(by)
    return dict(attempts_per_method=data["n"]*12,paths=4*data["n"],completed=data["n"],
                scheduled=26,coefficient_once_ns=sum(d["coefficient_ns"] for d in data["rows"]),
                methods=ratios,system=data["system"],machine=data["machine"],python=data["python"],
                measured_ns=data["total_ns"])


def main():
    if not __debug__:
        raise RuntimeError("assertions required")
    ap=argparse.ArgumentParser()
    ap.add_argument("--count",type=int)
    ap.add_argument("--measure",action="store_true")
    ap.add_argument("input",nargs="?")
    args=ap.parse_args()
    if args.measure:
        if args.input or not args.count or not 1<=args.count<=26:
            ap.error("give the completed number of panels")
        results=measure(args.count)
    else:
        if not args.input or args.count is not None:
            ap.error("supply the timed transcript path")
        from pathlib import Path
        path=Path(args.input)
        results=verify(read(path))
        results["digest"]=digest(path)
    print(json.dumps(results,sort_keys=True,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
