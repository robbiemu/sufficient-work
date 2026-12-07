"""Independently check all receipt rows, order statistics and exact lifetime differences."""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import argparse
import gzip
import json
import math

def read_gz(path):
    return json.loads(gzip.decompress(path.read_bytes()))

def main():
    parser=argparse.ArgumentParser()
    for s in ("root","out"):
        parser.add_argument(s,type=Path)
    parser.add_argument("--sample",action="append",type=Path,default=[])
    parser.add_argument("--source-summary",type=Path)
    args=parser.parse_args()
    base=args.root
    manifest=json.loads((base/"manifest.json").read_bytes())
    man_sha=sha256((base/"manifest.json").read_bytes()).hexdigest()
    inputs=manifest["prompts"]
    expected={(ctx,work,ident) for ctx,books,seeds in (
        (16384,(10146,10321),(71,72)),(24576,(10356,10762),(73,74)),(32768,(15562,22424),(75,76)))
        for work,ids in (("pg19",books),("ruler",seeds)) for ident in ids}
    assert len(inputs)==12 and {(p["nominal_context"],p["workload"],int(p["id"].split("-")[-2])) for p in inputs}==expected
    data={p["id"]:read_gz(base/"calls"/(p["id"]+".json.gz")) for p in inputs}
    arms=("static","shared","complete")
    cells=defaultdict(list); life={}; lifetime_bytes={}; buckets={}; source=None; phase=Counter(); fallback=Counter()
    maxbounds={a:0 for a in arms}; maxerrors=maxbounds.copy()
    for p in inputs:
        name=p["id"]; case=data[name];work=p["workload"];ctx=p["nominal_context"]
        assert (case["prompt"],case["limit"],case["manifest_sha256"])==(name,None,man_sha)
        if source is None:
            source=case["source_sha256"]
        assert case["source_sha256"]==source
        pos=p["query_positions"]; assert len(pos)==256 and pos==list(range(pos[0],pos[0]+256))
        assert len(case["rows"])==512
        records={(r["group"],r["offset"]):r for r in case["rows"]}
        assert len(records)==512
        costs={a:0 for a in arms}
        prev=0
        for off,pp in enumerate(pos):
            n=pp+1; pool=128*((n-64)//128); detect="cold" if off==0 else ("warm" if prev==pool else "seal")
            phase[detect]+=1
            layersum=Counter()
            for g in (0,1):
                row=records[g,off]
                assert (row["rows"],row["sealed"],row["phase"])==(n,pool,detect)
                for a in arms:
                    r=row["arms"][a]; b=r["bill"]
                    assert len(r["output_sha256"])==64 and len(r["bound"])==len(r["observed"])==6
                    for e,c in zip(r["observed"],r["bound"],strict=True):
                        assert 0<=e<=c<=.05
                        maxbounds[a]=max(maxbounds[a],c); maxerrors[a]=max(maxerrors[a],e)
                    assert all(isinstance(x,int) and x>=0 and x%128==0 for x in b.values())
                    assert sum(b.values())==r["bytes"]
                    assert (b.get("append_raw_pair_write",0),b.get("cold_raw_tail_write",0))==(512 if off else 0,0 if off else 512*(n-pool))
                    assert b.get("seal_raw_pair_read",0)==512*(pool-prev)
                    assert b["fallback_read"]==0 or r["fallback"]
                    fallback[a]+=int(r["fallback"])
                    if a=="shared":
                        assert r["snapshot_rows"]==(0 if off==0 else prev if detect=="seal" else pool)
                        assert r["snapshot_published"]==(detect!="warm")
                        assert (b["feature_staging"]>0)==(detect!="warm")
                    layersum[a]+=r["bytes"]; costs[a]+=r["bytes"]
            prev=pool
            for key in ((work,ctx),(work,"pooled"),("both","pooled")):
                cells[key].append((name,layersum,1024*n))
        life[name]={a:costs[a]-costs["complete"] for a in arms}
        lifetime_bytes[name]=costs
    def p95(x):
        a=sorted(x);return a[math.ceil(Fraction(19,20)*len(a))-1]
    act=json.loads(args.source_summary.read_bytes()) if args.source_summary else None
    if act:
        for h in act["histories"]:
            assert {a:h["totals"][a]["lifetime"] for a in arms}==lifetime_bytes[h["id"]]
    for (work,ctx),xs in cells.items():
        totals={a:p95(Fraction(x[a],d) for _,x,d in xs) for a in arms}
        candidates={}
        for a in arms[:-1]:
            paired=p95(Fraction(x[a]-x["complete"],d) for _,x,d in xs)
            decision=totals[a]<totals["complete"] and paired<0 and all(life[n][a]<0 for n,_,_ in xs)
            candidates[a]=dict(marginal=float(totals[a]),paired=float(paired),passes=decision)
            if act and work!="both":
                cell=act["cohorts"][work][str(ctx)]
                assert cell["passes"][a]==decision
                assert cell["layer"]["p95_fraction_of_bf16"][a]==float(totals[a])
                assert cell["layer"]["paired"][a]["p95_difference_fraction"]==float(paired)
                assert cell["layer"]["p95_fraction_of_bf16"]["complete"]==float(totals["complete"])
        buckets[f"{work}-{ctx}"]={"n":len(xs),"complete":float(totals["complete"]),**candidates}
    for path in args.sample:
        probe=json.loads(path.read_bytes()); case=data[probe["case"]]
        assert probe["manifest"]==man_sha
        records={(r["group"],r["offset"]):r for r in case["rows"]}
        for r in probe["rows"]:
            actual=records[r["group"],r["offset"]]
            assert actual["rows"]==r["n"] and actual["sealed"]==r["pool"]
            for a in arms:
                assert all(actual["arms"][a][k]==v for k,v in r["arms"][a].items())
    ratios={a:[t[a]/t["complete"] for t in lifetime_bytes.values()] for a in arms[:-1]}
    args.out.write_text(json.dumps(dict(cells=buckets,lifetime_delta_bytes=life,lifetime_bytes=lifetime_bytes,
        lifetime_ratio_ranges={a:[min(x),max(x)] for a,x in ratios.items()},phases=phase,fallback=fallback,
        maxbounds=maxbounds,maxobserved=maxerrors,manifest=man_sha,head_checks_per_arm=6*2*sum(phase.values())),indent=2)+"\n")
    print(json.dumps(buckets,indent=1))

if __name__=="__main__":
    main()
