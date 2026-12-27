"""Replay the sufficient space and state-count certificate on all 168 inputs."""
from itertools import product
from json import loads,dumps
from pathlib import Path
from time import perf_counter_ns
import argparse

import screen as sc
import compare
import boundary
from service import bs,ls

DIR = Path(__file__).resolve().parent


def verify(i,z,ref,base,out):
    a,b,_ = bs.reduce_box(z)
    idx = [j for j,v in enumerate(a) if len(v)>1]
    assert out["status"] == "smaller" and out["table"] == base["table"]["bytes"]
    assert base["i"] == i and len(ref) == base["knots"] <= out["counts"][-1]
    assert base["curve"]["bytes"] <= out["bound"] < out["table"]
    assert base["curve"]["work"]<=out["work"]<=bs.LIMIT
    assert base["curve"]["peak"]<=out["peak"]<=bs.STATES
    assert out["weights"]==2**len(idx)
    assert out["branches"]==2**sum(len(v)==2 for v in b)
    # Verify all position rules even on assignments no longer reached.
    previous = 0
    stop = set()
    for pos,pat in out["rules"]:
        assert len(pos) in (2,3) and sorted(set(pos))==pos and pat < (1<<len(pos))
        assert previous<=len(pos)
        previous=len(pos)
        for x in product(*b):
            diff = [0,0]
            for h,j in enumerate(pos):
                t = pat>>h&1
                for col,p in enumerate(x):
                    block = z[idx[j]][col]
                    diff[col//4] += block[1-t][p]-block[t][p]
            assert max(diff)<=0 and min(diff)<0
        for w in range(1<<len(idx)):
            if all((w>>j&1)==(pat>>h&1) for h,j in enumerate(pos)):
                stop.add(w)
    assert out["counts"][-1] == 2**len(idx)-len(stop)
    assert ls.compress([v for y,x,_ in ref for v in (y,x)])[1] <= out["width"]
    for _,_,t in ref:
        assert all((t>>j&1) in c for j,c in enumerate(a))
        assert all((t>>(len(z)+j)&1) in c for j,c in enumerate(b))
        assert sum((t>>j&1)<<h for h,j in enumerate(idx)) not in stop


def trial():
    hashes = compare.ledger()
    bank = loads((compare.HERE/"saved"/"pairs.json").read_bytes())["rows"]
    results = []
    for base in bank:
        i = base["i"]
        dims,z,shift,q,ref,_,_ = compare.prepare(i,hashes)
        start = perf_counter_ns()
        out = sc.screen(z,shift)
        done = perf_counter_ns()
        verify(i,z,ref,base,out)
        end = perf_counter_ns()
        results.append(dict(i=i,rotation=base["rotation"],screen=done-start,
                            audit=end-done,out=out))
    return results


def controls():
    for g in range(1,9):
        z = boundary.family(g)
        res = sc.screen(z,[0,0])
        assert res["status"]==("smaller" if g<=4 else "abstain")
        assert not res["rules"] and res["counts"][-1]==1<<g
    assert sc.screen(boundary.family(76,20),[0,0])["status"]=="cap not certified"
    # Zero price change in both tasks must not delete both weights.
    assert not sc.uniform([[[0] for j in range(8)]],[0],0)
    print("Exponential examples, equal-cost control and logical cap passed")


def report(rs):
    for label,lo,hi in (("development",0,14),("comparison",14,168),("all",0,168)):
        calls = [r for r in rs if lo<=r["i"]<hi]
        cases = [r["out"] for r in calls if r["rotation"]==0]
        print(label,len(cases),"maps, weight only / pairs / triples",
              *(sum(len(c["counts"])==j for c in cases) for j in range(1,4)))
        print("  bytes bound / table",sum(c["bound"] for c in cases),sum(c["table"] for c in cases))
        print("  max work and peak bounds",max(c["work"] for c in cases),max(c["peak"] for c in cases))
        print("  trials and exclusions",sum(c["trials"] for c in cases),sum(len(c["rules"]) for c in cases))
        print("  screen and audit seconds by rotation")
        for t in (0,1):
            print("  ",t,*(f"{sum(r[k] for r in calls if r['rotation']==t)/1e9:.6f}"
                            for k in ("screen","audit")))
    for row in rs:
        if not row["rotation"] and row["out"]["rules"]:
            s = row["out"]
            print(row["i"],s["counts"],s["bound"],s["table"],len(s["rules"]),s["trials"])


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--record",type=Path)
    args = p.parse_args()
    controls()
    results = trial()
    if args.record:
        with args.record.open("x") as f:
            f.write(dumps(results,sort_keys=True,separators=(",",":"))+"\n")
    old = loads((args.record or DIR/"cases.json").read_bytes())
    for a,b in zip(results,old,strict=True):
        assert all(a[k]==b[k] for k in ("i","rotation","out"))
    report(old)


if __name__ == "__main__":
    assert __debug__
    main()
