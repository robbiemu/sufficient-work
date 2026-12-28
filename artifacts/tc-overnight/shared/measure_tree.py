"""One post-study proof at the fixed middle request on each existing table."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import resource
from time import perf_counter

import budget
import price_tree as pt
from night_guard import poll

PINS = {"quant01.out":"c2fa8f5febf7fe24b6ff73d4ad888692ddcb391dea087a48d7216f101e63dbe0",
        "quant02.out":"459cdd743a151fe5e75bfdc928341db67a4c23a1a1a9b2eb39a528616c23a911",
        "quant03.out":"6e5b8ae4519fffc26d30ab6b293266c427155049497793f65defe7241e773a17",
        "capture.json":"eab7b51094fc3a0fecc68effe415797b6403f3baccecd33e1ba89743cd508c2e"}
CODE = ("measure_tree.py","price_tree.py","budget.py","frontier.py","night_guard.py","one_cpu.sh")


def serial(v):
    return json.dumps(v,allow_nan=False,sort_keys=True,separators=(",",":"))


def old_check(rec,r):
    # Revisit the prespecified queries only after construction.
    b = rec["results"]["row"]
    rows = rec["costs"]["rows"]
    lo = sum(min(x[1],y[1]) for x,y in rows)
    hi = sum(min(x,y)[1] for x,y in rows)
    floor = sum(min(x[0],y[0]) for x,y in rows)
    left = sum(min(x,y,key=lambda p:(p[1],p[0]))[0] for x,y in rows)
    assert [lo,left]==b["first"] and [hi,floor]==b["last"]
    e0,e1 = tuple(sum(x[t] for x,y in rows) for t in (1,0)),tuple(sum(y[t] for x,y in rows) for t in (1,0))
    assert list(e0)==b["absmax"] and list(e1)==b["clipped"]
    assert e0[0]>=hi and e1[0]>=hi
    p = b["probes"]
    assert [Fraction(t[0]) for t in p]==[lo-1,lo,Fraction(lo+hi,2),hi,e0[0],e1[0]]
    for j in [0,1,3,4,5]:
        aim = None if j==0 else str(left if j==1 else floor)
        assert p[j][1:]==[aim]*(1+int(b["completed"]))
    assert len(p[2])==2+int(b["completed"])
    assert Fraction(p[2][1])<=r["first"] and floor<=r["first"]
    if b["completed"]:
        full = int(p[2][2])
        assert r["lower"]<=full<=r["first"]
        return "match" if r["status"]=="exact" else "enclosed"
    return "new" if r["status"]=="exact" else "stopped"


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--first",type=int,required=True)
    parser.add_argument("--stop",type=int,required=True)
    args = parser.parse_args()
    assert 0<=args.first<args.stop<=168
    start = perf_counter()
    poll(force=True)
    folder = Path("receipt")
    budget.TABLES = folder
    assert {k:budget.digest(folder/k) for k in PINS}==PINS
    code = {k:budget.digest(Path("scripts")/k) for k in CODE}
    meta = budget.receipts()
    assert set(meta)==set(range(168))
    setup = perf_counter()-start
    for i in range(args.first,args.stop):
        poll()
        begin = perf_counter()
        data = budget.load(i)
        got = perf_counter()
        cap = pt.limit(data)
        assert 1<=cap<=pt.MAX_TREE
        rows = data["costs"]["rows"]
        base,steps = pt.prep(rows)
        q = base[0]+Fraction(sum(c for c,v,h in steps),2)
        dest = folder/f"midpoint-{i:03d}.json"
        lock = folder/f"midpoint-{i:03d}.reserve"
        assert not dest.exists()
        with lock.open("x") as f:
            f.write(serial(dict(i=i,cap=cap,original=meta[i]["sha256"],sources=code))+"\n")
        ready = perf_counter()
        proof = pt.make(base,steps,q,cap,poll)
        done = perf_counter()
        result = pt.verify(rows,base,steps,q,proof,cap)
        checked = perf_counter()
        comparison = old_check(data,result)
        finish = perf_counter()
        rec = dict(pos=i,table=meta[i]["sha256"],sources=code,first=args.first,
                   budget=str(q),cap=cap,reserved=4*len(proof["tree"]),proof=proof,
                   check=result,comparison=comparison,process_setup_s=setup,read_s=got-begin,
                   prep_s=ready-got,search_s=done-ready,verify_s=checked-done,compare_s=finish-checked)
        payload = (serial(rec)+"\n").encode()
        with dest.open("xb") as f:
            f.write(payload)
        raw = dest.read_bytes()
        assert raw==payload
        h = sha256(raw).hexdigest()
        print(serial(dict(pos=i,bytes=len(raw),sha256=h,save_s=perf_counter()-finish,
                          wall_s=perf_counter()-begin,peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)),
              flush=True)
        del data, rows, proof, steps, rec


if __name__=="__main__":
    main()
