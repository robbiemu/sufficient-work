"""Small read-only replay. Use --capture only to save a new local comparison."""
import argparse
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from json import dumps, loads
from pathlib import Path
from time import perf_counter_ns as ns

import service as s

HERE = Path(__file__).resolve().parent
BANK = HERE.parent/"calibration"
NAMES = ("table","curve")


def digest(b):
    return sha256(b).hexdigest()


def ledger():
    path = BANK/"clipping.sha256"
    assert digest(path.read_bytes()) == "223d50f48fe3aa418edca25cde67f3472bdaa93d18506398b2c252640bf50ebf"
    return {f:h for h,f in (ln.split("  ") for ln in path.read_text().splitlines())}


def checked(p, hashes):
    b = p.read_bytes()
    assert digest(b) == hashes[str(p.relative_to(HERE.parents[2]))]
    return b


def requests(points):
    values = set()
    for i,(y,_,_) in enumerate(points):
        for z in (-1,0,1):
            values.add(Fraction(y+z,s.ls.UNIT))
        if i:
            values.add(Fraction(y+points[i-1][0],2*s.ls.UNIT))
    return sorted(values)


def prepare(i, hashes):
    wire = checked(BANK/"packets"/f"{i:03}.q5",hashes)
    proof = checked(BANK/"curves"/f"solve-{i:03}.json.gz",hashes)
    result = loads(decompress(proof))
    assert result["outcome"] == "ok" and result["inputs"]["pos"] == i
    ref = [tuple(p) for p in result["curve"]["new"]]
    dims,recs = s.pk.parse(wire)
    rows,shift = s.pk.restore(recs)
    queries = requests(ref)
    # Linear scan on original complete curve, independent of the timed search.
    gold = []
    g = len(rows)
    for u in queries:
        allowed = [(x,y,z) for y,x,z in ref if y*u.denominator <= u.numerator*s.ls.UNIT]
        if not allowed:
            gold.append(None)
            continue
        x,y,z = min(allowed)
        gold.append((Fraction(x,s.ls.UNIT),Fraction(y,s.ls.UNIT),z % (1<<g),z>>g))
    return dims,rows,shift,queries,ref,gold,len(wire)


def run(kind, dims, rows, shift, queries):
    """Same restored inputs, search and answer routines on each side."""
    start = ns()
    meter = s.bs.Meter()
    if kind == "table":
        buf = s.compact(*dims,rows,shift)
    else:
        buf = s.pack_front(*dims,s.solved(rows,shift,meter))
    b = ns()
    if kind == "table":
        dims1,rows1,shift1 = s.cells(buf)
        assert (dims1,rows1,shift1) == (dims,rows,shift)
    else:
        dims1,points1 = s.unpack_front(buf)
        assert dims1 == dims
        for y,x,z in points1:
            a,both = s.bs.direct(rows,z % (1<<len(rows)),z>>len(rows))
            assert (x,y) == (a+shift[0],both+shift[1])
    c = ns()
    reader = s.load(buf,meter)
    d = ns()
    replies = [reader.query(u) for u in queries]
    e = ns()
    clocks = dict(build=b-start,integrity=c-b,load=d-c,lookup=e-d)
    return buf,reader,replies,dict(ns=clocks,work=meter.used,peak=meter.peak)


def experiment():
    start = ns()
    hashes = ledger()
    results = []
    setup = ns()-start
    packets = {}
    for rotation in (0,1):
        for i in range(168):
            start = ns()
            dims,rows,shift,q,ref,gold,prior = prepare(i,hashes)
            ready = ns()
            limit = s.predict(rows,shift)
            gated = ns()
            out = dict(rotation=rotation,i=i,queries=len(q),knots=len(ref),
                       shape=list(dims),original=prior,limit=limit,
                       setup=ready-start,predict=gated-ready)
            for kind in NAMES[::1-2*((i+rotation)%2)]:
                buf,reader,replies,stats = run(kind,dims,rows,shift,q)
                a = ns()
                assert reader.dims==dims and reader.points==ref and replies==gold
                if rotation:
                    assert packets[i,kind] == buf
                else:
                    packets[i,kind] = buf
                out[kind] = dict(**stats,bytes=len(buf),digest=digest(buf),audit=ns()-a)
            assert out["table"]["work"] == out["curve"]["work"]
            assert out["table"]["peak"] == out["curve"]["peak"]
            assert limit is None or out["curve"]["bytes"] <= limit
            results.append(out)
    return dict(ledger_ns=setup,rows=results),packets


def report(data):
    rows = data["rows"]
    for name,a,b in (("development",0,14),("comparison",14,168),("all",0,168)):
        calls = [x for x in rows if a<=x["i"]<b]
        group = [x for x in calls if x["rotation"]==0]
        assert len(calls)==2*(b-a) and len(group)==b-a
        print(name,"maps, knots, distinct requests",len(group),
              sum(x["knots"] for x in group),sum(x["queries"] for x in group))
        print("  bytes old / table / curve / smaller",sum(x["original"] for x in group),
              *(sum(x[k]["bytes"] for x in group) for k in NAMES),
              sum(min(x[k]["bytes"] for k in NAMES) for x in group))
        good = [x for x in group if x["limit"] is not None and x["limit"]<x["table"]["bytes"]]
        assert all(x["curve"]["bytes"]<x["table"]["bytes"] for x in good)
        print("  sufficient / actually smaller / equal",len(good),
              sum(x["curve"]["bytes"]<x["table"]["bytes"] for x in group),
              sum(x["curve"]["bytes"]==x["table"]["bytes"] for x in group))
        print("  logical states / peak",sum(x["table"]["work"] for x in group),
              max(x["table"]["peak"] for x in group))
        def seconds(v):
            return f"{v/10**9:.6f}"
        print("  prep / bound s",*(seconds(sum(x[k] for x in calls)) for k in ("setup","predict")))
        for k in NAMES:
            print(" ",k,"build / integrity / load / lookup / extra audit s",
                  *(seconds(sum(x[k]["ns"][t] for x in calls))
                    for t in ("build","integrity","load","lookup")),
                  seconds(sum(x[k]["audit"] for x in calls)))
            for r in (0,1):
                z = [x[k]["ns"] for x in calls if x["rotation"]==r]
                print("    rotation",r,"total / post-build",
                      seconds(sum(sum(t.values()) for t in z)),
                      seconds(sum(t["load"]+t["lookup"] for t in z)))
        print("  curve faster, construction through all replies / from retained bytes",
              sum(sum(t["curve"]["ns"].values()) < sum(t["table"]["ns"].values()) for t in calls),
              sum(sum(t["curve"]["ns"][i] for i in ("load","lookup")) <
                  sum(t["table"]["ns"][i] for i in ("load","lookup")) for t in calls))
        if name=="all":
            large = [(t["i"],t["knots"],t["table"]["bytes"],t["curve"]["bytes"])
                     for t in group if t["curve"]["bytes"]>=t["table"]["bytes"]]
            print("  curve at least as big (ID, knots, table, curve)",large)
            out = max(group,key=lambda t:t["knots"])
            print("  most knots",out["i"],out["knots"],out["limit"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--capture",type=Path,help="create new receipt directory")
    ap.add_argument("--timing",action="store_true",help="tabulate pinned clocks only")
    arg = ap.parse_args()
    if arg.timing:
        assert arg.capture is None
        report(loads((HERE/"saved"/"pairs.json").read_bytes()))
        return
    data,packets = experiment()
    if arg.capture:
        arg.capture.mkdir(exist_ok=False)
        with (arg.capture/"pairs.json").open("x") as f:
            f.write(dumps(data,sort_keys=True,separators=(",",":"))+"\n")
        for k in NAMES:
            with (arg.capture/(k+".bin")).open("xb") as f:
                for i in range(168):
                    f.write(packets[i,k])
        report(data)
        return
    pinned = loads((HERE/"saved"/"pairs.json").read_bytes())
    for x,y in zip(data["rows"],pinned["rows"],strict=True):
        for z in (x,y):
            del z["setup"], z["predict"]
            for k in NAMES:
                del z[k]["ns"], z[k]["audit"]
        assert x==y
    for k in NAMES:
        assert (HERE/"saved"/(k+".bin")).read_bytes() == b"".join(packets[i,k] for i in range(168))
    print("Reproduced both rotations on all 168 exact loss tables, excluding clocks.")


if __name__ == "__main__":
    assert __debug__
    main()
