"""Audit the tiny stored indices one projection at a time. No prefix reruns."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import base64
import json
import math
import zlib

import wire as w
import budget


ROOT = w.ROOT
FOLDER = ROOT/"wire"


def verify_book(x,book):
    """Re-evaluate masks by separate chunks without running a search."""
    stride = book["width"]
    raw = zlib.decompress(base64.b64decode(book["data"],validate=True))
    assert sha256(raw).hexdigest()==book["sha256"]
    assert stride==(x["g"]+9)//8 and len(raw)==book["n"]*stride
    coefs = {}
    for arm in x["arms"]:
        tables = []
        for j in range(0,x["g"],6):
            block = [(0,0,0)]
            for r in range(j,min(j+6,x["g"])):
                p = x["tables"][arm][r]
                block = [(z+x["rates"][r][d],b+p[d][1],a+p[d][0])
                         for d in (0,1) for z,b,a in block]
            tables.append(block)
        coefs[arm] = tables
    out = []
    for i in range(0,len(raw),stride):
        tag = int.from_bytes(raw[i:i+stride],"little")
        arm,mask = w.fields(x,tag)
        c = a = b = 0
        for block in coefs[arm]:
            length,second,first = block[mask&63]
            c += length
            b += second
            a += first
            mask >>= 6
        assert not mask
        out.append((w.price(x,c),b,a,tag))
    assert out==w.independent(out)
    return out,len(raw)


def checked(x,study):
    assert study["complete"] and study["stop"] is None
    peak = expanded = held = exhaustive = union = 0
    for arm in x["arms"]:
        e = study["stages"][arm]
        h = e["retained"]
        assert len(h)==x["g"] and min(h)>0
        assert e["expanded"]==2*(sum(h[:-1])+1)
        expanded += e["expanded"]
        peak = max(peak,max(h))
        held += h[-1]
        assert 0<e["framed"]<=h[-1]
        union += e["framed"]
        if x["g"]<=14:
            exhaustive += 1<<x["g"]
    assert peak==study["peak"]<=w.HELD
    assert expanded==study["expanded"]<=w.WORK
    assert study["union"]==union and expanded+held+union==study["verified"]
    assert study["exhaustive"]==exhaustive
    data = {}
    for key in w.POLICIES:
        points,nbytes = verify_book(x,study["books"][key])
        if key=="base":
            assert all(t<(1<<x["g"]) for _,_,_,t in points)
        result = w.describe(x,points,key)
        assert json.loads(json.dumps(result))==study["results"][key]
        assert result["points"]==len(points)==study["books"][key]["n"]
        unit = w.jm.rational_unit(x["units"])
        middle = result["mid"]
        common = result["all_answers"]
        assert [(b,a) for b,a,_,_ in w.curve(points,common-1)]!=x[key]
        rate = F((common-2*x["m"])*8,x["m"]*x["k"])
        data[key] = dict(result,index_bytes=nbytes,rate=str(rate),
                         mid_first=str(middle[0]*unit),bound=str(x["middle"]*unit))
    return data


def summary(rows,key):
    indices = [r[key] for r in rows]
    worst = max(rows,key=lambda r:F(r[key]["rate"]))
    ans = dict(peak=worst["pos"],rate=worst[key]["rate"],limits={},
               all_strict=sum(r["all_answers"]<r["all_masks"] for r in indices),
               points=sum(r["points"] for r in indices),raw_index_bytes=sum(r["index_bytes"] for r in indices))
    for k in ("13","14","15"):
        tests = [y["limits"][k] for y in indices]
        ans["limits"][k] = dict(nonempty=sum(bool(t["values"]) for t in tests),
                                full=sum(t["full"] for t in tests),
                                midpoint=dict(Counter(t["status"] for t in tests)),
                                some_loss=[i for i,t in enumerate(tests) if t["values"] and not t["full"]])
    return ans


def study():
    f = ROOT/"wire-inputs.json"
    code = json.loads(f.read_bytes())
    for name,pin in code["code"].items():
        src = ROOT.parent/"checks" if name=="night_guard.py" else ROOT
        assert budget.digest(src/name)==pin
    receipts = [json.loads(line) for p in sorted(FOLDER.glob("wire*.out"))
                for line in p.read_text().splitlines()]
    assert [r["pos"] for r in receipts]==list(range(168))
    rows = []
    for i,receipt in enumerate(receipts):
        p = FOLDER/f"wire-{i:03d}.json"
        reserve = FOLDER/f"wire-reserve-{i:03d}.json"
        assert receipt["bytes"]==p.stat().st_size and receipt["sha256"]==budget.digest(p)
        assert receipt["completed"]
        raw = json.loads(p.read_bytes())
        assert raw["pos"]==i and raw["pins"]==code["code"]
        assert raw["reserve"]==budget.digest(reserve)
        x = w.acquire(i)
        assert json.loads(reserve.read_bytes())==dict(pos=i,inputs=budget.digest(f),refs=x["refs"])
        assert x["refs"]==code["data"][i]
        info = {k:x[k] for k in ("m","k","g","arms","refs","units","xbytes")}
        assert all(raw[k]==v for k,v in info.items())
        s = raw["study"]
        assert receipt["expanded"]==s["expanded"]
        stats = {k:s[k] for k in ("expanded","peak","verified","exhaustive")}
        times = {k:s[k] for k in ("search_s","verify_s","exhaustive_s","output_s")}
        assert sum(times.values())<=raw["build_s"]+1e-6
        times.update(read_s=raw["read_s"],build_s=raw["build_s"],
                     write_s=receipt["output_s"],elapsed=receipt["elapsed"])
        assert all(math.isfinite(v) and v>=0 for v in times.values())
        assert times["read_s"]+times["build_s"]+times["write_s"]<=times["elapsed"]+1e-6
        assert 0<raw["peak_kib"]<8388608
        rows.append(dict(pos=i,layer=x["layer"],name=x["name"],times=times,
                         peak_kib=raw["peak_kib"],sha256=receipt["sha256"],size=receipt["bytes"],
                         **info,**stats,**checked(x,s)))
    total = {k:sum(r[k] for r in rows) for k in ("expanded","verified","exhaustive","size")}
    total["peak"] = max(r["peak"] for r in rows)
    total["peak_kib"] = max(r["peak_kib"] for r in rows)
    total["times"] = {k:math.fsum(r["times"][k] for r in rows) for k in rows[0]["times"]}
    return dict(total=total,base=summary(rows,"base"),joint=summary(rows,"joint"),rows=rows)


if __name__=="__main__":
    print(json.dumps(study(),indent=1,sort_keys=True))
