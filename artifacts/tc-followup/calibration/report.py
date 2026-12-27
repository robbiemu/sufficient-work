"""Validate the fixed Qwen enrollment, packets, staircases, accounting and decisions."""
import argparse
from collections import Counter,defaultdict
from hashlib import sha256
import gzip
import json
from math import fsum, isclose
from pathlib import Path
from statistics import median
import packet as pkt
from packet import bs,ls

HERE = Path(__file__).resolve().parent
X = HERE.parent
OLD = X.parent/"tc-overnight"
ORDER = [0,12,*(j for j in range(24) if j not in (0,12))]
SHAPES = [("q","qkv",896,896),("k","qkv",128,896),("v","qkv",128,896),
          ("o","o",896,896),("gate","gate_up",4864,896),("up","gate_up",4864,896),
          ("down","down",896,4864)]
PHASES = ["activation","weight","original","decision","kernel","losses","packets","direct_check"]


def digest(buf):
    return sha256(buf).hexdigest()


def read(path):
    buf = path.read_bytes()
    return json.loads(gzip.decompress(buf) if path.suffix==".gz" else buf)


def check_code(deps,common):
    for key,value in deps.items():
        if key in common:
            assert value==common[key],key
        else:
            src = [p/key for p in (HERE,X/"plans",X/"worker",OLD/"checks",OLD/"t",OLD/"shared")
                   if (p/key).is_file()]
            assert len(src)==1 and digest(src[0].read_bytes())==value,key
            common[key] = value


def check_clocks(rec, dev, seen):
    pos = rec["pos"]
    labels = ["dense","activation","weight"] if dev else ["dense","guard"]
    j = pos%len(labels)
    cycle = labels[j:]+labels[:j]
    assert len(rec["passes"])==2
    for trial,order in zip(rec["passes"],(cycle,cycle[::-1]),strict=True):
        assert [p["method"] for p in trial]==order
        for p in trial:
            assert p["cache_miss"]==(rec["bank"] not in seen)
            method = p["method"]
            tests = {}
            if method=="guard":
                method="dense"
                for mode in ("activation","weight"):
                    n,total = rec["census"][mode]
                    tests[mode] = [n,total]
                    if 400*n<=total:
                        method=mode
                        break
            assert tests==p["tests"] and method==p["actual"]
            s = p["seconds"]
            assert min(s.values())>=0
            for k,v in [("total",PHASES),("through",PHASES[:-1])]:
                assert isclose(fsum(s[a] for a in v),s[k],abs_tol=1e-10)
    if dev:
        assert all(len(rec["bench"]["seconds"][z])==9 for z in labels)
    seen.add(rec["bank"])


def replay(rec, sol, save):
    blocks = rec["blocks"]
    m,k = rec["shape"]
    table_digest = digest(json.dumps(blocks,separators=(",",":")).encode())
    assert table_digest==sol["inputs"]["table"]==rec["check"]["table"]
    packets = rec["check"]["packets"]
    assert packets==bs.five(blocks,m,k)
    data = pkt.serialize(blocks,m,k)
    shape,records = pkt.parse(data)
    assert shape==(m,k) and packets["hashes"]==[digest(p) for _,_,p in records]
    assert len(data)==sum(packets["bytes"])<=packets["worst_bytes"]==5*ls.fixed_bytes(m,k)
    if save:
        p = save/f'{rec["pos"]:03}.q5'
        if not p.exists():
            with p.open("xb") as f:
                f.write(data)
        assert p.read_bytes()==data
    rows,bias = pkt.restore(records)
    g = len(rows)
    # Verify the independent 8-bit coefficients, not only paired masks.
    for w in [0, *(1<<i for i in range(g))]:
        for x in [0, *(1<<j for j in range(8))]:
            a = pkt.evaluate(records,w,x)
            assert a==bs.direct(blocks,w,x)
            assert a==tuple(u+v for u,v in zip(bs.direct(rows,w,x),bias,strict=True))
    assert sol["outcome"]=="ok" and sol["meter"]["used"]<=bs.LIMIT and sol["meter"]["peak"]<=bs.STATES
    m1,m2 = bs.Meter(),bs.Meter()
    again = bs.both(blocks,m1)
    assert json.loads(json.dumps(again))==sol["curve"]
    shape,front,_ = pkt.recover(data,m2)
    assert shape==(m,k) and front==again["new"]
    if g==2 or (g==14 and rec["pos"]<14):
        assert sol["blind"]==dict(size=len(front),tested=1<<g)
    else:
        assert sol["blind"] is None
    return dict(bytes=len(data),wire=digest(data),coefficient_tests=9*(1+g),
                replay_expansions=m2.used,peak=m2.peak)


def gather(save):
    capture = read(HERE/"qwen-capture.json")
    pins = read(X/"plans/qwen-pins.json")
    compiled = read(HERE/"kernel-build.json")
    assert pins["validation"]==capture["banks"] and len(capture["banks"])==96
    rule = read(HERE/"clip-choice.json")["thresholds"]
    assert rule==[["activation",1,400],["weight",1,400]]
    stamps = {"inputs":capture["digest"],"tiles.so":compiled["binary"]}
    seen = set()
    items = []
    pairs = []
    for j,layer in enumerate(ORDER):
        path = HERE/"clipping"/f"layer-{layer:02}.json.gz"
        record = read(path)
        assert record["number"]==layer and record["plan"]==(None if j<2 else rule)
        check_code(record["code"],stamps)
        assert stamps["tiles.cpp"]==compiled["source"]
        assert set(record["rows"])=={p+"_proj" for p,*_ in SHAPES}
        layer_items = []
        for name,group,m,k in SHAPES:
            key = name+"_proj"
            r = record["rows"][key]
            bank = f"b{layer:02}_{group}"
            i = len(items)
            assert r["shape"]==[m,k] and r["pos"]==i and r["bank"]==bank
            assert r["check"]["packets"]["hashes"][0]==pins["sketches"][i]
            assert r["census"]["weight"][1]==m*k and r["census"]["activation"][1]==64*k
            check_clocks(r,j<2,seen)
            sol = read(HERE/"curves"/f"solve-{i:03}.json.gz")
            s = sol["inputs"]
            assert read(HERE/"curves"/f"reservation-{i:03}.json")==s
            check_code(s["code"],stamps)
            assert s["source"]==digest(path.read_bytes()) and s["pos"]==i and s["name"]==key
            assert s["work"]==bs.LIMIT and s["slots"]==bs.STATES
            bundle = replay(r,sol,save)
            item = dict(r=r,sol=sol,wire=bundle,name=key,layer=layer)
            items.append(item)
            layer_items.append(item)
        pairs.append((record,layer_items))
    assert sorted(seen)==sorted(pins["validation"])
    return pairs


def clocks(layers):
    pairs = [a for rec,bank in layers for a in bank]
    methods = sorted(p["method"] for p in pairs[0]["r"]["passes"][0])
    times = {}
    for method in methods:
        def entry(a,i):
            return next(p for p in a["r"]["passes"][i] if p["method"]==method)
        rows = [[entry(a,i) for a in pairs] for i in range(2)]
        allrows = rows[0]+rows[1]
        times[method] = dict(
            charges={k:[fsum(p["seconds"][k] for p in row) for row in rows]
                     for k in PHASES+["through","total"]},
            actual=dict(Counter(p["actual"] for p in allrows)),
            census=fsum(p["census_s"] for p in allrows),
            cross=fsum(p["cross_check_s"] for p in allrows),
            misses=sum(p["cache_miss"] for p in allrows),
            banks_checked=len({a["r"]["bank"] for a in pairs}))
        assert times[method]["misses"]==2*times[method]["banks_checked"]
    costs = {key:fsum(p["sol"].get(key,0) for p in pairs) for key in ("search_s","blind_s")}
    costs.update(read=fsum(x["read"] for x,_ in layers),
                 layer_total=fsum(x["through"] for x,_ in layers),
                 lattice=fsum(p["r"]["lattice_seconds"] for p in pairs),
                 bench=fsum(p["r"].get("bench",{}).get("total",0) for p in pairs))
    for method in methods:
        def get(p,i,key,m):
            return next(q["seconds"][key] for q in p["r"]["passes"][i] if q["method"]==m)
        denom = fsum(times["dense"]["charges"]["total"])+2*costs["search_s"]
        total = fsum(times[method]["charges"]["total"])+2*costs["search_s"]
        wins = {key:sum(fsum(get(p,i,key,method) for i in (0,1))<
                        fsum(get(p,i,key,"dense") for i in (0,1)) for p in pairs)
                for key in ("through","kernel","total")}
        per_layer = [[fsum(get(p,i,"total",method)-get(p,i,"total","dense") for p in group)
                      for _,group in layers] for i in (0,1)]
        times[method].update(wins=wins,per_layer=per_layer,combined=total,
            delta=total-denom,combined_ratio=total/denom,
            with_read_ratio=(total+2*costs["read"])/(denom+2*costs["read"]))
        if "bench" in pairs[0]["r"]:
            times[method]["median_wins"] = sum(median(p["r"]["bench"]["seconds"][method])<
                median(p["r"]["bench"]["seconds"]["dense"]) for p in pairs)
    return dict(charges=costs,methods=times)


def describe(items):
    switches = defaultdict(lambda:dict(weight=0,fixed=0,actual=0,maps=0))
    summaries = []
    for p in items:
        r,s = p["r"],p["sol"]
        m,k = r["shape"]
        bank = switches[r["bank"]]
        bank.update(source=2*k*64)
        bank["fixed"] += 5*ls.fixed_bytes(m,k)
        bank["weight"] += (m*(4*k+16))//8
        bank["actual"] += p["wire"]["bytes"]
        bank["maps"] += 1
        q = r["check"]["packets"]
        c = s["curve"]
        o,n = c["old"],c["new"]
        change = c["changes"]
        joint = c["joint"]
        summaries.append(dict(pos=r["pos"],name=p["name"],layer=p["layer"],shape=r["shape"],
            groups=m//64,signal_bits=m*(4*k+16)+64*(8*k+16),bank=r["bank"],
            n_old=len(o),n_new=len(n),knots=change["cells"],better=change["improved"],
            entry_gain=change["feasible_gain"]>0,limit_gain=change["endpoint_gain"]>0,
            strict=change["minimum"][0]>0,surviving=joint["remaining_w"],branches=len(joint["branches"]),
            interactions=q["interactions"],nonzero=q["nonzero"],errors=q["errors_reuse"],
            masks=q["grid_tests"],blind=int(s["blind"] is not None),expansions=s["meter"]["used"],
            search_expansions=c["trace"]["used"],slots=s["meter"]["peak"],**p["wire"]))
    def count(key):
        return sum(p[key] for p in summaries)
    census = {k:count(k) for k in ("bytes","coefficient_tests","n_old","n_new","knots","better",
               "entry_gain","limit_gain","strict","interactions","nonzero","errors","masks",
               "blind","expansions","search_expansions","replay_expansions","signal_bits")}
    census.update(maps=len(items), gains=sum(p["better"]>0 for p in summaries),
        original_conflicts=sum(p["n_old"]>1 for p in summaries),
        conflicts=sum(p["n_new"]>1 for p in summaries),
        most_knots=max(p["n_new"] for p in summaries),
        max_slots=max(p["slots"] for p in summaries),
        max_work=max(p["expansions"] for p in summaries),
        branching=dict(Counter(str(p["branches"]) for p in summaries)),
        unique=sum(p["branches"]==1 and p["surviving"]==0 for p in summaries),
        no_gain=[p["pos"] for p in summaries if not p["better"]])
    size = {k:sum(b[k] for b in switches.values()) for k in ("source","fixed","actual")}
    size.update(banks=len(switches))
    for k in ("fixed","actual"):
        size[k+"_smaller"]=sum(b[k]<b["source"] for b in switches.values())
        size[k+"_smaller_maps"]=sum(b["maps"] for b in switches.values() if b[k]<b["source"])
        size[k+"_failures"]=[name for name,b in switches.items() if b[k]>=b["source"]]
    return dict(summary=census,storage=size,banks=switches,maps=summaries)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out",type=Path)
    ap.add_argument("--save",type=Path)
    args = ap.parse_args()
    if args.save:
        args.save.mkdir(exist_ok=True)
    pairs = gather(args.save)
    result = {}
    for group,layers in [("development",pairs[:2]),("comparison",pairs[2:]),("all",pairs)]:
        z = describe([p for layer,v in layers for p in v])
        if group!="all":
            z["time"] = clocks(layers)
        else:
            print(z["summary"])
            print(z["storage"])
        result[group] = z
    data = (json.dumps(result,sort_keys=True,indent=1,allow_nan=False)+"\n").encode()
    if args.out.exists():
        assert args.out.read_bytes()==data
    else:
        with args.out.open("xb") as f:
            f.write(data)
    print("verified",digest(data))


if __name__=="__main__":
    assert __debug__
    main()
