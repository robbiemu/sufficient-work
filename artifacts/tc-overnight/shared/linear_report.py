"""Check retained links, rank implications, forced costs and restricted frontier.

Private activation and weight entries are absent. The source minors themselves
are certified by the measurement implementation on the original arrays.
"""
from collections import Counter
from fractions import Fraction as F
import json
import math

import budget
import frontier as fr
import fixed_query as fq
from shear_report import ROOT, MODULI, read, unique


BASE = ROOT/"shears"


def group(name,fields):
    p = BASE/(name+".json")
    data = read(p)
    assert data["code"] == budget.digest(ROOT/(name.replace("-","_")+".py"))
    assert data["previous"] == budget.digest(BASE/"obstruction.json")
    ref = read(BASE/"shear-thin-000.json")["run"]
    assert data["activation"] == ref["activation"] and data["sources"] == ref["sources"]
    for key,value in data["run"].items():
        if not key.endswith("_s"):
            assert value == ref[key]
    assert 0 < data["peak_kib"] < 8388608
    if name=="fixed-loss":
        assert data["linear"]==budget.digest(ROOT/"linear_rank.py")
    samples = data["results"]
    assert data["checked"]==len(samples)
    times = {}
    for k in ("read","encode","check",*fields):
        v = [row[k+"_s"] for row in samples]
        assert all(math.isfinite(x) and x>=0 for x in v)
        times[k] = math.fsum(v)
    assert all(sum(row[k+"_s"] for k in times)<=row["all_s"]+1e-6 for row in samples)
    assert data["wall_s"]>=data["setup_s"]+math.fsum(row["all_s"] for row in samples)
    times.update(wall=data["wall_s"],setup=data["setup_s"],peak_kib=data["peak_kib"],
                 sha256=budget.digest(p))
    for row in samples:
        assert row["source"]==f"shear-thin-{row['pos']:03d}.json"
        assert row["parent"]==budget.digest(BASE/row["source"])
    return {r["pos"]:r for r in samples},times


def check(r,m,k,s,n,restricted):
    assert (r["m"],r["k"],r["s"])==(m,k,s)
    q = r["proof"]
    assert q["certified"]
    p = q["prime"]
    assert [t[0] for t in q["failed"]]+[p]==list(MODULI[:len(q["failed"])+1])
    f,c = q["frame"],q["check"]
    assert f["left"]==k-s-(64 if restricted else 0)
    assert f["right"]==(s+64 if restricted else k)
    assert n<=f["left"]*s
    unique(f["kept"],64)
    unique(f["pivot"],f["right"])
    assert len(f["pivot"])==len(f["kept"]) and 0 < f["det"] < p
    free = sorted(set(range(f["right"]))-set(f["pivot"]))
    assert len(free)>=s and free[:s]==f["piv"]
    assert math.prod(math.factorial(j) for j in range(1,s+1))%p==f["detfree"]!=0
    assert c["block"]==384 and len(c["pivots"])==math.ceil(n/384)
    assert all(0<d<p for d in c["pivots"]) and math.prod(c["pivots"])%p==c["det"]!=0
    assert len(bytes.fromhex(c["residue_sha256"]))==32
    return c["det"]


def recovered(curve,packet,delta):
    """Undo forced choices and check the digest of the old full free staircase."""
    da,db,flip,trade = delta
    (x,y,j), = trade
    assert y>0>x
    held = budget.read_points(curve,"deterministic")
    hull = budget.read_points(curve,"expected")
    assert fr.staircase(held) and fr.hull(held)==hull
    base = [(b-db,a-da,t^flip) for b,a,t in held]
    points = fr.transition(base,y,-x,1<<j)
    assert len(points)==packet["count"]
    assert fr.curve_digest(points)==packet["deterministic_sha256"]
    assert fr.curve_digest(fr.hull(points))==packet["mixed_sha256"]
    assert curve["work"]["expanded"]==2*sum(curve["work"]["sizes"][:-1])
    return dict(points=len(held),expected=len(hull),old=len(points),old_expected=packet["mixed_count"],
                added_first=-x,added_second=y,trade_row=j,expanded=curve["work"]["expanded"])


def price(i,old,r,prev):
    fixed = prev["fixed"]
    m,k,*_ = old["costs"]["sizes"]
    factors = r["factors"]
    assert [v["row"] for v in factors]==fixed["blocked"]==fixed["zero_delta"]
    assert factors[0]["bit"]==fixed["bit"] and factors[0]["twice_constant"]==fixed["twice_constant"]
    assert all(int(F(t["twice_constant"])<0)==t["bit"] for t in factors)
    det = check(r,m,k,prev["wider"]["rank"],m-len(factors),True)
    rows = old["costs"]["rows"]
    packet = old["results"]["row"]
    delta = fq.shifts(rows,factors)
    da,db,flip,trade = delta
    unit = budget.ticks(old["costs"])
    data = dict(blocked=len(factors),joint_loss=flip.bit_count(),first=str(da*unit),second=str(db*unit),
                free_min_first=str(packet["last"][1]*unit),free_min_second=str(packet["first"][0]*unit),
                forced_min_first=str((packet["last"][1]+da-sum(min(0,x) for x,y,j in trade))*unit),
                forced_min_second=str((packet["first"][0]+db-sum(min(0,y) for x,y,j in trade))*unit),
                det=det,first_blocked_bad=bool(flip>>factors[0]["row"]&1))
    if trade:
        assert i==83
        data["trade"]=recovered(r["curve"],packet,delta)
    else:
        assert r["curve"] is None
    assert (da==0)==(db==0)==(flip==0)
    for mix in (False,True):
        assert fq.answer(old,r,"below",mix)["status"]=="infeasible"
        for value in ("forced_min_second",):
            res = fq.answer(old,r,data[value],mix)
            assert res["status"]=="optimal" and res["second"]==data[value]
        loose = sum(max(v[0][1],v[1][1]) for v in rows)*unit
        res = fq.answer(old,r,str(loose),mix)
        assert res["status"]=="optimal" and res["first"]==data["forced_min_first"]
    return data


def study():
    reports = ROOT.parent/"reports"
    shear = read(reports/"shear.json")["phases"]
    support = read(reports/"support.json")
    past = {t["pos"]:t for t in read(BASE/"obstruction.json")["results"]}
    linear,t1 = group("linear-rank",("linear",))
    fixed,t2 = group("fixed-loss",("force","linear","reduced"))
    assert sorted(fixed)==[i for i,t in past.items() if t["fixed"]["blocked"]]
    assert sorted(linear)==[i for i,t in past.items()
                            if not t["fixed"]["blocked"] or not t["wider"]["certified"]]
    spans = {(row["phase"],row["pos"]):row for row in support["span"]}
    rows = []
    for i in range(168):
        old = budget.load(i)
        m,k,*_ = old["costs"]["sizes"]
        row = dict(pos=i,m=m,k=k,layer=old["layer"],name=old["name"])
        for stage,w in (("tile",64),("thin",1)):
            seen = shear[stage]["rows"][i]
            assert seen["pos"]==i
            prior = seen["sparse"]
            g = m//w
            s = next(j for j in range(1,k//2+1) if j*(k-j)>=g)
            assert k-s>=64 and prior["rank"]==s
            if "minor" in prior:
                origin,det = "original",prior["minor"]
            elif (stage,i) in spans:
                z = spans[(stage,i)]
                assert z["rank"]==s
                origin,det = "basis",z["minor"]
            else:
                assert stage=="thin" and i in past
                wider = past[i]["wider"]
                assert wider["rank"]==s
                if i in linear:
                    result = linear[i]
                    restricted = result["restricted"]
                    assert restricted==wider["certified"]
                    origin = "short" if restricted else "dense"
                    det = check(result,m,k,s,m,restricted)
                    if not restricted:
                        blocked = result["zero_delta"]+result["zero_left"]
                        assert min(blocked)==result["first"]
                        bit = int(F(result["twice_constant"])<0)
                        assert int(result["excluded"],16)==(1-bit)<<result["first"]
                        row["also_blocked_on_wider"] = sorted(set(blocked))
                else:
                    assert wider["certified"]
                    origin,det = "wider",wider["response"]["det"]
            assert det
            row[stage] = dict(rank=s,source=origin,det=det)
        if i in fixed:
            row["restricted"] = price(i,old,fixed[i],past[i])
        rows.append(row)
    summary = {}
    for step in ("thin","tile"):
        summary[step] = {key:dict(Counter(r[step][key] for r in rows))
                         for key in ("source","rank")}
    losses = [r["restricted"] for r in rows if "restricted" in r]
    summary["short"] = dict(negative=len(losses),positive=len(rows)-len(losses),
                            forced=sum(r["blocked"] for r in losses),
                            worse_rows=sum(r["joint_loss"] for r in losses),
                            worse=sum(r["joint_loss"]>0 for r in losses),
                            first_worse=sum(r["first_blocked_bad"] for r in losses))
    return dict(summary=summary,rows=rows,costs=dict(linear=t1,fixed=t2))


if __name__=="__main__":
    print(json.dumps(study(),indent=1,sort_keys=True))
