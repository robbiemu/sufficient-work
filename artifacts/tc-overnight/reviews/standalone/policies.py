"""Exercise the real query, batch, gate, fallback and resume paths with synthetic inputs."""
from collections import Counter
from itertools import combinations, product
import json
from math import fsum
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import ModuleType, SimpleNamespace
from unittest.mock import patch

if not __debug__:
    raise RuntimeError("enable assertions")
root = Path(sys.argv[1]).resolve()
sys.path[:0] = [str(root/"t"),str(root/"checks")]
import torch
import night_deploy as live
import night_panel as engine

torch.set_num_threads(1)
torch.set_num_interop_threads(1)
old = ModuleType("initial")
old.__file__ = str(root/"reviews/initial/t/night_deploy.py.txt")
exec(compile(Path(old.__file__).read_bytes(),old.__file__,"exec"),vars(old))
names = ("full","head","rectangle","weighted","pairs","uniform")
ids = list(range(64))
draws = json.loads((root/"plans/draws.json").read_bytes())


def failure_replays(driver):
    missed = 0
    for q, h, f in [(0.,1.,1.),(float("inf"),1.,1.),(1.,float("nan"),1.),(1.,1.,float("inf"))]:
        obj = SimpleNamespace(emb=SimpleNamespace(readout=SimpleNamespace(dot=lambda _:q)))
        def fake(*args,folded):
            folded.append(h)
            return {0:[1.,1.,f]},[]
        with patch.object(driver,"batches",fake):
            try:
                driver.call(None,None,obj,1.,[0],True,[],[])
            except ArithmeticError:
                continue
            missed += 1
    return missed


def restarts(driver):
    # These are invented receipts in an isolated fixture. No panel, model or host calls.
    cases = ["same_method","same_order","same_rule","head","full"]
    refused = 0
    with TemporaryDirectory() as temp:
        where = Path(temp)
        panel = where/"audit-00.json"
        panel.write_text("{}")
        details = dict(source={},draw_sha256="example",panels_sha256="example")
        run = dict(**details,driver=driver.digest(driver.__file__),rotation=0,
                   extra=driver.digest(root/"t/night_extra.py"))
        for bad in [None,*cases]:
            check = {k:True for k in cases[:3]}
            check.update({k:dict(same_restriction=True) for k in cases[3:]})
            if bad in cases[:3]:
                check[bad] = False
            if bad in cases[3:]:
                check[bad]["same_restriction"] = False
            for method in names:
                receipt = dict(subject=draws["audit"][0],method=method,run=run,
                               panel=driver.digest(panel),validation=check)
                (where/f"timing-0-00-{method}.json").write_text(json.dumps(receipt))
            args = ["fixture","--rotation","0","--first","0","--count","1","--output",temp]
            with (patch.object(sys,"argv",args),patch.object(driver,"source",return_value={}),
                  patch.object(driver,"prepare",return_value=(None,None,draws,None,details.copy())),
                  patch.object(driver,"load_model",return_value=None),
                  patch.object(driver,"poll",side_effect=AssertionError("unexpected new work"))):
                try:
                    driver.main()
                except ArithmeticError:
                    assert bad is not None
                    refused += 1
    return refused


def ranked(values):
    return sorted(ids,key=values.__getitem__,reverse=True)


def reference(h, f, d):
    ho, fo = ranked(h), ranked(f)
    a = [i for i in d["order"] if ho.index(i)<16][:10]
    b = [i for i in d["order"] if ho.index(i)>=16][:22]
    u = d["order"][:32]
    p = sorted({i for edge in d["pairs"] for i in edge})
    def count(edges):
        return sum((ho.index(i)<ho.index(j)) != (fo.index(i)<fo.index(j)) for i,j in edges)
    x,y,z = (count(e) for e in (combinations(a,2),combinations(b,2),product(a,b)))
    w = 646*x+905*y+764*z
    un, pn = count(combinations(u,2)),count(d["pairs"])
    return dict(rectangle=(a+b,dict(probes=32,crossings=z,approve=z<=1)),
                weighted=(a+b,dict(probes=32,components=[x,y,z],statistic=w,approve=w<=26000)),
                uniform=(u,dict(probes=32,discordant=un,approve=un<=48)),
                pairs=(p,dict(probes=len(p),discordant=pn,approve=pn==0)))


class Vector:
    def __init__(self, values, group):
        self.x = [values[i] for i in group if i is not None]
    def dot(self, other):
        if self is other:
            return torch.ones(len(self.x) or 1,dtype=torch.float64)
        assert not other.x
        return torch.tensor(self.x,dtype=torch.float64)


def check(h, f, draw):
    logs, approved = [], {}
    def synthetic(model, group, full):
        logs.append(("full" if full else "head",group))
        out = Vector(f if full else h,group)
        if full:
            out.emb = SimpleNamespace(readout=Vector(h,group))
        return out,dict(count=len(group))
    ref = reference(h,f,draw)
    canonical = dict(metrics=dict(tests={k:ref[k][1] for k in ("rectangle","pairs")}))
    for kind, v in (("head",h),("full",f)):
        canonical[kind] = dict(rows=[[1,1,x] for x in v],order=ranked(v))
    for name in names:
        logs.clear()
        with patch.object(engine,"evaluate",synthetic), patch.object(engine,"poll",return_value=None):
            r = live.run(None,[None,*ids],draw,name)
        pilot, gate = ref.get(name,([],None))
        target = ("head" if gate["approve"] else "full") if gate else name
        assert r["gate"] == gate and r["using"] == target
        assert r["ranking"] == canonical[target]["order"]
        approved[name] = target
        expected = []
        def issue(kind,group):
            for start in range(0,len(group),4):
                block = group[start:start+4]
                expected.append((kind,block+[block[-1]]*(4-len(block))))
        after_head = name in ("rectangle","weighted")
        if name=="head" or after_head:
            expected.append(("head",[None]))
            issue("head",ids)
        if name!="head":
            expected.append(("full",[None]))
            issue("full",pilot or ids)
            if gate and (not after_head or target=="full"):
                issue(target,[i for i in ids if i not in pilot])
        assert logs == expected
        for kind,v in (("head",h),("full",f)):
            groups = [g for k,g in logs if k==kind and g!=[None]]
            observed = {i for g in groups for i in g}
            if kind=="head" and name in ("pairs","uniform"):
                observed.update(pilot)
            assert r[kind] == {i:v[i] for i in observed}
            assert r["physical"][kind] == len(groups)*4
        subordinate = [t["wall"] for t in r["queries"].values()]
        subordinate.extend(b["wall"]+b["audit"] for x in r["log"] for b in x["blocks"])
        assert fsum(subordinate)+r["select_ids_s"]+r["check_s"] <= r["decision_s"]+1e-6
        result = live.validate(r,canonical,draw)
        live.require_match(result)
        assert all(result[k]["changed"]==0 for k in ("head","full"))
    return approved,ref


def perm(seq, inv):
    left, out = seq[:], []
    while left:
        p = min(inv,len(left)-1)
        inv -= p
        out.append(left.pop(p))
    assert not inv
    return out


def values(seq):
    return [-seq.index(i)/64 for i in ids]


for i in range(8):
    for r in range(3):
        j = (i+3*(r==2))%6
        turn = names[j:]+names[:j]
        assert live.turn(i,r) == (turn[::-1] if r==1 else turn)
initial = failure_replays(old),restarts(old)
fixed = failure_replays(live),restarts(live)
assert initial == (4,0) and fixed == (0,5)
print("Invalid calls accepted out of 4 and mismatched restarts refused out of 5")
print("initial",*initial,"revised",*fixed)
counts = Counter()
for i,s in enumerate(draws["development"]):
    d = json.loads((root/f"t/panels/development-{i:02d}.json").read_bytes())
    h,f = ([row[2] for row in d[k]["rows"]] for k in ("head","full"))
    out,_ = check(h,f,draws["pilots"][s])
    counts.update(out.items())
draw = dict(order=ids,pairs=[[0,1]]*16)
for seq in (ids,ids[::-1]):
    out,ref = check([0.]*64,values(seq),draw)
    assert ref["pairs"][1] == dict(probes=2,discordant=16*(seq!=ids),approve=seq==ids)
    counts.update(out.items())
for x,y,z,w in [(24,4,9,26000),(17,9,9,26003),(0,0,1,764),(0,0,2,1528)]:
    a,b = perm(ids[:10],x),perm(ids[16:38],y)
    seq = a[:-z]+b[:1]+a[-z:]+b[1:]+ids[10:16]+ids[38:]
    out,ref = check(values(ids),values(seq),draw)
    assert ref["weighted"][1]["statistic"]==w and ref["rectangle"][1]["crossings"]==z
    counts.update(out.items())
for inv in (48,49):
    out,ref = check(values(ids),values(perm(ids[:32],inv)+ids[32:]),draw)
    assert ref["uniform"][1]["discordant"] == inv
    counts.update(out.items())
print("24 turns and",sum(counts.values()),"decisions checked, including padding, folding and fallback")
for name in names:
    print(name,"head",counts[name,"head"],"full",counts[name,"full"])
print("Thresholds tested at 1/2 crossings, 26000/26003 weighted, 48/49 uniform and 16 identical pairs")
