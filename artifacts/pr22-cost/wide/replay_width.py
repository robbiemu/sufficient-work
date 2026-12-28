"""Check the retrospective test against the original 7B inputs and exact cells.

Run after replay.py. The two studies share authenticated input and oracle
receipts. This file never reads a model, invokes a kernel or runs a timer.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from analyze import MASK, PRICED, Rotation, add, condition
from cohort import budgets
from inputs import capture, read
from ledger import Ledger
from prefix import account
from replay import layout, masks, path, prove_floor, read_ref, source_files
from transcript import replay
from wide_rules import OPTIONS, DISPATCH, EXTRA, rule, schedule

ALL_PRICED = PRICED + DISPATCH[:1]
ALL_MASK = MASK + DISPATCH
ORDERS = range(4)
MODEL = "qwen7"
POP = "refresh"


def check_fixture(root,plan):
    folder = root/"width-qwen7-refresh"
    first,stamp = read(folder/"activation-check.json.gz")
    expected = [[0,14,14,67108864,128],[0,14,14,167772160,128]]
    assert first["result"]==dict(repair=expected,compact=expected,
                                 **{"too many bits":"dyadic","too much mass":"dyadic"})
    assert set(first["extra"])==set(EXTRA)
    for name,digest in first["extra"].items():
        f = plan/name if plan!=HERE.parent else (
            plan/name if name in ("test_products.py","routes.json") else HERE/name)
        assert sha256(f.read_bytes()).hexdigest()==digest, name
    source_files(first["source"],read(root/"build.json")[1])
    config,policy = read(plan/"routes.json")
    assert config[MODEL]["route"]=="repair"
    return dict(source=first["source"],extra=first["extra"],check=stamp,policy=policy)


def trace(z):
    # This comparison is independent of the production cut diagnostics.
    # Did either run call the solver with different logical cells?
    return [(a["request"],a["mode"],a["side"],a["mask"],c["pin"])
            for a,c in zip(z["calls"][:z["ordinary"]],z["cells"][:z["ordinary"]],strict=True)]


def scan(p,k,first,stats):
    events = p["recuts"]
    assert len(events)<=p["n"]//32
    if events:
        assert k==18944 and first and p["mode"]=="exact"
    for event in events:
        stats["attempted"] += 1
        assert type(event["success"]) is bool
        if event["success"]:
            assert event["cuts"]
            stats["passed"] += 1
        else:
            assert p["route"]=="dyadic" and p["reason"]=="digits"
        last = -1
        for j,start,cut,high,low in event["cuts"]:
            assert last<j<32 and 13<=start<=cut<=26
            assert high>0 and low>=0 and max(high,low)*((1<<19)-1)<1<<53
            last = j
            stats["rows"] += 1
            stats["later"] += int(cut>start)
            stats[f"shift_{cut}"] += 1


def compare_parts(arm,base,m,k,stats):
    old = base["calls"][:base["ordinary"]]
    if trace(arm)!=trace(base):
        stats["changed_trace"] += 1
    assert base["method"]==arm["method"]
    assert base["replies"]==arm["replies"] or arm["method"]=="float"
    chunk = max(1,min(32,8500000//(64*k)))*64
    for j,c in enumerate(arm["calls"]):
        assert len(c["pieces"])==(m+chunk-1)//chunk
        same = j<len(old) and all(old[j][key]==c[key] for key in ("request","mode","side","mask"))
        for i,p in enumerate(c["pieces"]):
            scan(p,k,i==0,stats)
            if p["fallback"]:
                stats["dyadic"] += 1
                stats["dyadic_ns"] += p["ns"]["fallback"]
            if same:
                prev = old[j]["pieces"][i]
                if prev["fallback"] and not p["fallback"]:
                    assert prev["reason"]=="digits" and k==18944
                    stats["saved"] += 1
                if p["fallback"] and not prev["fallback"]:
                    stats["new"] += 1
    for c in old:
        for p in c["pieces"]:
            if p["fallback"]:
                stats["old_dyadic"] += 1
                stats["old_dyadic_ns"] += p["ns"]["fallback"]


def rotations():
    return {key:[Rotation() for _ in ORDERS] for key in OPTIONS}


class Result:
    def __init__(self):
        self.arms = rotations()
        self.layers = {}
        self.families = defaultdict(rotations)
        self.stats = {(v,r):Counter() for v in OPTIONS for r in ORDERS}
        self.starts, self.carry = {}, []
        self.common = Counter()

    def layer(self,root,line,identity):
        i,offset,groups = line
        z = read(path(root,"width",MODEL,i,POP))[0]
        orig = read(path(root,"trial",MODEL,i,POP))[0]
        ref,code = read_ref(root,MODEL,POP,i,identity["capture"])
        old,prev = read(path(root,"previous",MODEL,i))
        before,prior = read_ref(root,MODEL,"prior",i,capture(root,MODEL,"prior")[1])
        assert not z.get("unknown") and not old.get("unknown")
        assert set(z["rows"])==set(groups)==set(orig["rows"])
        for key,v in dict(**identity,layer=i,model=MODEL,cohort=POP,route="repair",
                          oracle=code,prior=prev,prior_oracle=prior).items():
            assert z[key]==v
            if key not in ("extra","check"):
                assert orig[key]==v
        self.layers[i] = block = rotations()
        counters = self.common
        start = z["started_unix_ns"]
        assert self.starts.setdefault(start,z["startup_ns"])==z["startup_ns"]
        assert z["elapsed_ns"]>=z["journal_write_ns"]+z["journal_read_ns"]>=0
        for name in ("input_ns","common_poll_ns","raw_release_ns","audit_setup_ns",
                     "journal_read_ns","journal_write_ns","resumed","elapsed_ns"):
            assert z[name]>=0
            counters[name] += z[name]
        counters["peak_kib"] = max(counters["peak_kib"],z["peak_kib"])
        assert 0<=z["resumed"]<=4*len(OPTIONS)*len(groups)
        assert len(z["x_bytes"])==len(z["x_release_ns"])==4
        seen = set()
        sizes = defaultdict(dict)
        for pos,(name,(_,bank,m,k)) in enumerate(groups.items(),offset):
            row = z["rows"][name]
            gold = ref["maps"][name]
            assert not row["stress_count"] and row["pos"]==pos and len(row["passes"])==4
            for key in ("source","converted","bytes","dtype"):
                assert row["load"][key]==gold["load"][key]==orig["rows"][name]["load"][key]
            masks(gold,MODEL,POP,pos,m,k)
            prove_floor(old["maps"][name],before["maps"][name],pos,(m,k))
            asks = budgets(old["maps"][name]["floor"])
            kind = [condition(gold["curve"],b) for b in asks]
            assert len(asks)==64 and row["load"]["ns"]>0
            counters.update(maps=1,read_w=row["load"]["ns"],interior=kind.count("interior"))
            occupied = set()
            for r,trial in enumerate(row["passes"]):
                assert tuple(v["variant"] for v in trial)==schedule(pos,r)
                primary = {v["method"]:v for v in orig["rows"][name]["passes"][r]}
                for a in trial:
                    key = a["variant"]
                    assert a["method"]==rule(key,k) and a["cache_miss"]==(bank not in seen)
                    assert a["state"]==a["post_stress"] and a["ordinary"]==len(a["calls"])
                    assert a["clocks"]["stress"]==a["clocks"]["stress_poll"]==0
                    assert a["clocks"]["setup"]>=a["dispatch_ns"]>=0
                    assert a["release_ns"]>=0 and a["audit_ns"]>=0
                    assert a["state"]["x_arrays"]>=sizes[key,r].get(bank,0)
                    sizes[key,r][bank] = a["state"]["x_arrays"]
                    counters["cells"] += replay(a,row["bounded"],gold,m,k,True,asks,[])
                    counters["float" if key=="float" else "certified"] += len(asks)
                    counters["float_wrong"] += len(a["wrong"])
                    occupied.update(cell["pin"] for c,cell in zip(a["calls"],a["cells"],strict=True)
                                    if c["mode"]!="exact")
                    stats = self.stats[key,r]
                    stats["dispatch_ns"] += a["dispatch_ns"]
                    compare_parts(a,primary[a["method"]],m,k,stats)
                    for group in (self.arms,block,self.families[name]):
                        group[key][r].charge(a,row,kind)
            assert occupied==set(row["bounded"])
            seen.add(bank)
        assert len(seen)==4
        charges,events = account(z["rows"],groups)
        self.carry.extend(dict(layer=i,**q) for q in events)
        for (key,r),vec in charges.items():
            add(self.arms[key][r].carry,vec)
            add(block[key][r].carry,vec)
        for r,times in enumerate(z["x_release_ns"]):
            assert set(times)==set(z["x_bytes"][r])==set(OPTIONS)
            for key,duration in times.items():
                assert duration>=0 and z["x_bytes"][r][key]==sum(sizes[key,r].values())
                for data in (self.arms,block):
                    a = data[key][r]
                    a.accounted["x_release"] += duration
                    a.high["layer_cache"] = max(a.high["layer_cache"],z["x_bytes"][r][key])

    def finish(self,log):
        t = self.common
        assert t["certified"]==182*4*12*64 and t["float"]==182*4*64 and t["maps"]==182
        t["starts"] = sum(self.starts.values())
        t["resident"] = t["input_ns"] + t["read_w"]
        t["shared"] = t["resident"] + t["starts"] + t["common_poll_ns"]
        t["previous"] = log.get(MODEL,"previous","prior","hold")
        t["capture"] = log.get(MODEL,"capture",POP)
        t["prior_forward"] = log.get(MODEL,"capture","prior")
        assert min(t["previous"],t["capture"],t["prior_forward"])>0
        t["cold"] = t["shared"] + t["previous"] + t["capture"] + t["prior_forward"]
        t["check"] = log.get(MODEL,"width_check")
        t["worker"] = log.get(MODEL,"width")
        t["stops"] = log.get(MODEL,"width",stopped=True)+log.get(MODEL,"width_check",stopped=True)
        t["billed"] = t["shared"] + t["raw_release_ns"]
        assert log.width==t["worker"]+t["check"]
        for v in self.arms.values():
            for a in v:
                t["billed"] += a.raw[-1]+a.accounted["audit"]+release(a)
                assert a.accounted["maps"]==182 and a.carry[-1]==0
        # Includes interrupted work, startup in attempts without a committed
        # layer, journaling, independent input checks and receipt production.
        t["residual"] = t["worker"]-t["billed"]
        assert t["residual"]>=0


def release(a):
    return a.accounted["release"]+a.accounted["x_release"]


def validate(root,plan,ledger):
    setup = check_fixture(root,plan)
    setup["capture"] = capture(root,MODEL,POP)[1]
    out = Result()
    for line in layout(MODEL,"hold"):
        out.layer(root,line,setup)
    ledger.completions(root,{(MODEL,POP,"hold",i) for i in out.layers},"width")
    out.finish(ledger)
    return out


def parser():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=HERE.parent/"receipts")
    p.add_argument("--plan",type=Path,default=HERE.parent)
    p.add_argument("--log",type=Path,default=HERE.parent/"worker.json")
    p.add_argument("--fresh-stop-utc", type=int,
                   help="authorized Unix stop for a separate future run, in seconds")
    return p


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    args = parser().parse_args()
    result = validate(args.root,args.plan.resolve(),Ledger(args.log, fresh_stop_utc=args.fresh_stop_utc))
    print(json.dumps(result.common,sort_keys=True))
