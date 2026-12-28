"""Replay every paired development decision and the predeclared scale-up test."""
import argparse
from collections import Counter
from pathlib import Path

from analyze import PRICED, Rotation, condition, runs
from cohort import budgets
from prefix import account
from inputs import HERE, read, check_files
from replay import layout, path, source_files, masks
from transcript import replay

PAIRS = {"fused":"bounded_cost", "endpoint":"price_first"}
OPTIONS = PRICED + tuple(PAIRS)


def assess(root, model, plan_dir=HERE):
    binary, pin = read(root/"fused-build.json.gz")
    build = read(root/"build.json")[1]
    source_files(binary["source"],build)
    scripts = dict(binary["scripts"])
    policy = scripts.pop("routes.json")
    assert read(plan_dir/"routes.json")[1] == policy
    check_files(scripts)
    summary = Counter()
    visits = {key:[Rotation() for _ in range(4)] for key in OPTIONS}
    for i, pos, groups in layout(model,"dev"):
        source, before = read(path(root,"previous",model,i))
        ref, target = read(path(root,"oracle",model,i,"refresh"))
        original, _ = read(path(root,"trial",model,i,"refresh"))
        data, _ = read(path(root,"paired",model,i))
        assert original["policy"] == policy
        assert data["source"] == binary["source"] and data["paired"] == pin
        assert data["oracle"] == target and data["prior"] == before
        for k in ("layer","prior_oracle","route","cohort","model","capture","source"):
            assert data[k] == original[k]
        assert set(groups) == set(data["rows"]) and len(OPTIONS) == 10
        carry, events = account(data["rows"],groups)
        assert not any(key in PAIRS for key,rotation in carry)
        summary["extra_stages"] += len(events)
        summary.update(maps=len(groups),read_ns=data["input_ns"],resumed=data["resumed"])
        seen = set()
        for j,(name,(_,bank,m,k)) in enumerate(groups.items(),pos):
            row = data["rows"][name]
            assert row["pos"]==j and len(row["passes"])==4
            assert all(row["load"][q]==v for q,v in original["rows"][name]["load"].items() if q!="ns")
            gold = ref["maps"][name]
            masks(gold,model,"refresh",j,m,k)
            asks = budgets(source["maps"][name]["floor"])
            stress = [b+e for b,_,_ in gold["curve"] for e in (-1,0,1)]
            kinds = [condition(gold["curve"], b) for b in asks]
            assert len(stress)==row["stress_count"]
            occupied = set()
            summary.update(read_ns=row["load"]["ns"],knots=len(gold["curve"]))
            for r, trial in enumerate(row["passes"]):
                start = (j+5*(r//2)) % len(OPTIONS)
                order = OPTIONS[start:]+OPTIONS[:start]
                assert tuple(a["variant"] for a in trial) == (order if r%2==0 else order[::-1])
                for a in trial:
                    key = a["variant"]
                    assert a["method"] == PAIRS.get(key,key) and a["cache_miss"] == (bank not in seen)
                    checked = replay(a,row["bounded"],gold,m,k,model=="qwen7",asks,stress,
                                     paired=key in PAIRS)
                    summary.update(cells=checked,ordinary=len(asks),boundary=len(stress))
                    visits[key][r].charge(a,row,kinds)
                    for call, check in zip(a["calls"],a["cells"],strict=True):
                        if call["mode"]!="exact":
                            occupied.add(check["pin"])
            assert set(row["bounded"])==occupied
            seen.add(bank)
    return visits,summary


def compare(visits, count, tier="free"):
    return [(visits["fused"][r].raw[count-1],
             *min((getattr(visits[k][r],tier)[count-1],k) for k in visits if k!="fused"))
            for r in range(4)]


def wins(visits, count):
    return sum(a<b for a,b,_ in compare(visits,count))


def winning_orders(visits, count):
    return {r for r,(cost,rival,_) in enumerate(compare(visits,count)) if cost<rival}


def passes(visits):
    # Use the stricter paired interpretation, the same three orders at
    # both endpoints. This is the decision fixed before worker pilots.
    return len(winning_orders(visits,1) & winning_orders(visits,64)) >= 3


def show(root,model,plan_dir):
    v,c = assess(root,model,plan_dir)
    print(model,dict(c))
    for n in (1,64):
        print(n, "paired gross and fastest discounted rival, in ms from captured inputs",
              [(round((a+c["read_ns"])/1e6,3),round((b+c["read_ns"])/1e6,3),m)
               for a,b,m in compare(v,n)])
    print("at least 3 of 4 rotations at prefixes",runs(n for n in range(1,65) if wins(v,n)>=3))
    print("4 of 4 prefixes",runs(n for n in range(1,65) if wins(v,n)==4))
    print("joint winning rotations",sorted(winning_orders(v,1) & winning_orders(v,64)))
    print("gate",passes(v))
    return passes(v)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=HERE/"receipts")
    p.add_argument("--plan",type=Path,default=HERE)
    args = p.parse_args()
    small = [show(args.root,model,args.plan) for model in ("qwen","pythia")]
    print("continue to 7B development",all(small))
    large = (args.root/"paired-qwen7").exists()
    if large:
        assert all(small)
        show(args.root,"qwen7",args.plan)
