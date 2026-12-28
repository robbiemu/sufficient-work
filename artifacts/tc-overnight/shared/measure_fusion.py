"""One global calibration per policy. Uses only already certified tables."""
import json
import os
from pathlib import Path
import resource
from time import perf_counter

import budget
import fusion
from night_guard import poll


def save_json(path,record):
    with path.open("x") as out:
        print(json.dumps(record,separators=(",",":"),sort_keys=True),file=out)


def main():
    folder = Path("receipt")
    scripts = Path(__file__).resolve().parent
    start = perf_counter()
    poll(force=True)
    old = json.loads((folder/"worker.json").read_bytes())
    pins = {s:budget.digest(scripts/s) for s in ("budget.py","frontier.py","wire.py","joint_menu.py",
                                                 "night_guard.py","fusion.py","measure_fusion.py")}
    assert all(old["scripts"][s]["sha256"]==v for s,v in pins.items() if s not in
               ("fusion.py","measure_fusion.py"))
    ranks = []
    for j in range(48):
        p = folder/f"fused-rank-{j:02d}.json"
        obj = json.loads(p.read_bytes())
        assert obj["idx"]==j and obj["proof"]["certified"]
        ranks.append(budget.digest(p))
    dest = folder/"stack.json"
    draft = dest.with_suffix(".partial")
    assert not dest.exists() and not draft.exists()
    banks,meta = fusion.acquire(folder,poll)
    answers = {}
    for policy in fusion.POLICIES:
        poll(force=True)
        reserve = folder/f"stack-{policy}.reserve"
        save_json(reserve,dict(pins=pins,work=fusion.WORK,memory=fusion.MEMORY,policy=policy))
        answers[policy] = fusion.solve(banks,policy,poll)
        answer = answers[policy]
        print(policy,answer["done"],len(answer["expected"]),len(answer.get("deterministic",())),
              answer["work"]["used"],answer["work"]["peak"],flush=True)
    t = perf_counter()
    obj = dict(pins=pins,meta=meta,ranks=ranks,banks=banks,answers=answers,total_s=t-start,
               peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    save_json(draft,obj)
    assert json.loads(draft.read_bytes())==json.loads(json.dumps(obj))
    os.link(draft,dest)
    draft.unlink()
    print(dest.name,dest.stat().st_size,budget.digest(dest),perf_counter()-t,
          resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("assertions required")
    main()
