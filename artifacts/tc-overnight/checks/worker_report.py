"""Verify recorded resource readings, receipt coverage and observed job spans."""
from collections import Counter
from datetime import datetime
from hashlib import sha256
import json
from pathlib import Path
import re

from night_guard import enough


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
WIRE = HERE/"worker.json"
SHARED = frozenset("capture deficiency fixed linear lowbits obstruction private quant shear tree wire".split())
SELECTION = frozenset("advice audit chunks core dev explicit final four live mix probe resume seal tape timing token".split())


def stamp_ns(entry):
    return int(datetime.fromisoformat(entry["utc"]).timestamp())*10**9


def hashfile(p):
    return sha256(p.read_bytes()).hexdigest()


def study():
    assert hashfile(WIRE)=="83e0205f52129dd029fd7d1ca1dfd931b880214804933fb7bea6ac0ab3722514"
    data = json.loads(WIRE.read_bytes())
    assert data["source"]==hashfile(HERE/"worker_capture.py")
    local = {}
    for folder in ("checks","plans","shared","t"):
        for p in sorted((ROOT/folder).rglob("*")):
            if p.is_file() and ".lake" not in p.parts and "__pycache__" not in p.parts:
                local.setdefault(hashfile(p),[]).append(p)
    positions = {}
    for label in ("files","scripts"):
        for name,meta in data[label].items():
            if name.endswith((".out",".log")) and meta["sha256"] not in local:
                continue
            choices = local[meta["sha256"]]
            assert all(p.stat().st_size==meta["bytes"] for p in choices)
            p = next((p for p in choices if p.name==name),choices[0])
            positions[label+"/"+name] = str(p.relative_to(ROOT))
    results = []
    by_stage = Counter()
    stops = Counter()
    for label,events in data["jobs"].items():
        phase = re.fullmatch(r"([a-z]+)[0-9]+",label)[1]
        assert phase in SHARED | SELECTION
        branch = "shared" if phase in SHARED else "selection"
        times = [stamp_ns(e) for e in events]
        assert times==sorted(times)
        for e in events:
            assert e["pass"]==enough(e)
            assert not e.get("error") and not e.get("deadline")
        assert all(v["pass"] for v in events[:-1])
        meta = data["files"]
        last = max(meta[label+ext]["modified"] for ext in (".out",".log"))
        assert times[-1]<=last<1798105800*10**9
        interval = last-times[0]
        by_stage[phase] += interval
        row = dict(label=label,branch=branch,first=events[0]["utc"],last_ns=last,
                   span=interval/1e9,checks=len(events),blocked=not events[-1]["pass"])
        if row["blocked"]:
            e = events[-1]
            reason = [key for key,v in (("load",e["load1"]>=4),("GPU",e["gpu_pct"]>=15),
                      ("pressure",e["full_avg10"]!="0.00"),("memory",e["available_kib"]<20971520)) if v]
            assert reason
            stops["+".join(reason)] += 1
            row["reasons"] = reason
        results.append(row)
    results.sort(key=lambda r:(r["first"],r["last_ns"]))
    for a,b in zip(results,results[1:]):
        assert a["last_ns"]<int(datetime.fromisoformat(b["first"]).timestamp()+1)*10**9
    summary = {}
    for name,phases,allow in (("selection",SELECTION,27000),("shared",SHARED,9000)):
        chosen = [r for r in results if r["branch"]==name]
        stamps = [v for r in chosen for v in data["jobs"][r["label"]] if v["pass"]]
        total = sum(by_stage[k] for k in phases)/1e9
        assert total<allow
        summary[name] = dict(jobs=len(chosen),span=total,budget=allow,
                     last_block=sum(r["blocked"] for r in chosen),
                     stopped_first=sum(r["blocked"] and r["checks"]==1 for r in chosen),
                     passing=len(stamps),min_available_kib=min(v["available_kib"] for v in stamps),
                     max_load=max(v["load1"] for v in stamps),max_gpu=max(v["gpu_pct"] for v in stamps))
    saved = [p for p in positions if p.startswith("files/") and not p.endswith((".out",".log"))]
    assert len(saved)==len(data["files"])-2*len(results)
    return dict(summary=summary,stops=dict(stops),nonlog_files=len(saved),scripts=len(data["scripts"]),
                stages={k:v/1e9 for k,v in sorted(by_stage.items())},jobs=results)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("assertions required")
    print(json.dumps(study(),indent=1,sort_keys=True))
