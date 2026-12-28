"""Compute capped three-objective indices entirely from retained numerical tables."""
import argparse
import json
import os
from pathlib import Path
import resource
from time import perf_counter

from night_guard import poll
import wire as w
from budget import digest


SOURCE = ("wire.py","measure_wire.py","budget.py","joint_menu.py","frontier.py","night_guard.py")
ROOT = Path(__file__).resolve().parent


def record(p,obj):
    with p.open("x") as f:
        print(json.dumps(obj,separators=(",",":"),sort_keys=True),file=f)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--first",type=int,required=True)
    ap.add_argument("--count",type=int,required=True)
    args = ap.parse_args()
    assert 0 <= args.first < args.first+args.count <= 168
    poll(force=True)
    folder = Path("receipt")
    pinned = ROOT/"wire-inputs.json"
    refs = json.loads(pinned.read_bytes())
    pins = {k:digest(ROOT/k) for k in SOURCE}
    assert pins == refs["code"] and len(refs["data"])==168
    for i in range(args.first,args.first+args.count):
        poll(force=True)
        start = perf_counter()
        dest = folder/f"wire-{i:03d}.json"
        reserve = folder/f"wire-reserve-{i:03d}.json"
        draft = dest.with_suffix(".partial")
        assert not dest.exists() and not draft.exists() and not reserve.exists()
        x = w.acquire(i,folder)
        assert x["refs"]==refs["data"][i]
        record(reserve,dict(pos=i,inputs=digest(pinned),refs=x["refs"]))
        build = perf_counter()
        result = w.build(x,poll)
        done = perf_counter()
        out = dict(pos=i, refs=x["refs"], pins=pins, reserve=digest(reserve),
                   units=x["units"], m=x["m"], k=x["k"], g=x["g"], xbytes=x["xbytes"],
                   arms=x["arms"], study=result, read_s=build-start, build_s=done-build,
                   peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        record(draft,out)
        assert json.loads(draft.read_bytes()) == json.loads(json.dumps(out))
        os.link(draft,dest)
        draft.unlink()
        print(json.dumps(dict(pos=i,sha256=digest(dest),bytes=dest.stat().st_size,
                              completed=result["complete"],expanded=result["expanded"],
                              output_s=perf_counter()-done,elapsed=perf_counter()-start),
                         sort_keys=True),flush=True)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("assertions required")
    main()
