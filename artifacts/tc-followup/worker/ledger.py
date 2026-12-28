"""Keep only job, interval, guard and charge fields from private worker logs."""
import argparse
from collections import Counter
from datetime import datetime
from pathlib import Path
import json
import re

LIMIT = {"C":4200, "archive":1800, "T":16200}
STOP = 1798257900


def group(name):
    if name.startswith(("ibuild","clip","calib","curve")):
        return "C"
    if name.startswith(("order","rays","regions")):
        return "archive"
    return "T"


def parse(path):
    lines = path.read_text(errors="replace").splitlines()
    start = re.fullmatch(r"start (\d+)",lines[0])
    end = re.fullmatch(r"end (\d+) (\d+)",lines[-1])
    assert start and end
    samples = []
    for line in lines[1:-1]:
        if not line.startswith("guard "):
            continue
        z = json.loads(line[6:])
        utc = int(datetime.fromisoformat(z["utc"]).timestamp())
        samples.append([utc, int(z["available_kib"]), float(z["load1"]),
                        int(z["gpu_pct"]), str(z["full_avg10"]), z["pass"]])
    return dict(job=path.stem, group=group(path.stem), start=int(start[1]),
                end=int(end[1]), code=int(end[2]), checks=samples)


def verify(entries):
    totals = Counter()
    lost = Counter()
    stops = Counter()
    n = skips = 0
    first = last = entries[0]["start"]
    gap = 0
    jobs = set()
    for row in entries:
        name,g = row["job"],row["group"]
        assert re.fullmatch("[a-z][a-z0-9._-]+",name) and name not in jobs
        assert group(name)==g
        jobs.add(name)
        lo,hi,code = row["start"],row["end"],row["code"]
        assert last<=lo<=hi<STOP and row["checks"]
        last = hi
        t = lo
        for i,(stamp,mem,load,gpu,psi,ok) in enumerate(row["checks"]):
            assert t<=stamp<=hi and re.fullmatch(r"\d+\.\d+",psi)
            assert ok is (mem>=20971520 and gpu<15 and load<4 and psi=="0.00")
            if not ok:
                assert code==75 and i+1==len(row["checks"])
                skips += 1
            gap = max(gap,stamp-t)
            t = stamp
            n += 1
        gap = max(gap,hi-t)
        assert (code==75)==(not row["checks"][-1][-1])
        totals[g] += hi-lo
        if code:
            lost[g] += hi-lo
        stops[code] += 1
    for k,v in LIMIT.items():
        assert totals[k]<=v
    return dict(start=first,end=last,attempts=len(entries),caps=LIMIT,
                charged=dict(totals), nonzero_seconds=dict(lost),
                codes={str(k):v for k,v in stops.items()},guard_checks=n,guard_stops=skips,
                max_recorded_gap=gap)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--logs",type=Path)
    p.add_argument("--file",type=Path,default=Path(__file__).with_name("ledger.json"))
    a = p.parse_args()
    if a.logs:
        entries = sorted([parse(x) for x in a.logs.glob("*.log")],key=lambda x:x["start"])
        record = dict(rows=entries, summary=verify(entries),
                      fields=["epoch_s","available_kib","load1","gpu_percent","full_avg10","pass"])
        with a.file.open("x") as f:
            json.dump(record,f,sort_keys=True,separators=(",",":"),allow_nan=False)
            f.write("\n")
    saved = json.loads(a.file.read_bytes())
    result = verify(saved["rows"])
    assert result==saved["summary"]
    print(json.dumps(result,sort_keys=True))


if __name__=="__main__":
    assert __debug__
    main()
