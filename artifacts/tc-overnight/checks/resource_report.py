"""Validate both snapshots without contacting the measurement machine."""
import json
from worker_report import HERE, ROOT, WIRE, hashfile, stamp_ns, study, enough


def close():
    path = HERE/"worker-close.json"
    assert hashfile(path)=="aa1d585afe3e124e4f9cbabe73fa55a350e65797e771e4c92a2059f3a48ca562"
    left = study()
    previous = ROOT/"reports"/"worker.json"
    assert hashfile(previous)=="4027ca2581e80058aa32a5040ca9dfb8949a8fedf09aa9398230751d141103e9"
    assert left==json.loads(previous.read_bytes())
    right = json.loads(path.read_bytes())
    assert right["snapshot"]==hashfile(WIRE)
    assert set(right["jobs"])=={"fusedcheck01","fusedloss01","fusedpoint01","fusedpoint02"}
    assert not set(right["files"]) & set(json.loads(WIRE.read_bytes())["files"])
    for group in ("scripts","files"):
        for name,meta in right[group].items():
            assert "/" not in name
            if group=="scripts":
                local = ROOT/("checks" if name=="worker_close.py" else "shared")/name
            else:
                if name.endswith((".out",".log")):
                    assert name.rsplit(".",1)[0] in right["jobs"]
                    continue
                local = ROOT/"shared"/"fused"/name
            assert hashfile(local)==meta["sha256"] and local.stat().st_size==meta["bytes"]
    last = left["jobs"][-1]["last_ns"]
    total = point = 0
    rows = []
    sample = []
    for label,j in right["jobs"].items():
        times = [stamp_ns(e) for e in j]
        assert last<times[0] and times==sorted(times)
        last = max(right["files"][label+ext]["modified"] for ext in (".out",".log"))
        assert times[-1]<=last<1798105800*10**9
        assert all(e["pass"] and enough(e) and not (e.get("error") or e.get("deadline")) for e in j)
        sample.extend(j)
        span = last-times[0]
        total += span
        if label.startswith("fusedpoint"):
            point += span
        rows.append(dict(label=label,first=j[0]["utc"],last_ns=last,span=span/1e9,
                         checks=len(j),setup_failed=label=="fusedpoint01"))
    shared = left["summary"]["shared"]["span"] + total/1e9
    assert shared<9000 and total<1100*10**9 and point<180*10**9
    return dict(added=rows,added_span=total/1e9,point_span=point/1e9,combined_shared=shared,
                added_min_available_kib=min(e["available_kib"] for e in sample),
                added_max_load=max(e["load1"] for e in sample),added_max_gpu=max(e["gpu_pct"] for e in sample),
                total_jobs=len(left["jobs"])+len(rows),
                total_checks=sum(r["checks"] for r in left["jobs"])+len(sample),
                total_nonlog_files=left["nonlog_files"]+len(right["files"])-2*len(rows),
                total_scripts=left["scripts"]+len(right["scripts"]))


if __name__=="__main__":
    if not __debug__:
        raise ValueError("assertions required")
    print(json.dumps(close(),indent=1,sort_keys=True))
