"""Block support, forced clipping decisions and sharp constrained errors."""
from fractions import Fraction as F
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import shear_rank as sr


import linear_rank as lr
import frontier as fr


def reduced(rows,bits,tick):
    """Both copies have the forced price. Restore the required bit in each witness."""
    table = [[row[bits[j]]]*2 if j in bits else row for j,row in enumerate(rows)]
    base, shifts = fr.reduce_choices(table)
    base = (*base[:2],base[2] | sum(b<<i for i,b in bits.items()))
    hull = fr.expected(base,shifts)
    try:
        pts, work = fr.deterministic(base,shifts,tick=tick)
    except fr.ResourceLimit as exc:
        return dict(completed=False,cap=exc.args[0])
    assert fr.staircase(pts)
    assert [t[:2] for t in fr.hull(pts)] == [t[:2] for t in hull]
    for i,t in enumerate(pts+hull):
        if i%128==0:
            tick()
        assert all((t[2]>>j)&1 == b for j,b in bits.items())
        assert fr.evaluate(rows,t[2]) == t
    def render(points):
        return [[b,a,hex(mask)] for b,a,mask in points]
    return dict(completed=True,deterministic=render(pts),expected=render(hull),
                deterministic_sha256=fr.curve_digest(pts),mixed_sha256=fr.curve_digest(hull),
                shifts=len(shifts),work=work)


def diagnose(a,b,u,v,s,fixed,old,tick):
    m,k = a.shape
    n = k-64-s
    blocked = fixed["blocked"]
    assert blocked and blocked == fixed["zero_delta"] and not fixed["zero_left"]
    assert np.flatnonzero((u[:,n:] == v[:,n:]).all(axis=1)).tolist() == blocked
    keep = sorted(set(range(m))-set(blocked))
    assert old["results"]["row"]["completed"]
    rows = old["costs"]["rows"]
    assert len(rows)==m
    border = perf_counter()
    factors = []
    bits = {}
    for j in blocked:
        change = sum((F(float(y))-F(float(x)))**2-(F(float(z))-F(float(x)))**2
                     for x,y,z in zip(a[j],v[j],u[j],strict=True))
        bit = int(change < 0)
        if j == blocked[0]:
            assert (str(change),bit,j) == (fixed["twice_constant"],fixed["bit"],fixed["first"])
        bits[j] = bit
        factors.append(dict(row=j,twice_constant=str(change),bit=bit))
    mark = perf_counter()
    proof = lr.certify(a[keep],b,(v-u)[keep],s,True,tick)
    probed = perf_counter()
    curve = reduced(rows,bits,tick) if old["pos"]==83 else None
    return dict(m=m,k=k,s=s,factors=factors,proof=proof,curve=curve,
                force_s=mark-border,linear_s=probed-mark,reduced_s=perf_counter()-probed)


def main():
    import os
    import resource
    import torch
    import measure_shear as ms
    from night_data import SCRIPTS, digest, dump, prepare
    from night_guard import poll
    from safetensors import safe_open

    start = perf_counter()
    folder = Path("receipt")
    dst = folder/"fixed-loss.json"
    assert not dst.exists()
    root, _, _, _, meta = prepare("data/panels.json", SCRIPTS/"draws.json")
    ms.ready(folder)
    src = Path("data/activations.npz")
    cap = json.loads((folder/"capture.json").read_bytes())
    assert digest(src) == cap["activation_sha256"] and cap["checkpoint"] == meta["checkpoint"]
    pins = {k:digest(SCRIPTS/k) for k in ms.SOURCE}
    assert pins["capture_shared.py"] == cap["capture_sha256"]
    past = folder/"obstruction.json"
    prev = json.loads(past.read_bytes())
    assert prev["sources"] == pins and prev["code"] == digest(SCRIPTS/"obstruction.py")
    extra = digest(SCRIPTS/"linear_rank.py")
    assert extra == "a3113b5a3405258a7c8fc85fa37c9268c258784ff69607e50fefbd871a84d54d"
    old_tests = {t["pos"]:t["fixed"] for t in prev["results"] if t["fixed"]["blocked"]}
    assert sorted(old_tests) == [27,39,47,48,53,54,55,66,75,83,88,89,90,111,137,145,146,164]
    entries = []
    for i in sorted(old_tests):
        file = folder/f"shear-thin-{i:03d}.json"
        rec = json.loads(file.read_bytes())
        assert rec["pos"] == i and not rec["sparse"]["certified"]
        entries.append((file,rec))
    results = []
    with (np.load(src, allow_pickle=False) as banks,
          safe_open(str(root/"model.safetensors"), framework="pt",device="cpu") as handle):
        setup_s = perf_counter()-start
        for file, rec in entries:
            poll(force=True)
            begin = perf_counter()
            pos = rec["pos"]
            block, name = ms.TASKS[pos]
            path, group, m, k = ms.PROJECTION[name]
            ident = ms.bank_id(block, group)
            raw = banks[ident]
            tensor = f"model.layers.{block}.{path}.{name}.weight"
            assert rec["tensor"] == tensor and rec["bank"] == ident
            assert ms.raw_hash(raw) == cap["banks"][ident] and raw.shape == (64,k)
            b = ms.as_float(raw).astype(np.float64).T
            weight = handle.get_tensor(tensor)
            assert weight.dtype == torch.bfloat16 and tuple(weight.shape) == (m,k)
            a = weight.float().numpy().astype(np.float64)
            read = perf_counter()
            (u, v), ids = ms.candidates(a)
            encode = perf_counter()
            assert rec["table"] == ms.budget.receipts()[pos]["sha256"]
            old = ms.budget.load(pos)
            assert ms.agree(old,b,ids) == rec["codes_checked"]
            check = perf_counter()
            s = sr.minimum(m,k,64)
            assert s == rec["sparse"]["s"] and rec["sparse"]["width"] == 1
            assert rec["run"]["sources"] == pins
            result = diagnose(a,b,u,v,s,old_tests[pos],old,poll)
            results.append(dict(pos=pos, source=file.name, parent=digest(file),
                                read_s=read-begin, encode_s=encode-read, check_s=check-encode,
                                all_s=perf_counter()-begin, **result))
    out = dict(run=meta, sources=pins, linear=extra, code=digest(__file__), checked=len(entries), previous=digest(past),
               peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
               activation=cap["activation_sha256"],setup_s=setup_s, results=results,
               wall_s=perf_counter()-start)
    tmp = dst.with_suffix(".partial")
    dump(tmp, out)
    assert json.loads(tmp.read_bytes()) == out
    os.link(tmp, dst)
    tmp.unlink()
    print(dst.name, len(entries), len(results), digest(dst), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("assertions required")
    main()
