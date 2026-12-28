"""Minimum-rank witnesses for linear activation-fixing shear families."""
from fractions import Fraction as F
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import shear_rank as sr


def minimum(m,k):
    return next(t for t in range(1,k//2+1) if t*(k-t) >= m)


def response(a,b,h,s,restricted,p):
    """Return the square leading minor in checked residue arithmetic."""
    m,k = a.shape
    assert h.shape == a.shape and b.shape[0] == k <= 8192 and m <= 8192
    assert b.shape[1]+s <= k and p in sr.PRIMES
    n = k-b.shape[1]-s if restricted else 0
    chosen = b[n:]
    cols = sr.cols(chosen)
    x = sr.residues(chosen,p)
    base = sr.eliminate(x[:,cols].T,p)
    if base is None:
        return None
    pivot,det,lin = base
    free = sorted(set(range(k-n))-set(pivot))
    assert len(free) >= s
    v = np.zeros((k-n,s),dtype=np.int64)
    for j,i in enumerate(free,1):
        v[i] = [pow(j,h,p) for h in range(1,s+1)]
    v[pivot] = (-lin[:,free] @ v[free]) % p
    assert not np.any(x.T @ v % p)
    piv = free[:s]
    inv = sr.eliminate(v[piv].T,p,square=True)
    assert inv is not None
    _, detfree, mat = inv
    assert np.array_equal((v[piv].T @ mat) % p,np.eye(s,dtype=np.int64))
    y = sr.residues(a,p)
    if restricted:
        left = y[:,:n]
    else:
        remaining = sorted(set(range(k))-set(piv))
        coef = (-mat @ v[remaining].T) % p
        assert not np.any((v[piv].T @ coef+v[remaining].T) % p)
        left = (y[:,remaining]+y[:,piv] @ coef) % p
    r = left.shape[1]
    assert r*s >= m
    z = (sr.residues(h[:,n:],p) @ v) % p
    data = np.empty((m,m),np.int64)
    for t in range(s):
        start = t*r
        if start >= m:
            break
        width = min(r,m-start)
        data[:,start:start+width] = (left[:,:width]*z[:,t,None]) % p
    info = dict(kept=cols, pivot=pivot, det=det, detfree=detfree, piv=piv,
                left=r,right=k-n)
    return info,data


def certify(a,b,h,s,restricted,tick=lambda: None):
    log = []
    for p in sr.PRIMES:
        tick()
        out = response(a,b,h,s,restricted,p)
        if out is None:
            log.append([p,"activation"])
            continue
        info, mat = out
        check = sr.minor(mat,p,tick)
        if check is None:
            log.append([p,"response"])
            continue
        return dict(certified=True,prime=p,frame=info,check=check,failed=log)
    return dict(certified=False,failed=log)


def diagnose(a,b,u,v,earlier,tick=lambda: None):
    m,k = a.shape
    s = minimum(m,k)
    assert s == earlier["rank"]
    restricted = earlier["certified"]
    meta = dict(m=m,k=k,s=s,restricted=restricted)
    if not restricted:
        n = earlier["left"]
        assert n == (m+s-1)//s and n+earlier["right"] == k
        l = np.flatnonzero(~a[:,:n].any(axis=1)).tolist()
        r = np.flatnonzero((u[:,n:]==v[:,n:]).all(axis=1)).tolist()
        meta.update(zero_left=l,zero_delta=r)
        if l or r:
            j = min(l+r)
            change = sum((F(float(y))-F(float(x)))**2-(F(float(z))-F(float(x)))**2
                         for x,y,z in zip(a[j],v[j],u[j],strict=True))
            meta.update(first=j,twice_constant=str(change),
                        excluded=hex(0 if change < 0 else 1 << j))
    border = perf_counter()
    data = certify(a,b,v-u,s,restricted,tick)
    return dict(meta,proof=data,linear_s=perf_counter()-border)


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
    dst = folder/"linear-rank.json"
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
    old_tests = {t["pos"]:t["wider"] for t in prev["results"]
                 if not t["fixed"]["blocked"] or not t["wider"]["certified"]}
    assert sorted(old_tests) == [0,1,39,47,53,54,88,89,145]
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
            result = diagnose(a,b,u,v,old_tests[pos],poll)
            results.append(dict(pos=pos, source=file.name, parent=digest(file),
                                read_s=read-begin, encode_s=encode-read, check_s=check-encode,
                                all_s=perf_counter()-begin, **result))
    out = dict(run=meta, sources=pins, code=digest(__file__), checked=len(entries), previous=digest(past),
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
