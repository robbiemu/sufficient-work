"""Separate classification of inconclusive leading response minors."""
from fractions import Fraction as F
import json
from pathlib import Path
from time import perf_counter

import numpy as np

import deficiency as de
import shear_rank as sr


def obstruction(a, b, u, v, s, tick=lambda: None):
    w = b.shape[1]+s
    suffix = b[-w:]
    # dyadic binary16*W4 products have a common step of 2^-24, and
    # their differences are representable exactly in binary64.
    h = v[:, -w:]-u[:, -w:]
    left = np.flatnonzero(~a[:, :-w].any(axis=1)).tolist()
    zero = np.flatnonzero(~h.any(axis=1)).tolist()
    candidates = [i for i in range(len(a)) if i not in zero]
    cols = sr.cols(suffix)
    screen = None
    for p in sr.PRIMES:
        out = sr.eliminate(sr.residues(suffix[:, cols],p).T,p)
        if out is not None:
            pivots, det, rref = out
            screen = dict(p=p,pivots=pivots,det=det)
            q = sr.residues(h,p)
            residual = (q-q[:,pivots] @ rref) % p
            candidates = [i for i in candidates if not residual[i].any()]
            break
    tick()
    depends = []
    if candidates:
        basis = {}
        for r in suffix.T:
            z = de.reduce_row(de.integral(r),basis)
            if any(z):
                j = next(j for j,value in enumerate(z) if value)
                assert j not in basis
                basis[j] = z
        for i in candidates:
            tick()
            if not any(de.reduce_row(de.integral(h[i]),basis)):
                depends.append(i)
    blocked = sorted(set(left+zero+depends))
    answer = dict(zero_left=left,zero_delta=zero,in_span=depends,screen=screen,
                  exact_tests=len(candidates),blocked=blocked)
    if blocked:
        i = blocked[0]
        def error(q):
            return sum((F(float(x))-F(float(y)))**2
                       for x,y in zip(a[i],q[i],strict=True))
        diff = error(v)-error(u)
        # The bit is 1 precisely when diff is strictly negative.
        answer.update(first=i, twice_constant=str(diff), bit=int(diff < 0),
                      excluded_mask=hex(0 if diff < 0 else 1 << i))
    return answer


def wider(a,b,h,s,tick=lambda: None):
    m,k = a.shape
    n = (m+s-1)//s
    assert n*s >= m and k-n >= b.shape[1]+s and k <= 8192
    failures = []
    out = dict(rank=s, left=n, right=k-n, failures=failures)
    for p in sr.PRIMES:
        tick()
        frame = sr.directions(b[n:],s,p)
        if frame is None:
            failures.append([p,"activation minor"])
            continue
        desc, vecs = frame
        al = sr.residues(a[:, :n],p)
        z = (sr.residues(h[:,n:],p) @ vecs) % p
        mat = np.empty((m,m),np.int64)
        for j in range(s):
            first = n*j
            if first >= m:
                break
            size = min(n,m-first)
            mat[:,first:first+size] = (al[:,:size]*z[:,j,None]) % p
        answer = sr.minor(mat,p,tick)
        if answer is not None:
            return dict(**out,certified=True,frame=desc,prime=p,response=answer)
        failures.append([p,"response pivot"])
    return dict(**out,certified=False)


def selected(folder, previous):
    result = []
    files = sorted(folder.glob("shear-thin-???.json"))
    for file in files:
        rec = json.loads(file.read_bytes())
        sp = previous.get(file.name,rec["sparse"])
        if not sp["certified"] and any(t == "response pivot" for p,t in sp["failed"]):
            result.append((file,rec))
    return files,result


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
    dst = folder/"obstruction.json"
    assert not dst.exists()
    root, _, _, _, meta = prepare("data/panels.json", SCRIPTS/"draws.json")
    ms.ready(folder)
    src = Path("data/activations.npz")
    cap = json.loads((folder/"capture.json").read_bytes())
    assert digest(src) == cap["activation_sha256"] and cap["checkpoint"] == meta["checkpoint"]
    pins = {k:digest(SCRIPTS/k) for k in ms.SOURCE}
    assert pins["capture_shared.py"] == cap["capture_sha256"]
    past = folder/"deficiency.json"
    prev = json.loads(past.read_bytes())
    assert prev["sources"] == pins and prev["code"] == digest(SCRIPTS/"deficiency.py")
    previous = {t["source"]:t["sparse"] for t in prev["results"]}
    files, entries = selected(folder, previous)
    assert len(files) == prev["checked"]["thin"] == 168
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
            fixed = obstruction(a,b,u,v,s,poll)
            middle = perf_counter()
            wide = wider(a,b,v-u,s,poll)
            result = dict(fixed=fixed, wider=wide, fixed_s=middle-check,
                          wider_s=perf_counter()-middle)
            results.append(dict(pos=pos, source=file.name, parent=digest(file),
                                read_s=read-begin, encode_s=encode-read, check_s=check-encode,
                                all_s=perf_counter()-begin, **result))
    out = dict(run=meta, sources=pins, code=digest(__file__), checked=len(files), previous=digest(past),
               peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
               activation=cap["activation_sha256"],setup_s=setup_s, results=results,
               wall_s=perf_counter()-start)
    tmp = dst.with_suffix(".partial")
    dump(tmp, out)
    assert json.loads(tmp.read_bytes()) == out
    os.link(tmp, dst)
    tmp.unlink()
    print(dst.name, len(files), len(results), digest(dst), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("assertions required")
    main()
