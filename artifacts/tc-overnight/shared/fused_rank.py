"""One new joint rank test for each group of projections sharing activations."""
import argparse
import json
import os
from pathlib import Path
import resource
from time import perf_counter

import numpy as np
import shear_rank as sr


def stack(factors,b,tick=lambda:None):
    k = b.shape[0]
    g = sum(len(a)//64 for a,h in factors)
    assert b.shape==(k,64) and k<=8192 and 0<g<=k-65
    assert len(factors) in (2,3)
    assert all(a.shape==h.shape==(len(a),k) and len(a)%64==0 and len(a)<=8192
               for a,h in factors)
    failures = []
    for p in sr.PRIMES:
        tick()
        pair = sr.directions(b[-65:],1,p)
        if pair is None:
            failures.append([p,"activation"])
            continue
        desc,v = pair
        pieces = []
        for a,h in factors:
            z = (sr.residues(h[:,-65:],p) @ v) % p
            left = sr.residues(a[:,:g],p)
            piece = (left*z).reshape(-1,64,g).sum(1)%p
            pieces.append(piece)
        response = np.concatenate(pieces,axis=0)
        assert response.shape==(g,g) and 64*p*p<2**40
        check = sr.minor(response,p,tick)
        if check:
            return dict(g=g,certified=True,failed=failures,prime=p,frame=desc,check=check)
        failures.append([p,"weight"])
    return dict(g=g,certified=False,failed=failures)


def main():
    import torch
    from safetensors import safe_open
    from night_data import SCRIPTS,digest,dump,prepare
    from night_guard import poll
    import measure_shear as ms
    import measure_private as mp

    ap = argparse.ArgumentParser()
    ap.add_argument("--first",type=int,required=True)
    n = ap.parse_args().first
    assert 0<=n<48
    start = perf_counter()
    folder = Path("receipt")
    index = folder/"worker.json"
    assert digest(index)=="83e0205f52129dd029fd7d1ca1dfd931b880214804933fb7bea6ac0ab3722514"
    manifest = json.loads(index.read_bytes())
    old_scripts = {k:manifest["scripts"][k]["sha256"] for k in mp.SOURCE}
    assert old_scripts=={k:digest(SCRIPTS/k) for k in mp.SOURCE}
    root, _, _, _, meta = prepare("data/panels.json",SCRIPTS/"draws.json")
    ms.ready(folder)
    src = Path("data/activations.npz")
    cap = json.loads((folder/"capture.json").read_bytes())
    assert digest(src)==cap["activation_sha256"] and cap["checkpoint"]==meta["checkpoint"]
    groups = {}
    for pos,(i,name) in enumerate(ms.TASKS):
        ident = ms.bank_id(i,ms.PROJECTION[name][1])
        groups.setdefault(ident,[]).append(pos)
    stacks = [(key,ids) for key,ids in groups.items() if len(ids)>1]
    assert len(groups)==96 and len(stacks)==48
    with (np.load(src,allow_pickle=False) as banks,
          safe_open(str(root/"model.safetensors"), framework="pt",device="cpu") as handle):
        setup_s = perf_counter()-start
        for j in range(n,48):
            poll(force=True)
            t0 = perf_counter()
            dest = folder/f"fused-rank-{j:02d}.json"
            assert not dest.exists()
            bank,ids = stacks[j]
            raw = banks[bank]
            assert ms.raw_hash(raw)==cap["banks"][bank] and raw.shape==(64,896)
            x = ms.as_float(raw).astype(np.float64)
            q1,u1,_ = mp.alt(x)
            alt = mp.dy.code_id(q1,u1)
            factors = []
            checks = 0
            read_s = encode_s = 0.
            groups_ref = None
            for pos in ids:
                poll()
                i,name = ms.TASKS[pos]
                layer,key,m,k = ms.PROJECTION[name]
                tensor = f"model.layers.{i}.{layer}.{name}.weight"
                priv = folder/f"private-{pos:03d}.json"
                assert digest(priv)==manifest["files"][priv.name]["sha256"]
                prior = json.loads(priv.read_bytes())
                assert prior["run"]["sources"]==old_scripts
                assert prior["bank"]==bank and prior["tensor"]==tensor
                assert prior["covered"] and prior["x_alt"]==alt
                if groups_ref is None:
                    groups_ref = prior["groups"]
                assert groups_ref==prior["groups"] and groups_ref["proof"]
                old = ms.budget.load(pos)
                assert prior["table"]==ms.budget.receipts()[pos]["sha256"]
                mark = perf_counter()
                weight = handle.get_tensor(tensor)
                assert weight.dtype==torch.bfloat16 and tuple(weight.shape)==(m,k)
                a = weight.float().numpy().astype(np.float64)
                got = perf_counter()
                (u,v),codes = ms.candidates(a)
                factors.append((a,v-u))
                read_s += got-mark
                encode_s += perf_counter()-got
                z = ms.agree(old,x.T,codes)
                assert prior["checks"]==z
                checks += z
            ready = perf_counter()
            result = stack(factors,x.T,poll)
            after = perf_counter()
            row = dict(idx=j,bank=bank,positions=ids,checked=checks,proof=result,
                       setup_s=setup_s if j==n else 0,inputs_s=ready-t0,
                       read_s=read_s,encode_s=encode_s,test_s=after-ready,elapsed_s=after-t0,
                       peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                       source=digest(__file__),snapshot=digest(index))
            tmp = dest.with_suffix(".partial")
            dump(tmp,row)
            assert json.loads(tmp.read_bytes())==row
            os.link(tmp,dest)
            tmp.unlink()
            print(dest.name,result["certified"],digest(dest),flush=True)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("assertions required")
    main()
