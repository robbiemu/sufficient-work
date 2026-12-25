"""Joint nearest-vector extension with a second, slightly clipped A8 recipe."""
import argparse
import json
import math
import os
from pathlib import Path
import resource
import sys
from time import perf_counter

import numpy as np
import torch
from safetensors import safe_open

import budget
from capture_shared import as_float, bank_id, raw_hash
import dyadic as dy
import joint_menu as jm
import measure_shear as ms
from measure_shared import PROJECTION, TASKS, SOURCES
from night_data import SCRIPTS, digest, dump, prepare
from night_guard import poll
import shear_rank as sr


SOURCE = (*ms.SOURCE,"measure_private.py","joint_menu.py")


def alt(x):
    """x is transposed. The /128 proposal is an exact power-of-two shift."""
    x = dy.checked(x)
    largest = np.max(np.abs(x),axis=1)
    u = np.where(largest==0,128.,largest)
    half = np.clip(np.ldexp(u,-7),dy.FP16_MIN,dy.FP16_MAX).astype(np.float16)
    scale = half.astype(np.float64)
    with np.errstate(over="ignore"):
        a = np.nextafter(half,np.float16(0)).astype(np.float64)
        b = np.nextafter(half,np.float16(np.inf)).astype(np.float64)
    even = (half.view(np.uint16)&1)==0
    lo, hi = (a+scale)*64, (b+scale)*64
    assert np.all((u>lo) | ((u==lo)&even) | (scale==dy.FP16_MIN))
    assert np.all((u<hi) | ((u==hi)&even) | (scale==dy.FP16_MAX))
    levels = np.clip(np.rint(x/scale[:,None]),-127,127).astype(np.int64)
    twice = x*2
    first, last = ((2*levels+j)*scale[:,None] for j in (-1,1))
    ok = (levels&1)==0
    assert np.all((twice>first) | ((twice==first)&ok) | (levels==-127))
    assert np.all((twice<last) | ((twice==last)&ok) | (levels==127))
    units = np.ldexp(scale,24).astype(np.int64)
    assert np.array_equal(scale,np.ldexp(units.astype(float),-24))
    return levels.astype(np.int8),units,dict(
        ties=int(np.count_nonzero((twice==first)|(twice==last))),
        zeros=int(np.count_nonzero(largest==0)),
        saturated=int(np.count_nonzero(np.abs(x)>127*scale[:,None])))


def classes(x, q0, u0, q1, u1, tick):
    """Store only equivalence classes, counts, activity and rank certificates."""
    assert x.shape[0] == 64 and q0.shape == q1.shape == x.shape
    word0 = u0[:,None]*q0
    word1 = u1[:,None]*q1
    active = np.any(word0!=word1, axis=1)
    ids, bins, flags, zeros = [], [], [], []
    for i,v in enumerate(x):
        if not np.any(v):
            assert not active[i] and not np.any(word0[i])
            zeros.append(i)
            continue
        group = next((j for j,k in enumerate(ids) if np.array_equal(x[k],v)),None)
        if group is None:
            ids.append(i)
            bins.append([i])
            flags.append(bool(active[i]))
        else:
            j = ids[group]
            assert active[i] == active[j]
            assert np.array_equal(word0[i],word0[j]) and np.array_equal(word1[i],word1[j])
            bins[group].append(i)
    counts = [[sum(v<32 for v in b),sum(v>=32 for v in b)] for b,f in zip(bins,flags) if f]
    yes = jm.possible(counts)
    proof = None
    for p in sr.PRIMES:
        tick()
        data = sr.residues(x[ids],p)
        for width in sorted(set([min(x.shape[1],80), x.shape[1]])):
            m = sr.eliminate(data[:, :width],p)
            if m is not None:
                proof = dict(p=p,pivots=m[0],det=m[1])
                break
        if proof is not None:
            break
    return dict(ids=ids, bins=bins, active=flags, zeros=zeros, counts=counts,
                proof=proof, predicted=list(yes))


def losses(a, x, codes, q1, u1, tick):
    """Store just grouped additional costs. The original target is charged again."""
    pieces = []
    unit = -96
    target_s = decoded_s = 0.
    for i in range(0,len(a),128):
        tick()
        start = perf_counter()
        y,e,info = dy.exact_target(a[i:i+128],x)
        target_s += perf_counter()-start
        keys = []
        t = perf_counter()
        for q,u in codes:
            z = dy.decoded(q[i:i+128],u[i:i+128],q1,u1,e)
            row = ((y-z)**2).reshape(len(y)//64,64,2,32).sum(axis=(1,3))
            keys.append(row)
        table = np.stack(keys, axis=1).tolist()
        assert all(type(v) is int and v>=0 for tile in table for side in tile for v in side)
        pieces.append((2*e,table,info))
        unit = min(unit,2*e)
        decoded_s += perf_counter()-t
    tick()
    values = [[[x << (e-unit) for x in pair] for pair in tile]
              for e,table,_ in pieces for tile in table]
    assert len(values)*64 == len(a)
    divisor = math.gcd(*(z for t in values for pair in t for z in pair)) or 1
    normalized = [[[x//divisor for x in pair] for pair in t] for t in values]
    return dict(tiles=normalized,unit=unit,gcd=divisor,
                arithmetic=[(dict(unit=e,**info)) for e,_,info in pieces],
                target_s=target_s,decoded_s=decoded_s)


def one(pos, handle, banks, cap, folder, pins):
    poll()
    start = perf_counter()
    i,name = TASKS[pos]
    layer,group,m,d = PROJECTION[name]
    bank = bank_id(i,group)
    raw = banks[bank]
    assert raw_hash(raw)==cap["banks"][bank] and raw.shape==(64,d)
    x = as_float(raw).astype(np.float64)
    tensor = f"model.layers.{i}.{layer}.{name}.weight"
    w = handle.get_tensor(tensor)
    assert w.dtype==torch.bfloat16 and tuple(w.shape)==(m,d)
    a = w.float().numpy().astype(np.float64)
    assert np.isfinite(a).all() and m%64==0
    read = perf_counter()
    words,codes = ms.candidates(a)
    q0,u0,_ = dy.quantize(x,127,127)
    q1,u1,stats = alt(x)
    made = perf_counter()
    grouping = classes(x,q0,u0,q1,u1,poll)
    source = folder/f"shear-tile-{pos:03d}.json"
    s = json.loads(source.read_bytes())
    assert s["pos"]==pos and s["tensor"]==tensor and s["phase"]=="tile"
    assert s["run"]["sources"] == {k:pins[k] for k in ms.SOURCE}
    # A verified split response also implies independence of the full map.
    weight = ("minor" if s["sparse"]["certified"] else
              "gram" if s["test"]["certified"] else None)
    covered = weight is not None and grouping["proof"] is not None
    allowed = grouping["predicted"] if covered else list(jm.ARMS)
    tested = perf_counter()
    old = budget.load(pos)
    assert old["tensor"] == tensor and old["bank"] == bank
    assert old["run"]["source"] == {k:pins[k] for k in SOURCES}
    assert budget.receipts()[pos]["sha256"] == s["table"]
    checks = ms.agree(old,x.T,codes)
    assert dy.code_id(q0,u0)==old["costs"]["x_sha256"]
    code = dy.code_id(q1,u1)
    verified = perf_counter()
    extra = losses(a,x,codes,q1,u1,poll)
    built = perf_counter()
    units,tables,base = jm.assemble(old,extra)
    poll(force=True)
    # Do not reopen a search even on an interruption after reservation.
    reservation = folder/f"private-reserve-{pos:03d}.json"
    dump(reservation,dict(pos=pos,memory=jm.RESIDENT,work=jm.EXPANSIONS,
                          driver=pins["measure_private.py"]))
    solving = perf_counter()
    result = jm.solve(tables,base,allowed,poll)
    stop = perf_counter()
    return dict(pos=pos,layer=i,name=name,bank=bank,tensor=tensor,groups=grouping,
                table=budget.receipts()[pos]["sha256"],shear=digest(source),checks=checks,
                x_alt=code,x_stats=stats,weight=weight,allowed=allowed,covered=covered,
                extra=extra,units=units,result=result,read_s=read-start,
                encode_s=made-read,eligibility_s=tested-made,verify_s=verified-tested,
                costs_s=built-verified,assemble_s=solving-built,solve_and_check_s=stop-solving,
                peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--first",type=int,required=True)
    ap.add_argument("--count",type=int,required=True)
    args = ap.parse_args()
    end = args.first+args.count
    assert 0 <= args.first < end <= 168
    start = perf_counter()
    root, _, _, _, meta = prepare("data/panels.json",SCRIPTS/"draws.json")
    folder = Path("receipt")
    ms.ready(folder)
    src = Path("data/activations.npz")
    cap = json.loads((folder/"capture.json").read_bytes())
    pins = {k:digest(SCRIPTS/k) for k in SOURCE}
    assert digest(src)==cap["activation_sha256"] and cap["checkpoint"]==meta["checkpoint"]
    assert cap["capture_sha256"]==pins["capture_shared.py"]
    meta.update(sources=pins,capture=ms.PINS["capture.json"],tree_log=ms.TREE_HASH,
                python=sys.version.split()[0],numpy=np.__version__,activation=cap["activation_sha256"],
                first=args.first,through=end)
    with (np.load(src,allow_pickle=False) as banks,
          safe_open(str(root/"model.safetensors"),framework="pt",device="cpu") as handle):
        meta["setup_s"] = perf_counter()-start
        for pos in range(args.first,end):
            dest = folder/f"private-{pos:03d}.json"
            reservation = folder/f"private-reserve-{pos:03d}.json"
            if dest.exists() or reservation.exists():
                raise FileExistsError("already run or reserved")
            t0 = perf_counter()
            record = one(pos,handle,banks,cap,folder,pins)
            record.update(run=meta,wall_s=perf_counter()-t0)
            tmp = dest.with_suffix(".partial")
            dump(tmp,record)
            assert json.loads(tmp.read_bytes())==record
            os.link(tmp,dest)
            tmp.unlink()
            print(dest.name,round(perf_counter()-t0,4),record["result"]["complete"],
                  record["covered"],record["peak_kib"],digest(dest),flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
