"""Secondary activation-fixing test. No forward pass or frontier search."""
import argparse
import json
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
from dyadic import code_id, quantize
from measure_shared import PROJECTION, TASKS, SOURCES
from measure_tree import PINS
from night_data import SCRIPTS, digest, dump, prepare
from night_guard import poll
import shear_rank as sr
import shear_bound as sb

SOURCE = (*SOURCES, "measure_shear.py", "shear_rank.py", "shear_bound.py",
          "measure_tree.py", "price_tree.py", "budget.py")
TREE_HASH = "db220b7d861f605f8504113213f73bdfffd951945951555bd307572175cb471d"
PHASES = ("tile", "row", "thin")


def ready(root):
    assert {k:digest(root/k) for k in PINS} == PINS and digest(root/"tree01.out") == TREE_HASH
    budget.TABLES = root
    assert set(budget.receipts()) == set(range(168))
    mids = [json.loads(v) for v in (root/"tree01.out").read_text().splitlines()]
    assert [v["pos"] for v in mids] == list(range(168))
    return mids


def get_mask(phase, old, folder, mids):
    if phase == "tile":
        detail = budget.select(old, "tile", "middle")
        assert detail["status"] == "optimal" and len(detail["modes"]) == 1
        return int(detail["modes"][0]["mask_hex"], 16)
    assert phase == "row"
    i = old["pos"]
    src = folder/f"midpoint-{i:03d}.json"
    assert digest(src) == mids[i]["sha256"]
    obj = json.loads(src.read_bytes())
    assert obj["pos"] == i and obj["table"] == budget.receipts()[i]["sha256"]
    assert obj["check"]["status"] == "exact"
    return int(obj["proof"]["candidate"], 16)


def candidates(a):
    words, ids = [], []
    for div in (7,8):
        z, units, _ = quantize(a, 7, div)
        scale = np.ldexp(units.astype(np.float64), -24)
        words.append(z*scale[:,None])
        ids.append((z, units))
    return words, ids


def agree(old, b, codes):
    target = old["costs"]
    q, u, _ = quantize(b.T, 127, 127)
    assert target["x_sha256"] == code_id(q,u)
    first = checks = 0
    for block in target["pieces"]:
        end = first+block["count"]
        assert first == block["first"] and 0 < block["count"] <= 128
        for (z, units), rec in zip(codes, block["choices"], strict=True):
            assert rec["code_sha256"] == code_id(z[first:end], units[first:end])
            checks += 1
        first = end
    assert [first,len(b),32,32] == target["sizes"]
    return checks


def evaluate(a, b, words, phase, tick):
    m, k = a.shape
    assert m % 64 == 0 and b.shape == (k,64)
    w = 64 if phase == "tile" else 1
    u, v = words
    values, gram = {}, None
    if phase in ("tile","thin"):
        start = perf_counter()
        s = 1 if phase == "tile" else sr.minimum(m, k, 64)
        values["sparse"] = sr.test(a,b,v-u,w,s,tick)
        values["rank_s"] = perf_counter()-start
    if phase in ("tile","row"):
        start = perf_counter()
        try:
            meta, gram = sb.inputs(a,b,u,v,tick)
        except (np.linalg.LinAlgError, ValueError) as e:
            values["test"] = dict(width=w,certified=False,unknown=str(e))
            values["build_s"] = perf_counter()-start
        else:
            values.update(split=meta, build_s=perf_counter()-start)
            values["test"] = sb.evaluate(gram,a,b,u,v,w,meta["projection"]["error"],None,tick)
    return values, gram


def materialize(values, gram, a, b, words, mask, tick):
    box = values["test"]
    if not box["certified"]:
        return
    w = box["width"]
    u,v = words
    start = perf_counter()
    k, rhs, s, info = sb.normalized(gram,a,u,v,w,values["split"]["projection"]["error"])
    assert all(box[name] == val for name,val in info.items())
    try:
        box["witness"] = sb.witness(gram,a,b,u,v,w,s,k,rhs,box,mask,tick)
    except (ValueError, np.linalg.LinAlgError) as e:
        box["witness_unknown"] = str(e)
    box["witness_s"] = perf_counter()-start


def run(handle, banks, cap, mids, phase, pos, folder, pins):
    poll()
    start = perf_counter()
    block, name = TASKS[pos]
    path, group, m, d = PROJECTION[name]
    ident = bank_id(block,group)
    raw = banks[ident]
    assert raw_hash(raw) == cap["banks"][ident] and raw.shape == (64,d)
    b = as_float(raw).astype(np.float64).T
    tensor = f"model.layers.{block}.{path}.{name}.weight"
    weight = handle.get_tensor(tensor)
    assert weight.dtype == torch.bfloat16 and tuple(weight.shape) == (m,d)
    a = weight.float().numpy().astype(np.float64)
    assert np.isfinite(a).all()
    got = perf_counter()
    words, codes = candidates(a)
    coded = perf_counter()
    poll()
    results, gram = evaluate(a,b,words,phase,poll)
    tested = perf_counter()
    # No losses, measured frontier or masks were used in the tests above.
    old = budget.load(pos)
    assert old["tensor"] == tensor and old["bank"] == ident
    assert old["run"]["source"] == {k:pins[k] for k in SOURCES}
    checks = agree(old, b, codes)
    checked = perf_counter()
    # Read the proof mask only for the separate floating witness check.
    mask = None if phase == "thin" else get_mask(phase,old,folder,mids)
    reading = perf_counter()
    poll()
    if mask is not None:
        materialize(results,gram,a,b,words,mask,poll)
    return dict(phase=phase,pos=pos,tensor=tensor,layer=block,name=name,bank=ident,
                table=budget.receipts()[pos]["sha256"],codes_checked=checks,
                read_s=got-start, encode_s=coded-got, check_s=checked-tested,
                get_mask_s=reading-checked, measured_s=tested-coded, materialize_s=perf_counter()-reading,
                peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, **results)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("phase", choices=PHASES)
    parser.add_argument("--first", type=int, required=True)
    parser.add_argument("--count", type=int, required=True)
    args = parser.parse_args()
    end = args.first+args.count
    assert 0 <= args.first < end <= 168
    start = perf_counter()
    root, _, _, _, meta = prepare("data/panels.json", SCRIPTS/"draws.json")
    folder = Path("receipt")
    mids = ready(folder)
    src = Path("data/activations.npz")
    cap = json.loads((folder/"capture.json").read_bytes())
    assert digest(src) == cap["activation_sha256"] and cap["checkpoint"] == meta["checkpoint"]
    pins = {k:digest(SCRIPTS/k) for k in SOURCE}
    assert cap["capture_sha256"] == pins["capture_shared.py"]
    meta.update(sources=pins,capture=PINS["capture.json"],tree_log=TREE_HASH,
                python=sys.version.split()[0], numpy=np.__version__, activation=cap["activation_sha256"],
                first=args.first,through=end)
    with (np.load(src, allow_pickle=False) as banks,
          safe_open(str(root/"model.safetensors"), framework="pt",device="cpu") as handle):
        meta["setup_s"] = perf_counter()-start
        for pos in range(args.first,end):
            dest = folder/f"shear-{args.phase}-{pos:03d}.json"
            if dest.exists():
                raise FileExistsError(str(dest))
            tick = perf_counter()
            result = run(handle,banks,cap,mids,args.phase,pos,folder,pins)
            poll()
            result.update(run=meta,wall_s=perf_counter()-tick)
            tmp = dest.with_suffix(".partial")
            dump(tmp,result)
            assert json.loads(tmp.read_bytes()) == result
            os.link(tmp,dest)
            tmp.unlink()
            print(dest.name, round(perf_counter()-tick,4),
                  result.get("sparse",{}).get("certified"),
                  result.get("test",{}).get("certified"),
                  result["peak_kib"],digest(dest),flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    main()
