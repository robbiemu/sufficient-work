"""Evaluate fixed and shared W4A8 choices. Never overwrite a prior output."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import resource
from time import perf_counter

import numpy as np
import torch
from safetensors import safe_open

from night_guard import poll
from night_data import SCRIPTS, digest, dump, prepare
from capture_shared import PROJECTION, raw_hash, bank_id, as_float
from dyadic import costs
from measurement import EXPANSIONS, RESIDENT, compare

ORDER = (0,12,*(i for i in range(24) if i not in (0,12)))
TASKS = [(i,name) for i in ORDER for name in PROJECTION]
SOURCES = ("night_data.py","night_guard.py","one_cpu.sh","capture_shared.py",
           "measure_shared.py","dyadic.py","frontier.py","measurement.py")


def data_bytes(record):
    return json.dumps(record,sort_keys=True,separators=(",",":"),allow_nan=False).encode("ascii")+b"\n"


def commit_gzip(path,record):
    tmp = path.with_suffix(".new")
    data = data_bytes(record)
    zipped = gzip.compress(data,compresslevel=5,mtime=0)
    tmp.write_bytes(zipped)
    assert gzip.decompress(tmp.read_bytes()) == data
    os.link(tmp,path)
    tmp.unlink()
    return len(data),len(zipped),hashlib.sha256(zipped).hexdigest()


def project(handle, banks, pinned, i, name):
    t = perf_counter()
    path,key,m,d = PROJECTION[name]
    raw = banks[bank_id(i,key)]
    if raw_hash(raw) != pinned["banks"][bank_id(i,key)] or raw.shape != (64,d):
        raise ValueError("activation bank")
    x = as_float(raw)
    n = f"model.layers.{i}.{path}.{name}.weight"
    raw_weight = handle.get_tensor(n)
    assert raw_weight.dtype == torch.bfloat16 and raw_weight.shape == (m,d)
    w = raw_weight.float().numpy()
    read_s = perf_counter()-t
    t = perf_counter()
    result = costs(w,x[:32],x[32:],tile=128,tick=poll)
    cost_s = perf_counter()-t
    # Both full dot products are formed with the exact original, even on
    # columns whose ranges overlap. Costs count input processing on each call.
    return dict(layer=i,name=name,tensor=n,bank=bank_id(i,key),read_s=read_s,cost_s=cost_s,
                w_bits=m*(4*d+16), x_bits=64*(8*d+16), costs=result)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--first", type=int, required=True)
    ap.add_argument("--count", type=int, required=True)
    ap.add_argument("--output", type=Path, default=Path("receipt"))
    a = ap.parse_args()
    start = perf_counter()
    end = a.first+a.count
    assert 0 <= a.first < end <= len(TASKS) == 168
    root,_,_,_,meta = prepare("data/panels.json", SCRIPTS/"draws.json")
    src = Path("data/activations.npz")
    pin = a.output/"capture.json"
    source = {k:digest(SCRIPTS/k) for k in SOURCES}
    cap = json.loads(pin.read_bytes())
    assert (digest(src) == cap["activation_sha256"] and cap["capture_sha256"] == source["capture_shared.py"]
            and cap["panels_sha256"] == meta["panels_sha256"] and cap["checkpoint"] == meta["checkpoint"]
            and cap["data_sha256"] == meta["data_sha256"] and cap["guard_sha256"] == meta["guard_sha256"])
    meta.update(capture=digest(pin), source=source, first=a.first, through=end, numpy=np.__version__,
                resident=RESIDENT, expansion_cap=EXPANSIONS)
    with (np.load(src,allow_pickle=False) as banks,
          safe_open(str(root/"model.safetensors"), framework="pt", device="cpu") as handle):
        meta["setup_s"] = perf_counter()-start
        for pos in range(a.first,end):
            i,name = TASKS[pos]
            dest = a.output/f"projection-{pos:03d}.json.gz"
            meter = a.output/f"reserved-{pos:03d}.json"
            if dest.exists() or meter.exists():
                raise FileExistsError("already run or reserved. Check the receipt before continuing.")
            poll(force=True)
            begin = perf_counter()
            row = project(handle,banks,cap,i,name)
            poll(force=True)
            # No retry after a hard stop inside the solver. This protects
            # the per-projection state cap even without a terminal receipt.
            dump(meter,dict(pos=pos,cap=EXPANSIONS,slots=RESIDENT,sources=source))
            table = row["costs"]["rows"]
            comparison = compare(table,tick=poll)
            row.update(pos=pos,run=meta,results=comparison,
                       zero_weight=sum(c["choices"][0]["zeros"] for c in row["costs"]["pieces"]),
                       degenerate_pairs=sum(x == y for x,y in table),
                       peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                       before_output_s=perf_counter()-begin)
            io = perf_counter()
            size,zipped,h = commit_gzip(dest,row)
            elapsed = perf_counter()-begin
            out = dict(pos=pos,file=dest.name,source_bytes=size,compressed_bytes=zipped,sha256=h,
                       save_verify_s=perf_counter()-io,wall_s=elapsed)
            print(json.dumps(out,sort_keys=True,separators=(",",":")),flush=True)
            del row, table, comparison


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
