#!/usr/bin/env python3
"""Reconstruct the physically split signed comparator at the four fresh endpoints."""
import json
import pathlib
import os
import sys

import numpy as np

top,output=map(pathlib.Path,sys.argv[1:3])
sys.path.insert(0,str(top))
import progressive_rows as p
import lifetime

repo=pathlib.Path.cwd()
evidence=repo/"artifacts/kv-cache-reuse/rolling-pilots/native-buckets"
source=evidence/"signed_adaptive.py"
archive=pathlib.Path(os.environ["K_FRESH_CAPTURE"]) / "raw/smollm3/pg19-65536-later/layer_17.npz"
sys.argv=[str(source),str(archive),str(evidence)]
# Define the existing physical replay without executing its development fixture.
code,_=source.read_text().split("\nreceipt = json.loads",1)
ns={"__name__":"fresh_signed","__file__":str(source)}
exec(compile(code,str(source),"exec"),ns)
result=[]
with np.load(archive,allow_pickle=False) as z:
    for group in (0,3):
        fp32=json.loads((top/f"fresh-fp32-g{group}.json").read_bytes())["checks"]
        reference=json.loads((top/"fresh-rolling"/f"L17-G{group}.json").read_bytes())["rows"]
        keys=z["k"][:,group].copy()
        values=z["v"][:,group].copy()
        qs=p.prior.decode(z["q"][:,4*group:4*(group+1)])
        last=b""
        for record in reference:
            if record["offset"] not in (0,383):
                continue
            r=record["progressive"]
            off,m,n=r["offset"],r["pool"],r["pool"]+r["tail"]
            seed=p.ref.seed_for(("smollm3","pg19-later-window-100000",65536,17,group,n-1),0)
            marks=p.ref.ClockForest(p.ref.dyadic_roots(m),seed).complete(m)
            assert p.prior.sha(marks.astype("<f8").tobytes()) == next(x for x in fp32 if x["offset"]==off)["posthoc"]["tape_sha256"]
            cache=lifetime.signed_state(keys[:m])
            assert cache.stream.startswith(last)
            last=cache.stream
            compare,_,_=p.prior.physical_signed(keys[:n],qs[off],m,marks,np.asarray(r["stops"]),r["transcript"])
            assert compare["total_K_B"]==r["signed_K_B"]
            got=ns["adaptive_read"](cache,qs[off],keys[:n],values[:n],m,marks,compare)
            assert got["stops"]==r["stops"]
            result.append(dict(group=group,offset=off,**got))
            print(result[-1],flush=True)
output.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
