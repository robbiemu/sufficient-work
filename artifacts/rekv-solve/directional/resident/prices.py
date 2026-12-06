"""Independently construct strongest exact packed dense byte references."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sys

import numpy as np

WORK=Path(__file__).resolve().parents[4]
SOLVE=WORK/"artifacts/rekv-solve"
sys.path[:0]=[str(SOLVE/"joint"),str(SOLVE/"directional/terminal"),str(WORK/"scripts")]
import joint_freeze as J
from exact32 import stream


def main():
    arg=ArgumentParser(description=__doc__)
    arg.add_argument("panel",type=Path)
    arg.add_argument("--manifest",required=True)
    a=arg.parse_args()
    raw=(a.panel/"manifest.json").read_bytes()
    if sha256(raw).hexdigest()!=a.manifest:
        raise ValueError("unexpected panel")
    m=json.loads(raw)
    for prompt in m["prompts"]:
        for layer in m["layers"]:
            name=f"layer_{layer:02}.npz"
            expected=prompt["layer_file_sha256"][name]
            with J.verified_layer(a.panel/prompt["id"]/name,prompt["layer_file_sha256"]) as z:
                kw,vw,pos=(z[k] for k in ("k","v","query_positions"))
            n=prompt["prefill_length"]
            assert pos.tolist()==prompt["query_positions"]
            for g in range(2):
                k,v=kw[:n,g],vw[:n,g]
                packed0=sum(J.packed(x,False) for x in (k,v))
                packed1=sum(J.packed(x,True) for x in (k,v))
                shorter=(n//32)*32
                packed32=0
                for x in (k,v):
                    arena,meta,_=stream(x[:shorter])
                    packed32+=len(arena)+len(meta)
                for slot in m["primary_offsets"]:
                    i=int(pos[slot])
                    raw=512*(i+1-n)
                    dense=min(packed0+raw,packed1+raw,packed32+512*(i+1-shorter))+3584
                    print(json.dumps(dict(id=[prompt["id"],layer,g,i],sha=expected,n=n,
                      packed_fixed=packed0+raw,packed_first=packed1+raw,
                      packed32=packed32+512*(i+1-shorter),dense_charged=dense)),flush=True)


if __name__=="__main__":
    main()
