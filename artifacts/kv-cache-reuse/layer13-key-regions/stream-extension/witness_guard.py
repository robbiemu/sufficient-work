"""Force the ordinary-mass completion path with a valid constant-value return."""
from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np

from region_screen import load, prepare
import paid_regions as stream


def main():
    repo,work=[Path(a).resolve() for a in sys.argv[1:]]
    work.mkdir(exist_ok=True)
    packet=repo/"artifacts/kv-cache-reuse/growing-layer13"
    prepare(packet,work)
    load("frozen_grow",packet/"replay.py").setup(work)
    import check_mass_formats as fmt
    import hybrid_engine as e

    q=np.zeros((6,128)); q[:,:2]=[8.,-8.]
    keys=np.zeros((128,128)); keys[:2,:2]=[[7.5,0.],[8.5,0.]]
    keys[2:65,:2]=[0.,32.]; keys[65:,:2]=[16.,32.]
    tail_key=np.zeros((64,128)); tail_key[:,1]=32.
    value=np.zeros((128,128)); value[:,0]=1.
    tail_value=value[:64].copy()
    tape=stream.Synopsis(np.full(128,4)); tape.append(keys)
    cache=fmt.DeflateCache(); cache.append(e.words(keys))
    fields,cap=e.seal(value)
    widths=np.full(128,16,dtype=np.uint8)

    stream.MASS_LIMIT=1.
    unrestricted=stream.run(q,tail_key,tail_value,fields,cap,tape,cache,value,widths)
    stream.MASS_LIMIT=.025
    guarded=stream.run(q,tail_key,tail_value,fields,cap,tape,cache,value,widths)
    assert int(unrestricted["closed"].sum())==1
    assert unrestricted["missed_mass_upper"].min()>.99
    assert guarded["mass_reopened_pages"]==1 and int(guarded["closed"].sum())==0
    assert guarded["missed_mass_upper"].max()==0. and guarded["bound"].max()<=.05
    assert np.array_equal(unrestricted["out"],guarded["out"])
    assert guarded["bill"]["key_read"]-unrestricted["bill"]["key_read"]==len(cache.stream)
    payload={
        "unrestricted_ordinary_upper":unrestricted["missed_mass_upper"].tolist(),
        "reopened_exact_tiles":guarded["mass_reopened_pages"],
        "reopened_exact_key_bytes":len(cache.stream),
        "guarded_ordinary_upper":guarded["missed_mass_upper"].tolist(),
        "guarded_max_output_bound":float(guarded["bound"].max()),
        "output_coordinate":float(guarded["out"][0,0]),
        "output_bit_identical":True,
    }
    (work/"mass-guard.json").write_text(json.dumps(payload,indent=2)+"\n")
    print(json.dumps(payload,indent=2))


if __name__=="__main__":
    main()
