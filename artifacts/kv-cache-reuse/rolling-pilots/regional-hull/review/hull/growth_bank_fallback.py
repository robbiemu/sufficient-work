"""Force the first fine-bank solve to fail after fetching its packed inputs."""
import argparse
import hashlib
import json
from pathlib import Path
import random
import sys
from unittest.mock import patch

import numpy as np


def main(repo, cfg, family, growth, out):
    sys.path[:0] = [str(family),str(growth)]
    import paired_hull as h
    import exact_growth as g
    import hull_hybrid as hy
    h.configure(repo,cfg)
    m,n=256,320
    q,k,v,center,books,bank,bits = g.words(h,m)
    bank[:]=0
    writer=h.Writer(books,h.ph.Records(bank,bits),(0,1))
    writer.write(k,m,v)
    assert not writer.disabled
    radius=float(h.iv.distance_upper(h.p.prior.decode(v),center[None,:]).max())
    ix=hy.HullAccess(h,writer,q,0)
    ball=hy.pack_ball(h.p,center,radius) if hasattr(hy,"pack_ball") else (center,radius)
    original=np.frombuffer
    accessed=set()
    def watch(obj, *args, **kws):
        if obj is writer.fine.basis_B:
            accessed.add("basis")
        if obj is writer.fine.widths_B:
            accessed.add("widths")
        return original(obj,*args,**kws)
    with patch.object(np,"frombuffer",watch):
        result,_=g.grow(h,ix,q,k,v,m,n,4,ball,1<<30,random.Random(54))
    assert result["fallback"] == "query coefficient solve failed"
    assert accessed == {"basis","widths"}
    paid=ix.price()
    actual_size=h.ph.align(len(writer.fine.basis_B)+len(writer.fine.widths_B)+len(writer.fine.global_grid()))
    delta=actual_size-paid["fine_bank"]
    evidence=dict(hybrid_sha256=hashlib.sha256(Path(hy.__file__).read_bytes()).hexdigest(),
                  packed_basis_and_widths_materialized=sorted(accessed),
                  committed_coarse_and_fine_index=not bool(writer.disabled),billed_summary=paid,
                  physical_fine_bank_B=actual_size,omitted_whole_bank_B=delta,
                  due_inclusive_K_B=result["paid_K_B"]+delta,issued=result)
    out.write_text(json.dumps(evidence,indent=2,sort_keys=True)+"\n")
    print(evidence,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    for field in ("repo","cfg","family","growth","out"):
        p.add_argument(field,type=Path)
    main(**vars(p.parse_args()))
