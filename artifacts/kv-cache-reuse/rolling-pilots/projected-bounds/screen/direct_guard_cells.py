#!/usr/bin/env python3
"""Run the directed emitted-word issuer from the paid projected cell bounds."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np


class Bounds:
    def __init__(self, reader, page_rows, block_rows):
        self.reader=reader
        self.page_rows,self.block_rows=page_rows,block_rows
        self.touched=set()
        # The audit wrapper reconciles the real line IDs separately.
        self.retained={}

    def get(self,node):
        self.touched.add(node)
        start,width=node
        if width>=self.page_rows:
            lo=start//self.page_rows
            hi=lo+width//self.page_rows
            return self.reader.pages[:,lo:hi].max(axis=1)
        if width>self.block_rows:
            return self.reader.pages[:,start//self.page_rows]
        block,a=divmod(start,self.block_rows)
        assert a+width<=self.block_rows
        interval,_=self.reader.block(block)
        return interval[:,a:a+width].max(axis=1)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("repo","raw","checked_packet","out"):
        ap.add_argument(name,type=Path)
    a=ap.parse_args()
    assert __debug__
    sys.path.insert(0,str(a.checked_packet))
    import physical_rows as phys
    root=a.repo/"artifacts/kv-cache-reuse/rolling-pilots"
    sys.path.insert(0,str(root/"progressive-prefix"))
    import progressive_rows as p
    import kv_cert_intervals as iv
    sys.path.insert(0,str(root/"bound-slack/ladder"))
    import hierarchical_grant as walker

    walker.p,walker.iv=p,iv
    issuer=walker.load("directed_issuer",root/"directed-sampled-output/replay.py")
    gate=walker.load("directed_gate",root/"directed-sampled-output/gate.py")
    issuer.p,issuer.iv=p,iv
    issuer.glo,issuer.ghi=gate.exact_grid(p.GRID)
    walker.LEAF=1
    archive=a.raw/"pg19-65536/layer_17.npz"
    basis,widths=phys.train(a.raw,"external-ends",256)
    records=phys.Records(basis,widths)
    ans=[]
    for writer,q,k,v,src,native,split,directed,seals in phys.prepared(archive):
        for seal in seals[len(records.history):]:
            records.write(k[records.m:seal["pool"]])
        reader=phys.Reader(records,q)
        cap=Bounds(reader,p.PAGE,phys.wire.LEAF)
        walker.Caps=lambda *args:cap
        m,n=src["m"],src["n"]
        seed=p.ref.seed_for(tuple(src[f] for f in phys.IDENTITY),0)
        directory=np.empty(0,dtype="u1")
        stages,proof=walker.serve(q,k,v,m,n,writer.vmax,seed,b"",directory,issuer,gate)
        validator=dict(stops=directed["stops"],transcript=directed["transcript"],
                       shared_mark_sha256=src["replicas"][0]["shared_mark_sha256"])
        walker.validate(stages,proof,q,k,v,m,n,seed,validator)
        assert stages["same_nominal_transcript"] and stages["same_nominal_stops"]
        assert stages["output_sha256"]==directed["output_sha256"]
        complete=p.ref.ClockForest(p.ref.dyadic_roots(m),seed).complete(m)
        tape,path,words,paid_ids=proof
        assert all(float(complete[i:i+s].min())==issuer.mark(tape,(i,s)) for i,s in tape.exposed)
        pages,basis_B,codes=reader.page_B,reader.bank_B,len(reader.open_code_lines)*p.LINE
        stages.update(paid_K_B=pages+basis_B+codes+stages["raw_reveal_and_suffix_B"],
                      cap_line_B=pages+basis_B+codes,coarse_page_B=pages,basis_and_header_B=basis_B,
                      code_bytes=codes,open_code_records=len(reader.fine)*phys.wire.LEAF,
                      matched_K_B=split["paid_K_B"],offset=src["offset"],pool=m,
                      physical_source_sha256=p.prior.digest(a.checked_packet/"physical_rows.py"))
        ans.append(stages)
        print(src["offset"],stages["paid_K_B"],stages["upper_RMS"],stages["open_code_records"],flush=True)
    with a.out.open("x") as f:
        json.dump(dict(results=ans,scope="Directed guard at each armed level on the paid key and value operands; local code reads remain linear."),
                  f,indent=2,sort_keys=True)
        f.write("\n")


if __name__=="__main__":
    main()
