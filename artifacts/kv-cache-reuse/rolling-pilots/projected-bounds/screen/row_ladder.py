#!/usr/bin/env python3
"""Replay the paid packed row-code reader on three disjoint PG-19 histories."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for field in ("repo","raw","row_packet","out"):
        ap.add_argument(field,type=Path)
    arg=ap.parse_args()
    sys.path.insert(0,str(arg.row_packet))
    import physical_rows as phys
    import row_cells as cells

    assert __debug__ and np.__version__=="2.5.5"
    packet=arg.repo/"artifacts/kv-cache-reuse/rolling-pilots"
    source=packet/"bound-slack/ladder"
    ledger=source/"ladder-pg19-v2.json"
    address=source/"hierarchical-pg19.json"
    outputs={(x["case"],x["offset"]):x for x in json.loads(address.read_bytes())["results"]}
    cells.CAL=phys.CAL=tuple(name for name in cells.CAL if name.startswith("ruler-"))
    assert len(phys.CAL)==3
    fixed=phys.train(arg.raw,"external-ends",256)
    result=[]
    for case in json.loads(ledger.read_bytes())["cases"]:
        history=case["case"].removeprefix("smollm3-")
        archive=arg.raw/history/"layer_17.npz"
        assert phys.prior.digest(archive)==case["archive_sha256"]
        with np.load(archive,allow_pickle=False) as z:
            k,v=z["k"][:,0],z["v"][:,0]
            q=phys.prior.decode(z["q"][:,:4])
            positions=z["query_positions"]
        nominal=case["nominal"]
        cells.PHASES["length"]=(nominal-448,nominal-65)
        assert cells.PHASES["length"]==tuple(int(positions[i]) for i in (0,383))
        length=phys.train(arg.raw,"external-length",256)
        for policy,(basis,bits) in (("fixed64k",fixed),("scheduled_length",length)):
            pub=phys.Records(basis,bits)
            writer=phys.wire.Writer()
            phase={s["pool"]:s["offset"] for s in case["publication"]}
            for ref in case["rows"]:
                off=ref["offset"]
                m,n=ref["pool"],ref["visible"]
                for pool,_ in sorted(phase.items()):
                    if pub.m < pool <= m:
                        pub.write(k[pub.m:pool])
                        writer.advance(k,v,pool)
                row=dict(model="smollm3",workload="pg19",nominal=nominal,layer=17,group=0,position=n-1,
                         m=m,n=n,offset=off,replicas=[dict(shared_mark_sha256=ref["shared_mark_sha256"])])
                comparator=dict(transcript=ref["transcript"],paid_K_B=ref["split"]["query_K_B"],
                                signed_K_B=ref["signed"]["query_K_B"])
                directed=outputs[(case["case"],off)]
                assert directed["same_nominal_stops"] and directed["same_nominal_transcript"]
                measured=phys.answer(pub,writer,q[off],k[:n],v[:n],row,None,comparator,directed)
                assert measured["query_ledger_B"]["common_V"]==ref["common"]["V_B"]
                measured["directed_original_RMS_bounds"]=directed["upper_RMS"]
                measured["basis_sha256"]=phys.prior.sha(pub.basis_B)
                measured["archive_sha256"]=case["archive_sha256"]
                measured["case"],measured["policy"]=case["case"],policy
                measured.pop("hybrid_coarse_grant")
                result.append(measured)
                print(nominal,off,policy,measured["bought_K_B"]["raw"],comparator["paid_K_B"],
                      measured["proof"]["open_code_records"],flush=True)
    arg.out.write_text(json.dumps(dict(results=result,ledger_sha256=phys.prior.digest(ledger),
                                      output_word_reference_sha256=phys.prior.digest(address),
                                      independent_calibration=list(phys.CAL),
                                      scope="disjoint PG-19 histories; the fixed or scheduled phase reader remains linear"),
                                  indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    main()
