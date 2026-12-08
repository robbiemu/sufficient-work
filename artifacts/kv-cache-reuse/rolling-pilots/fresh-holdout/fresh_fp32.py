#!/usr/bin/env python3
"""Apply the reviewed directed issuer to the fresh group-0 and group-3 slice."""
import argparse
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

import fresh_transfer as fresh
import progressive_rows as p
import kv_cert_intervals as iv


def load(path, label):
    spec = importlib.util.spec_from_file_location(label,path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


def main():
    if not __debug__:
        raise RuntimeError("the certificate replay requires assertions enabled")
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("root","producer","guarded","accounting","output"):
        parser.add_argument(name,type=Path)
    parser.add_argument("group",type=int,choices=(0,3))
    parser.add_argument("--endpoints",action="store_true")
    args=parser.parse_args()
    assert not args.output.exists()
    pins={
        "gate.py":"a55ebdd8dc567d1a340be9722375a44e032b9dfa649977683e255bd4e11c4e4b",
        "replay.py":"e19eb22e98d36443f24e72e77e08751867768f64eaa13a9fec0e88a8bd4416c7"}
    for name,digest in pins.items():
        assert p.prior.digest(args.guarded/name)==digest
    sys.path.insert(0, str(args.guarded.resolve()))
    issued=load(args.guarded/"replay.py","fresh_issuer")
    issued.p=p
    issued.iv=iv
    issued.gate=load(args.guarded/"gate.py","fresh_word_gate")
    issued.glo,issued.ghi=issued.gate.exact_grid(p.GRID)
    raw,manifest=fresh.read_pin(args.root)
    layer,group=17,args.group
    qword,kword,vword,positions,digest=fresh.loaded_group(raw,manifest,layer,group)
    q=p.prior.decode(qword)
    pools=(positions+1-64)//p.PAGE*p.PAGE
    writer=p.Writer(p.load_producer(args.producer))
    ledger=json.loads((args.accounting/f"L17-G{group}.json").read_bytes())
    assert ledger["archive_sha256"]==digest
    old={x["offset"]:x["progressive"] for x in ledger["rows"]}
    schedule=(0,383) if args.endpoints else fresh.SCHEDULE
    results=[]
    for off in schedule:
        m,n=int(pools[off]),int(positions[off])+1
        if m>writer.pool:
            writer.advance(kword,vword,m)
        identity=("smollm3","pg19-later-window-100000",65536,layer,group,n-1)
        seed=p.ref.seed_for(identity,0)
        tape=issued.TapeOracle(m,seed)
        try:
            result,work=issued.paid_query(writer,q[off],kword[m:n],vword[:n],tape)
        except AssertionError as e:
            rec=dict(offset=off,group=group,issue=False,guard=str(e))
        else:
            completed=p.ref.ClockForest(p.ref.dyadic_roots(m),seed).complete(m)
            row=dict(zip(("model","workload","nominal","layer","group","position"),identity))
            row["replicas"]=[dict(shared_mark_sha256=issued.hash_array(completed.astype("<f8")))]
            checked=issued.posthoc_audit(result,work,q[off],kword[:n],vword[:n],m,row,old[off])
            assert all(value for key, value in checked.items() if key.startswith("equals_nominal_"))
            bound=[max(term["ratio_upper"] for term in h[-1]["endpoints"]) for h in result["head_checks"]]
            assert all(x<=.05 for x in bound)
            rec=dict(offset=off,group=group,issue=True,stops=result["stops"],upper_RMS=bound,
                     output_words_sha256=result["output_sha256"],actual_read_bill=result["bill"],
                     posthoc=checked)
        results.append(rec)
        print(group,off,rec.get("upper_RMS",rec.get("guard")),flush=True)
    args.output.write_text(json.dumps(dict(archive_sha256=digest,word_issuer_sha256=pins,
        group=group,pinned_ideal_event_model="5% false issuance probability per head",
        checks=results),indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    main()
