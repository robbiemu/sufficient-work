"""Reconstruct both frozen Deflate traffic ledgers from operand words and row masks."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import gzip
import json
from pathlib import Path
import sys

import numpy as np

from replay import WORK, file_hash, load, prepare
from nested_deflate_recost import serialize
from nested_frontier_recost import directories
from deflate_control import seal_records

TILE,ROW,SIDECAR=128,256,896
RUNNER_SHA="da41da79521dd18018c56cd134f56d1c2c97845621ef8c118fc1193c4a5e876b"
WIRE_SHA="c53e6dce118752973cf17eaa44ad8226092871f9eb27f2a17425b49c69aaec52"


def expected_ledger(phase,offset,rows,previous,pool,directory_k,directory_v,key_delta,value_delta,
                    key_read,value_read,fields_write,fields_read=None):
    expected={"key_read":key_read,"value_read":value_read,"fallback_read":0}
    if fields_read is not None:
        expected["certificate_read"]=fields_read
    if offset:
        expected["append_raw_pair_write"]=2*ROW
    if phase=="warm":
        assert pool==previous
    else:
        assert pool>previous and (previous==0 or pool-previous==TILE)
        expected.update(
            seal_raw_pair_read=2*ROW*(pool-previous),
            seal_key_data_write=key_delta,
            seal_value_data_write=value_delta,
            seal_key_directory_write=directory_k,
            seal_value_directory_write=directory_v,
            seal_static_write=fields_write,
        )
        if previous:
            expected["seal_directory_read"]=directory_k+directory_v
        else:
            expected["cold_raw_tail_write"]=2*ROW*(rows-pool)
    return expected


def verify_group(records,case,group,k,v,repo):
    packet=repo/"artifacts/kv-cache-reuse/growing-layer13"
    growing=load("directed_price_growing",packet/"replay.py")
    growing.setup(WORK)
    sys.path.insert(0,str(packet))
    import check_mass_formats as fmt
    import greedy_baselines as value
    from growing_wire import Values

    pool_final=records[-1]["sealed"]
    values=Values(.049)
    full,widths=values.append(v[:pool_final,group])
    prefix,refinement=serialize(value,v[:pool_final,group],full,widths)
    fine_comp=seal_records(values.stream,values.entries)
    pre_comp=seal_records(*prefix)
    refined_comp=seal_records(*refinement)
    keys=fmt.DeflateCache()
    previous=0
    measurements=[]
    for r in records:
        offset,pool,n,phase=(r[key] for key in ("offset","sealed","rows","phase"))
        pages=pool//TILE
        start=len(keys.stream)
        if pool!=previous:
            keys.append(k[previous:pool,group])
        directory_k=len(keys.metadata())
        kd=len(keys.stream)-start
        old_pages=previous//TILE
        assert 64 <= n-pool <= 191
        tail=ROW*(n-pool)
        complete=r["complete"]
        nested=r["rolling"]
        if complete["retry"] or nested["retry"]:
            raise ValueError(f"Retry requires separate accounting: {case} group {group}, offset {offset}")
        closed=np.unpackbits(np.frombuffer(bytes.fromhex(nested["coarse_mask_hex"]),dtype="u1"),
                             bitorder="little",count=pages).astype(bool)
        assert closed.sum()==nested["coarse_tiles"]
        assert np.all(refined_comp[:pages][closed] > 0)
        control_dir,nested_dir=directories(pages)
        control_write=int(fine_comp[old_pages:pages].sum())
        nested_write=int(pre_comp[old_pages:pages].sum()+refined_comp[old_pages:pages].sum())
        key_read=directory_k+len(keys.stream)+tail
        complete_read=control_dir+int(fine_comp[:pages].sum())+tail
        nested_read=nested_dir+int(pre_comp[:pages].sum()+refined_comp[:pages][~closed].sum())+tail
        book={
            "complete":expected_ledger(phase,offset,n,previous,pool,directory_k,control_dir,kd,
                                       control_write,key_read,complete_read,0),
            "rolling":expected_ledger(phase,offset,n,previous,pool,directory_k,nested_dir,kd,
                                      nested_write,key_read,nested_read,SIDECAR*(pages-old_pages),SIDECAR*pages)
        }
        for key, bills in book.items():
            got=r[key]
            assert got["bill"]==bills,(case,group,offset,key,got["bill"],bills)
            assert got["bytes"]==sum(bills.values())
        measurements.append(dict(case=case,group=group,offset=offset,phase=phase,rows=n,
                                 masks_accepted=int(closed.sum()),fields=book))
        previous=pool
    return measurements


def work(job):
    repo,captures,path,out=job
    with gzip.open(path,"rt") as stream:
        d=json.load(stream)
    source=d["source"]
    assert source["replay_sha256"]==RUNNER_SHA and source["value_code_source_sha256"]==WIRE_SHA
    case=source["id"]
    layer=source["layer"]
    case_path=captures/case
    raw_file=case_path/f"layer_{layer:02d}.npz"
    assert source["capture_sha256"]==file_hash(raw_file)
    assert source["manifest_sha256"]==file_hash(case_path/"manifest.json")
    with np.load(raw_file,allow_pickle=False) as n:
        k,v,positions=(n[name] for name in ("k","v","query_positions"))
    records=[]
    for group in (0,1):
        fields=[row for row in d["rows"] if row["group"]==group]
        assert fields and all(r["rows"]==positions[r["offset"]]+1 for r in fields)
        records.extend(verify_group(fields,case,group,k,v,repo))
    payload=dict(case=case,layer=layer,
                 audited_receipt_sha256=file_hash(path),source_sha256=file_hash(Path(__file__)),
                 draws=len(records),rows=records)
    (out/path.name).write_bytes(gzip.compress((json.dumps(payload,separators=(",",":"))+"\n").encode(),mtime=0))
    return case,layer,len(records)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("repo","capture","receipts","out"):
        p.add_argument(name,type=Path)
    p.add_argument("--case",action="append")
    p.add_argument("--layer",type=int,action="append")
    p.add_argument("--jobs",type=int,default=4)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    prepare(a.repo)
    files=[]
    for path in sorted(a.receipts.glob("*.json.gz")):
        case,l=path.name.removesuffix(".json.gz").rsplit("-L",1)
        if (a.case and case not in a.case) or (a.layer and int(l) not in a.layer):
            continue
        if (a.out/path.name).is_file():
            continue
        files.append(path)
    assert files
    with ProcessPoolExecutor(max_workers=a.jobs) as pool:
        queued=[pool.submit(work,(a.repo,a.capture,path,a.out)) for path in files]
        for done in as_completed(queued):
            print("Reconciled",*done.result(),flush=True)


if __name__=="__main__":
    main()
