"""Price independently deflated full coded V records around the same values."""
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
import gzip
import json
from pathlib import Path
import struct
import sys
import zlib

from replay import WORK,file_hash,load,prepare
import numpy as np

TILE=128


def alignment(n):
    return (n+127)//128*128


def seal_records(stream,starts):
    """Length-stamped zlib payloads with raw fallback and tagged aligned offsets."""
    offsets=[]
    output=bytearray()
    for start,stop in zip(starts,starts[1:]):
        raw=bytes(stream[start:stop])
        compressed=zlib.compress(raw,level=1)
        block_size=alignment(2+len(compressed))
        if block_size<len(raw):
            assert len(compressed)<65536
            payload=struct.pack("<H",len(compressed))+compressed
            assert len(output)%128==0
            offsets.append(len(output)|1)
            output.extend(payload.ljust(block_size,b"\0"))
        else:
            offsets.append(len(output))
            output.extend(raw)
    offsets.append(len(output))
    lengths=[]
    for i, original in enumerate(round_trip(output,offsets)):
        assert original==stream[starts[i]:starts[i+1]]
        lengths.append((offsets[i+1]&~127)-(offsets[i]&~127))
    return np.asarray(lengths)


def round_trip(output,offsets):
    for at,next_ in zip(offsets,offsets[1:]):
        record=output[at&~127:next_&~127]
        if at&1:
            count,=struct.unpack_from("<H",record)
            assert not any(record[2+count:])
            yield zlib.decompress(record[2:2+count])
        else:
            yield record


def one_job(job):
    repo,capture,path,out=job
    packet=repo/"artifacts/kv-cache-reuse/growing-layer13"
    growing=load("deflate_value_recost_growing",packet/"replay.py")
    growing.setup(WORK)
    sys.path.insert(0,str(packet))
    from growing_wire import Values

    with gzip.open(path,"rt") as stream:
        nested=json.load(stream)
    source=nested["source"]
    id=source["id"]
    layer=source["layer"]
    raw_path=capture/id/f"layer_{layer:02d}.npz"
    assert file_hash(raw_path)==source["capture_npz_sha256"]
    with np.load(raw_path,allow_pickle=False) as data:
        raw_vals=data["v"]
    outrows=[]
    for group in (0,1):
        rows=[r for r in nested["rows"] if r["group"]==group]
        limit=(rows[-1]["rows"]-64)//TILE*TILE
        store=Values(.049)
        store.append(raw_vals[:limit,group])
        sizes=seal_records(store.stream,store.entries)
        diff=sizes-np.diff(store.entries)
        assert np.all(diff<=0)
        old=0
        for r in rows:
            pool=((r["rows"]-64)//TILE)
            saved_read=int(diff[:pool].sum())
            if r["phase"]=="warm":
                assert pool==old
                saved_write=0
            else:
                saved_write=int(diff[old:pool].sum())
            old=pool
            xd=r["arms"]["sign_magnitude_canonical_zero"]["delta_B"]
            outrows.append(dict(
                id=id,layer=layer,group=group,offset=r["offset"],phase=r["phase"],rows=r["rows"],
                deflate_full_read_delta_B=saved_read,deflate_full_writer_delta_B=saved_write,
                full_before_B=r["full_bytes"],full_deflated_B=r["full_bytes"]+saved_read+saved_write,
                nested_uncompressed_B=r["full_bytes"]+xd,
                nested_vs_deflate_full_delta_B=xd-saved_read-saved_write,
            ))
    (out/path.name).write_bytes(gzip.compress((json.dumps(dict(source=source,rows=outrows),separators=(",",":"))+"\n").encode(),mtime=0))
    return id,layer,len(outrows)


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for key in ("repo","capture","nested","output"):
        a.add_argument(key,type=Path)
    a.add_argument("--jobs",type=int,default=8)
    args=a.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    paths=sorted(args.nested.glob("*.json.gz"))
    assert paths
    prepare(args.repo)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        pending=[pool.submit(one_job,(args.repo,args.capture,p,args.output)) for p in paths]
        for future in as_completed(pending):
            print(*future.result(),flush=True)


if __name__=="__main__":
    main()
