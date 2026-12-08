#!/usr/bin/env python3
"""Rebuild serialized split and signed backing, then replay newer split addresses."""
import argparse
import hashlib
import json
from pathlib import Path
import os
import sys

import numpy as np


def read(path):
    return json.loads(path.read_bytes())


def line_ceil(x):
    return -(-x//128)*128


def changed_lines(before, after):
    assert len(before) % 128 == len(after) % 128 == 0
    padded = before.ljust(len(after),b"\0")
    hits = [i for i in range(0,len(after),128) if after[i:i+128] != padded[i:i+128]]
    return (len(hits)*128, sum(i<len(before) for i in hits)*128)


def map_row(p, group, off, tape_sha):
    keys = ("model","workload","nominal","layer","group","position")
    row = dict(zip(keys,("smollm3","pg19-later-window-100000",65536,17,group,65088+off),strict=True))
    row.update(offset=off,m=p["pool"],n=p["pool"]+p["tail"])
    row["replicas"] = [dict(shared_mark_sha256=tape_sha, stops=dict(entry=dict(levels=p["stops"])))]
    return row


def reprice_rolling(data):
    fields = ("key_read","value_read","certificate_read","fallback_read")
    sealed_k,sealed_v,life_total = 0,0,0
    for r in data["rows"]:
        off,m,tail = r["offset"],r["progressive"]["pool"],r["progressive"]["tail"]
        n,pages=m+tail,m//128
        receipt=r["rolling"]
        b=receipt["bill"]
        seal={k:v for k,v in b.items() if k not in fields}
        if off in (0,127,255,383):
            sealed_k+=seal["seal_key_data_write"]
            sealed_v+=seal["seal_value_data_write"]
        k_dir=line_ceil(32+8*(pages+1))
        v_dir=line_ceil(32+16*(pages+1))
        cert=line_ceil(784*pages)
        base_k=sealed_k+k_dir+tail*256
        base_v=sealed_v+v_dir+tail*256
        assert b["key_read"]==base_k and b["value_read"]==base_v-receipt["omitted_B"] and b["certificate_read"]==cert
        assert receipt["capacity_B"]==base_k+base_v+cert
        life_total+=sum(seal.values())
    life_total+=(384-len(data["rows"]))*512
    return life_total


def verify(args):
    sys.path.insert(0,str(args.split))
    sys.path.insert(0,str(args.scratch))
    import paid as split
    import lifetime
    archive=Path(os.environ["K_FRESH_CAPTURE"]) / "raw/smollm3/pg19-65536-later/layer_17.npz"
    reference=read(args.scratch/"fresh-rolling"/f"L17-G{args.group}.json")
    fp32={r["offset"]:r for r in read(args.scratch/f"fresh-fp32-g{args.group}.json")["checks"]}
    with archive.open("rb") as source:
        assert hashlib.file_digest(source,"sha256").hexdigest()==reference["archive_sha256"]
    with np.load(archive,allow_pickle=False) as z:
        q=split.prior.decode(z["q"][:,4*args.group:4*(args.group+1)])
        k,v=z["k"][:,args.group].copy(),z["v"][:,args.group].copy()
    writer=split.SplitWriter(split.old.load_producer(args.producer))
    prev={layout:b"" for layout in ("signed","rank","locator")}
    old_data={layout:0 for layout in ("signed","3+1","2+1+1")}
    life=[]
    capacity={layout:0 for layout in ("signed","3+1","2+1+1","rolling")}
    rows=[]
    for r in reference["rows"]:
        off=r["offset"]
        p,s,roll=r["progressive"],r["shorter_prefix"],r["rolling"]
        m,n=p["pool"],p["pool"]+p["tail"]
        if m != writer.pool:
            w=writer.advance(k,v,m)
            signed=lifetime.signed_state(k[:m])
            rank=np.asarray(writer.offsets,dtype="<u8").tobytes()
            rank=rank.ljust(line_ceil(len(rank)),b"\0")
            locator=bytes(writer.locators).ljust(line_ceil(len(writer.locators)),b"\0")
            full={"signed":signed.metadata,"rank":rank,"locator":locator}
            changed={layout:changed_lines(prev[layout],payload) for layout,payload in full.items()}
            prev=full
            sealed_K={layout:base for layout,base in (
                ("signed",len(signed.stream)+len(signed.metadata)),
                ("3+1",w["index_and_backing_B"]-w["added_directory_B"]),
                ("2+1+1",w["index_and_backing_B"]))}
            assert sealed_K=={"signed":reference["phase"][str(m)]["signed"],
                              "3+1":p["published_backing_B"],"2+1+1":s["published_B"]}
            payload_size={"signed":len(signed.stream),
                          "3+1":sealed_K["3+1"]-len(rank),
                          "2+1+1":sealed_K["2+1+1"]-len(rank)-len(locator)}
            assert all(payload_size[layout]>=old_data[layout] for layout in payload_size)
            seal_bytes = {}
            for layout,directories in (("signed",("signed",)),("3+1",("rank",)),("2+1+1",("rank","locator"))):
                seal_bytes[layout] = dict(sealed_K_B=sealed_K[layout],
                    new_K_data_B=payload_size[layout]-old_data[layout],
                    directory_write_B=sum(changed[name][0] for name in directories),
                    unfused_directory_line_read_B=sum(changed[name][1] for name in directories))
            old_data=payload_size
            life.append(dict(offset=off,pool=m,seal_bytes=seal_bytes))
        for layout,c in life[-1]["seal_bytes"].items():
            capacity[layout]=max(capacity[layout],c["sealed_K_B"]+(n+p["tail"])*256+128)
        capacity["rolling"]=max(capacity["rolling"],roll["capacity_B"])
        if args.endpoints and off not in (0,383):
            continue
        row=map_row(p,args.group,off,fp32[off]["posthoc"]["tape_sha256"])
        compare={"signed_selective":dict(total_K_B=p["signed_K_B"],transcript=p["transcript"])}
        got=split.run_query(writer,q[off],k,v,row,compare)
        for name,expected in (
            ("base_B",s["base_B"]),("fine_B",s["fourth_B"]),("rank_B",s["rank_B"]),
            ("checkpoint_directory_B",s["row_directory_B"]),("rank_row_mask_sha256",s["reveal_mask_sha256"]),
            ("directory_B",s["page_directory_B"]),("checkpoint_line_ids_sha256",s["row_directory_line_sha256"]),
            ("rank_line_ids_sha256",p["rank_line_ids_sha256"]),("fine_line_ids_sha256",p["fine_line_ids_sha256"]),
            ("common_V_B",p["common_V_B"]),("stops",p["stops"]),("transcript",p["transcript"])):
            assert got[name]==expected,(args.group,off,name,got[name],expected)
        extra=got["paid_K_B"]-s["paid_K_B"]
        assert extra == got["third_B"]-s["addressed_plane_B"]["3"]
        assert extra>=0
        rows.append(dict(offset=off,paid_K_B=got["paid_K_B"],terminal_K_B=s["paid_K_B"],
                         terminal_undercharge_B=extra,signed_K_B=p["signed_K_B"],base3_K_B=p["paid_K_B"],
                         rolling_K_B=roll["bill"]["key_read"],work=got["work"]))
        print("Group",args.group,"offset",off,"extra third plane",extra,flush=True)
    # Treat V and norm as common to the three sampled arms. Direct writers can
    # receive prefill rows while produced, but count direct cold raw writes and
    # all 383 additional incoming K/V rows; the archive rolling bill uses rereads.
    cold_raw_KV_B=(65089+65)*256
    append_B=383*512
    common_norm_write_B=len(life)*128
    for layout in ("signed","3+1","2+1+1"):
        entry=[r["seal_bytes"][layout] for r in life]
        result=dict(cold_raw_KV_B=cold_raw_KV_B,append_raw_KV_B=append_B,norm_write_B=common_norm_write_B,
                    new_K_data_B=sum(e["new_K_data_B"] for e in entry),
                    directory_write_B=sum(e["directory_write_B"] for e in entry),
                    unfused_directory_line_read_B=sum(e["unfused_directory_line_read_B"] for e in entry))
        result["direct_fused_total_B"]=sum(v for k,v in result.items() if k!="unfused_directory_line_read_B")
        totals[layout]=result
    totals["rolling"]={"archived_total_B":reprice_rolling(reference)}
    args.output.write_text(json.dumps(dict(group=args.group,phases=life,lifecycle=totals,paid_split_rows=rows,
                                          peak_persistent_KV_B=capacity),indent=2,sort_keys=True)+"\n")


ap=argparse.ArgumentParser(description=__doc__)
for arg in ("scratch","split","producer","output"):
    ap.add_argument(arg,type=Path)
ap.add_argument("group",type=int,choices=(0,3))
ap.add_argument("--endpoints",action="store_true")
args=ap.parse_args()
totals={}
verify(args)
