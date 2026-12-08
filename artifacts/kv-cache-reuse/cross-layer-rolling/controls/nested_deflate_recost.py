"""Apply identical restart-per-record Deflate to full and selected nested V reads."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from collections import defaultdict
import gzip
import json
from pathlib import Path
import sys

import numpy as np

from deflate_control import seal_records
from replay import WORK, file_hash, load, prepare
from nested_frontier_recost import align, directories

TILE, DIM, ETA, SIDECAR = 128, 128, .049, 896
WIDTHS=np.array([4,6,8,16],dtype="u1")


def packs(rows, bits):
    flags=(rows[:,:,None]>>np.arange(bits,dtype="u1"))&1
    return np.packbits(flags.reshape(len(rows),DIM*bits),axis=1,bitorder="little")


def unpacks(code,bits):
    flags=np.unpackbits(code,axis=1,bitorder="little").reshape(len(code),DIM,bits)
    return np.bitwise_or.reduce(flags<<np.arange(bits,dtype="u1"),axis=2)


def serialize(value, raw_words, fine_values, widths):
    tags=np.searchsorted(WIDTHS,widths).astype("u1")
    pre=bytearray()
    su=bytearray()
    at_pre=[0]
    at_su=[0]
    for beg in range(0,len(raw_words),TILE):
        words=raw_words[beg:beg+TILE]
        original=value.li.decode(words)
        mode=widths[beg:beg+TILE]
        local=tags[beg:beg+TILE].reshape(-1,4)
        pre_sizes=np.where(mode==16,2*DIM,DIM//2+4)
        pre_starts=32+np.cumsum(pre_sizes)-pre_sizes
        extra=np.where(mode==16,0,mode-4)
        su_sizes=extra.astype("i8") * DIM//8
        su_starts=np.cumsum(su_sizes)-su_sizes
        prefix=np.zeros(align(32+int(pre_sizes.sum())),dtype="u1")
        suffix=np.zeros(align(int(su_sizes.sum())),dtype="u1")
        first=local[:,0]|(local[:,1]<<2)|(local[:,2]<<4)|(local[:,3]<<6)
        prefix[:32]=first
        seen_tags=((first[:,None]>>np.arange(0,8,2,dtype="u1"))&3).reshape(-1)
        assert np.array_equal(WIDTHS[seen_tags],mode)
        for width in WIDTHS:
            selected=np.flatnonzero(mode==width)
            if not len(selected):
                continue
            loc=pre_starts[selected,None]
            if width==16:
                ranges=loc+np.arange(2*DIM)
                prefix[ranges]=words[selected].astype("<u2").view("u1")
                decoded=value.li.decode(prefix[ranges].view("<u2"))
            else:
                native=original[selected]
                code,scale=value.quantize(native,np.abs(native).max(1),int(width))
                code=code.astype("i8")
                low_bits=int(width)-4
                signed_magnitude=(code<0).astype("u1")<<3
                first_digit=signed_magnitude|(np.abs(code)>>low_bits).astype("u1")
                prefix_ranges=loc+4+np.arange(DIM//2)
                prefix[prefix_ranges]=packs(first_digit,4)
                scale_ranges=loc+np.arange(4)
                prefix[scale_ranges]=scale.view("u1").reshape(-1,4)
                row_scale=prefix[scale_ranges].view("<f4").reshape(-1)
                read_prefix=unpacks(prefix[prefix_ranges],4)
                group_sign=np.where((read_prefix&8)!=0,-1,1)
                exact=(read_prefix&7).astype("i8")<<low_bits
                if low_bits:
                    last_digit=(np.abs(code)&((1<<low_bits)-1)).astype("u1")
                    suffix_ranges=su_starts[selected,None]+np.arange(DIM*low_bits//8)
                    suffix[suffix_ranges]=packs(last_digit,low_bits)
                    exact |= unpacks(suffix[suffix_ranges],low_bits).astype("i8")
                signed=group_sign*exact
                assert np.array_equal(signed,code)
                decoded=signed*row_scale[:,None]
            assert np.array_equal(decoded,fine_values[beg:beg+TILE][selected])
        pre.extend(prefix.tobytes())
        su.extend(suffix.tobytes())
        at_pre.append(len(pre))
        at_su.append(len(su))
    return (pre,at_pre),(su,at_su)


def task(job):
    repo,capture,path,output,directed=job
    packet=repo/"artifacts/kv-cache-reuse/growing-layer13"
    growing=load("nested_v_deflate_growing",packet/"replay.py")
    growing.setup(WORK)
    sys.path.insert(0,str(packet))
    import greedy_baselines as value
    from growing_wire import Values

    with gzip.open(path,"rt") as f:
        nested=json.load(f)
    source=nested["source"]
    case=source["id"]
    layer=source["layer"]
    raw_path=capture/case/f"layer_{layer:02d}.npz"
    assert file_hash(raw_path)==source["capture_sha256" if directed else "capture_npz_sha256"]
    with np.load(raw_path,allow_pickle=False) as captures:
        words=captures["v"]
    receipts=[]
    for group in (0,1):
        rows=[r for r in nested["rows"] if r["group"]==group]
        final=(rows[-1]["rows"]-64)//TILE*TILE
        original=Values(ETA)
        decoded,tags=original.append(words[:final,group])
        pre,refined=serialize(value,words[:final,group],decoded,tags)
        fine_comp=seal_records(original.stream,original.entries)
        pre_comp=seal_records(*pre)
        refined_comp=seal_records(*refined)
        fine_sizes=np.diff(original.entries)
        plain_pre=np.diff(pre[1])
        plain_refine=np.diff(refined[1])
        before=0
        for r in rows:
            pages=(r["rows"]-64)//TILE
            if directed:
                exact=r["complete"]
                arm=r["rolling"]
                assert not exact["retry"]
                candidate=dict(mask_hex=arm["coarse_mask_hex"],bytes=arm["bytes"],
                               nested_value_B=arm["bill"]["value_read"]+arm["bill"]["certificate_read"])
                complete_kv=exact["bytes"]
                complete_value=exact["bill"]["value_read"]
                retry=arm["retry"]
            else:
                candidate=r["arms"]["sign_magnitude_canonical_zero"]
                complete_kv=r["full_bytes"]
                complete_value=r["full_v"]
                retry=False
            closed=np.unpackbits(np.frombuffer(bytes.fromhex(candidate["mask_hex"]),dtype="u1"),
                                 bitorder="little",count=pages).astype(bool)
            od,nd=directories(pages)
            tail=2*DIM*(r["rows"]-pages*TILE)
            assert complete_value==od+tail+int(fine_sizes[:pages].sum())
            nested_raw=nd+tail+int((plain_pre[:pages]+np.where(closed,0,plain_refine[:pages])+SIDECAR).sum())
            assert retry or candidate["nested_value_B"]==nested_raw
            read0=int((fine_comp[:pages]-fine_sizes[:pages]).sum())
            # After a certified retry the discarded attempt's mask may be
            # absent. Waive no nested read bytes on these calls.
            read1=0 if retry else int((pre_comp[:pages]-plain_pre[:pages]).sum()+
                                      (refined_comp[:pages][~closed]-plain_refine[:pages][~closed]).sum())
            write0=int((fine_comp[before:pages]-fine_sizes[before:pages]).sum())
            write1=int((pre_comp[before:pages]-plain_pre[before:pages]).sum()+
                       (refined_comp[before:pages]-plain_refine[before:pages]).sum())
            if r["phase"]=="warm":
                assert write0==write1==0 and before==pages
            before=pages
            baseline_unc=complete_kv
            baseline_comp=baseline_unc+read0+write0
            nested_unc=candidate["bytes"]
            nested_comp=nested_unc+read1+write1
            receipts.append(dict(id=case,layer=layer,offset=r["offset"],group=group,phase=r["phase"],
                                 rows=r["rows"],coarse_tiles=int(closed.sum()),retry=retry,
                                 control_uncompressed_B=baseline_unc,control_deflated_B=baseline_comp,
                                 nested_uncompressed_B=nested_unc,nested_deflated_B=nested_comp,
                                 delta_deflate_vs_deflate_B=nested_comp-baseline_comp,
                                 control_deflate_reads_saved_B=-read0,control_deflate_writes_saved_B=-write0,
                                 nested_deflate_reads_saved_B=-read1,nested_deflate_writes_saved_B=-write1))
    target=output/path.name
    target.write_bytes(gzip.compress((json.dumps(dict(source=source,rows=receipts),separators=(",",":"))+"\n").encode(),mtime=0))
    return case,layer,len(receipts)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for part in ("repo","capture","nested","out"):
        ap.add_argument(part,type=Path)
    ap.add_argument("--jobs",type=int,default=9)
    ap.add_argument("--directed",action="store_true")
    args=ap.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    prepare(args.repo)
    indexed=sorted(args.nested.glob("*.json.gz"))
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        queued=[pool.submit(task,(args.repo,args.capture,path,args.out,args.directed)) for path in indexed]
        for done in as_completed(queued):
            print(*done.result(),flush=True)


if __name__=="__main__":
    main()
