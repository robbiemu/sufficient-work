"""Check literal packed bands and run the existing paid signed linear reader on one call.

For each selected new case use the final captured query, group 0, middle layer,
and the primary seed.
The full physical reader is slower than the broad sample/box replay.
"""
import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from replay_index import (B, D, GRID, LINE, PAGE, ROOT, ROW, SHA, digest_file, dyadic_roots,
                          key_bill, prep, seed_for, write, ClockForest, SignedPlan)
from audit_paid_signed import Paid
from replay_signed_prefix import SignedCache, SignedTile
from replay_split_prefix import band_mask, exact_widths, unpack_band, words_from_parts

LAYOUT=(0,1,2,3,7)


def audit_requested(cache,plan,pages,mask,source):
    """Read and decode only physical lines of exactly requested rows on three pages."""
    entries = np.frombuffer(cache.metadata,dtype="<u8",count=len(pages)+1,offset=16)
    pages = sorted(set([0,len(pages)//2,len(pages)-1]))
    receipts = []
    for page in pages:
        headbits = int(entries[page])
        offset, prefix_lines = headbits >> 16, headbits & 65535
        end = int(entries[page+1]) >> 16
        source_words = source[page*PAGE:(page+1)*PAGE]
        cases = [("first_sample",mask[page*PAGE:(page+1)*PAGE]),
                 ("boundary",np.isin(np.arange(PAGE),[0,1,5,7,8,31,63,127]))]
        for tag, rows in cases:
            ids = np.flatnonzero(rows)
            if not len(ids):
                continue
            touched_lines = set()
            def read_line(start):
                assert start % LINE == 0 and offset <= start < end
                touched_lines.add(start)
                return cache.stream[start:start+LINE]
            if prefix_lines == 65535:
                recovered = np.stack([np.frombuffer(read_line(offset+i*ROW)
                    +read_line(offset+i*ROW+LINE),dtype="<u2") for i in ids])
            else:
                top = offset+prefix_lines*LINE
                exp,sign = SignedTile(b"".join(read_line(p) for p in range(offset,top,LINE))).decode()
                width = exact_widths(exp[ids],LAYOUT,"row")
                code = (sign[ids]<<7).astype(np.uint16)
                for a,b in zip(LAYOUT,LAYOUT[1:]):
                    per = (b-a)*D//8
                    buf = bytearray()
                    for i in ids:
                        start = int(i*per)
                        data = read_line(top+start//LINE*LINE)
                        within = start % LINE
                        assert within+per <= LINE
                        buf.extend(data[within:within+per])
                    code |= unpack_band(bytes(buf),band_mask(width[b],width[a])).astype(np.uint16)
                    top += PAGE*per
                assert top == end
                recovered = words_from_parts(exp[ids],code)
            assert np.array_equal(recovered,source_words[ids])
            lone = np.zeros(len(source),dtype=bool)
            lone[page*PAGE:(page+1)*PAGE] = rows
            bill = key_bill(lone,0,dict(raw=plan.raw_pages,head=plan.bytes_by_page))
            assert bill["signed_lines_B"]-bill["directory_B"] == len(touched_lines)*LINE
            receipts.append(dict(page=page,mask=tag,requested=len(ids),literal_lines=len(touched_lines),
                                 returned_word_sha256=SHA(recovered.astype("<u2").tobytes())))
    return receipts


def replay(raw,source_receipt,output):
    with gzip.open(source_receipt,"rt") as f:
        receipt=json.load(f)
    row=receipt["rows"][-1]
    model,workload,length,layer,group = (row[k] for k in ("model","workload","nominal","layer","group"))
    pos,queries,allwords,keys,_,_ = prep(raw,model,layer,group)
    assert len(pos)-1 == row["offset"] and pos[-1] == row["position"] and digest_file(raw)==row["input_sha256"]
    n,m=row["n"],row["m"]
    words=allwords[:m]
    plan=SignedPlan.encode(words)
    widths=exact_widths(((words>>7)&255).astype(np.uint8),LAYOUT,"row")
    cache=SignedCache.encode(words,widths,plan,LAYOUT,"row")
    assert len(cache.metadata)+len(cache.stream)+(n-m)*ROW == row["compressed_exact_K"]["signed_lines_B"]
    del widths
    q=queries[-1]
    forest=ClockForest(dyadic_roots(m),seed_for((model,workload,length,layer,group,pos[-1]),0))
    marks=forest.complete(m)
    del forest
    primary=row["replicas"][0]
    assert SHA(marks.astype("<f8").tobytes()) == primary["shared_mark_sha256"]
    js=primary["stops"]["entry"]["levels"]
    assert all(j is not None for j in js)
    p=Paid(cache,LAYOUT,q,keys[m:n])
    shift=p.pivot()
    after_pivot=p.bytes
    events,heavy = p.entry_and_heavy(marks,np.array(js),shift)
    union=(events<len(GRID)).any(0)
    checked=row["tree"]["box_paid_pivot"]["addressed_clock"]
    assert SHA(events.astype("<u2").tobytes()) == checked["first_entry_sha256"]
    assert SHA(heavy.tobytes()) == checked["exact_heavy_sha256"]
    assert SHA(union.tobytes()) == primary["stops"]["entry"]["union_sha256"]
    assert np.array_equal(p.prefix[p.level==7],words[p.level==7])
    full = row["compressed_exact_K"]["signed_lines_B"]
    sample=row["ideal_row_reveals"]["raw_rows_B"]
    result=dict(source_sha256=digest_file(Path(__file__)),input_sha256=row["input_sha256"],
                source_receipt_sha256=digest_file(source_receipt), model=model,workload=workload,
                nominal=length,layer=layer,position=pos[-1],pool=m,actual_full_packed_B=full,
                paid_signed_K_B=p.bytes,after_pivot_signed_K_B=after_pivot,
                constant_directory_prefix_raw_tail_B=p.fixed,
                after_sample_signed_K_B=p.bytes-after_pivot,line_count_by_stage={
                    str(k):int(band.loaded.sum()) for k,band in p.bands.items()},
                addressed_first_entry_heavy_and_union_match=True,
                ideal_raw_headroom_to_paid_B_per_pool_row=(p.bytes-sample)/m,
                historical_full_band_model_B=row["tree"]["box_paid_pivot"]["signed_lines_with_headers_B"],
                literal_reads=audit_requested(cache,plan,list(range(m//PAGE)),union,words))
    write(output,result)
    print(model,workload,length,layer,round(p.bytes/full,4),result["ideal_raw_headroom_to_paid_B_per_pool_row"],flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("raw","receipt","output"):
        p.add_argument(arg,type=Path)
    ns=p.parse_args()
    replay(ns.raw,ns.receipt,ns.output)
