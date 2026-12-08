#!/usr/bin/env python3
"""Price a fixed progressive key layout over the same 384-query development history."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

import progressive_rows as learner
from kv_cert_intervals import _score_enclosure

prior, ref, wire = learner.prior, learner.ref, learner.wire
PAGE, D, ROW, LINE, GRID = learner.PAGE, learner.D, learner.ROW, learner.LINE, learner.GRID


def payload_atlas(writer):
    """Extract exact wire boxes and byte intervals for replay verification."""
    p = writer.producer
    by_depth = {3:([],[]),4:([],[])}
    rank_starts, rank_ends = [], []
    for page,base in enumerate(writer.offsets[:-1]):
        offs = page*learner.BASE_B
        header = bytes(writer.base[offs:offs+learner.HEADER_B])
        payload = bytes(writer.base[offs+learner.HEADER_B:offs+learner.BASE_B])
        l3,u3,codes = p.boxes(header,payload)
        start = page*learner.FINE_B
        bits = np.unpackbits(np.frombuffer(writer.fine,dtype=np.uint8,
            count=learner.FINE_B,offset=start),bitorder="little").reshape(PAGE,D).astype(bool)
        mid = learner.midpoints(header,codes)
        l4,u4 = np.where(bits,prior.down(mid),l3),np.where(bits,u3,prior.up(mid))
        by_depth[3][0].append(l3)
        by_depth[3][1].append(u3)
        by_depth[4][0].append(l4)
        by_depth[4][1].append(u4)
        ranks = int(base)+np.r_[0,np.cumsum(learner.widths(l3,u3))]
        rank_starts.extend(ranks[:-1])
        rank_ends.extend(ranks[1:])
    boxed = {}
    for b,(low,high) in by_depth.items():
        lo,hi = np.vstack(low),np.vstack(high)
        boxed[b] = (lo,hi,np.maximum(np.abs(lo).max(1),np.abs(hi).max(1)))
    return boxed, np.asarray(rank_starts), np.asarray(rank_ends)


def box_upper(q, box, m):
    lo,hi,highest = box
    positive,negative = np.maximum(q,0.),np.minimum(q,0.)
    total = positive @ hi[:m].T + negative @ lo[:m].T
    return _score_enclosure(total,np.abs(q).max(1),highest[:m],D)[1]


def sampled_proposals(hi, pivot_lo, marks, levels):
    """Fast terminal address pricing with a directed retest near a comparison boundary."""
    cut = GRID[levels,None]
    log_floor = np.log(cut)+np.log(marks)
    excess = np.minimum(0.,prior.up(hi-pivot_lo[:,None])) - log_floor
    possible = excess >= 0
    near = (np.abs(excess) < 1.e-9).any(0)
    if near.any():
        bound = wire.upper_weights(hi[:,near],pivot_lo)
        possible[:,near] = prior.up(bound/marks[near]) >= cut
    return possible.any(0),int(near.sum())


def rank_lines(starts, ends, mask):
    selected = np.flatnonzero(mask)
    lines = set()
    for i in selected:
        a,b=starts[i],ends[i]
        if a<b:
            lines.update(range(a//LINE,(b+LINE-1)//LINE))
    return sorted(lines)


def lines_hash(lines):
    return prior.sha(np.asarray(lines,dtype="<u4").tobytes())


def call(data, compared, atlas, identity, phase_writes):
    q,k,positions,pools = data
    boxes,starts,ends = atlas
    offset = compared["offset"]
    m = int(pools[offset])
    n = int(positions[offset])+1
    h = len(q[offset])
    assert compared["pool"] == m and compared["tail"] == n-m
    marks = ref.ClockForest(ref.dyadic_roots(m),ref.seed_for((*identity,n-1),0)).complete(m)
    assert prior.sha(marks.astype("<f8").tobytes()) == compared["mark_sha256"]
    hi3 = box_upper(q[offset],boxes[3],m)
    hi4 = np.minimum(hi3,box_upper(q[offset],boxes[4],m))
    dense = q[offset] @ k[:n].T / math.sqrt(D)
    dlo,dhi = prior.scores(q[offset],k[:n])
    assert np.all(hi3 >= dhi[:,:m]) and np.all(hi4 >= dhi[:,:m])
    pivot_i = dense.argmax(1)
    win = np.arange(h),pivot_i
    shift = dense[win]
    pivot_lo = dlo[win]
    assert np.all((dhi >= pivot_lo[:,None]).sum(1)==1), "Unpriced pivot tie"
    pivot = (hi3 >= pivot_lo[:,None]).any(0)
    levels=np.asarray(compared["stop"],dtype=np.int64)
    assert not compared["fallback"]
    w = np.exp(dense-shift[:,None])
    light_index = np.searchsorted(-GRID,-w[:,:m]/marks)
    first = np.where(light_index<=levels[:,None],light_index,len(GRID))
    heavy = w[:,:m] >= GRID[levels,None]
    transcript = prior.transcript(first,heavy)
    assert transcript == compared["transcript"]
    seeds3,near3=sampled_proposals(hi3,pivot_lo,marks,levels)
    seeds4,near4=sampled_proposals(hi4,pivot_lo,marks,levels)
    assert np.all(seeds3 | ~seeds4) and np.all(seeds4 | ~(first<len(GRID)).any(0))
    fine=np.flatnonzero(seeds3.reshape(-1,learner.ROWS_PER_FINE_LINE).any(1)).tolist()
    reveal = seeds4|pivot
    ranks=rank_lines(starts,ends,reveal)
    directory=learner.ceil_line(8*(m//PAGE+1))
    base_B = m//PAGE*learner.BASE_B
    fine_B,rank_B = len(fine)*LINE,len(ranks)*LINE
    total = base_B+fine_B+rank_B+directory+ROW*(n-m)
    samples = int((first<len(GRID)).any(0).sum())
    signed=compared["signed_query_B"]
    return dict(offset=offset,pool=m,tail=n-m,stops=levels.tolist(),signed_K_B=signed,
        paid_K_B=total,K_margin_B=signed-total,base_B=base_B,fine_B=fine_B,
        rank_B=rank_B,directory_B=directory,published_backing_B=phase_writes[m],
        funded_pivot_rows=int(pivot.sum()),sample_proposals=int(seeds4.sum()),
        coarse_proposals=int(seeds3.sum()),rank_pool_rows=int(reveal.sum()),sampled_rows=samples,
        common_V_B=(samples+n-m)*ROW,near_cut_retests=near3+near4,transcript=transcript,
        rank_row_mask_sha256=prior.sha(np.packbits(reveal,bitorder="little").tobytes()),
        fine_line_ids_sha256=lines_hash(fine),rank_line_ids_sha256=lines_hash(ranks))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("producer",type=Path)
    p.add_argument("archive",type=Path)
    p.add_argument("signed_cadence",type=Path)
    p.add_argument("paid",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--boundaries-only",action="store_true")
    args=p.parse_args()
    assert not args.output.exists() and prior.digest(args.archive)==prior.TEST_SHA
    paid=json.loads(args.paid.read_bytes())["queries"]
    endpoints={q["offset"]:q for q in paid}
    cadence=[json.loads(line) for line in args.signed_cadence.read_text().splitlines()]
    assert {r["offset"] for r in cadence}==set(range(384))
    with np.load(args.archive,allow_pickle=False) as z:
        positions=z["query_positions"]
        q=prior.decode(z["q"][:,:4])
        kw,vw=z["k"][:,0].copy(),z["v"][:,0].copy()
    pools=((positions+1-64)//PAGE)*PAGE
    plan=learner.Writer(learner.load_producer(args.producer))
    layout={}
    for stop in np.unique(pools).tolist():
        layout[stop] = plan.advance(kw,vw,stop)["index_and_backing_B"]
    atlas=payload_atlas(plan)
    data = q,prior.decode(kw),positions,pools
    identity = "smollm3","pg19",65536,17,0
    front = [0,383,126,127,254,255,382]
    matching = ("stops","base_B","fine_B","rank_B","directory_B","paid_K_B","signed_K_B",
        "rank_pool_rows","sample_proposals","sampled_rows","common_V_B","transcript",
        "rank_row_mask_sha256","fine_line_ids_sha256","rank_line_ids_sha256")
    for row in cadence:
        i=row["offset"]
        if args.boundaries_only and i not in front:
            continue
        result=call(data,row,atlas,identity,layout)
        if i in endpoints:
            for field in matching:
                assert result[field]==endpoints[i][field],(i,field,result[field],endpoints[i][field])
        result["physical_endpoint_checked"] = i in endpoints
        with args.output.open("a") as f:
            f.write(json.dumps(result,sort_keys=True)+"\n")
        if i in front or i%32==31:
            print(i,result["paid_K_B"],result["signed_K_B"],result["K_margin_B"],flush=True)


if __name__=="__main__":
    main()
