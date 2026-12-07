#!/usr/bin/env python3
"""Couple an actual lazy clock traversal to dense first-entry stopping."""
import argparse
import hashlib
import heapq
import json
import math
import struct
from pathlib import Path

import numpy as np

from kv_cert_intervals import down, scores, up
from lazy_transport import bounds, exact_old, geometry, roots
from replay_join import key_order, sha, write_gzip
from replay_leaf_width import read_operands, stats
from replay_li_levels import decode
from replay_stop import EPS, GRID, bennett_test, level_spend


class ClockForest:
    """The minimum of a node's iid exponential clocks can be sampled once."""
    def __init__(self, partition, seed):
        self.seed = np.random.SeedSequence(seed).generate_state(4, dtype=np.uint32).astype("<u4").tobytes()
        self.clock = {node: self.exponential(node, 0)/node[1] for node in partition}
        self.partition = partition

    def uniform(self, node, tag):
        # Address each pseudo-random choice by node and role, so different
        # traversal orders expose the same completed field in this replay.
        msg = struct.pack("<QQB", node[0], node[1], tag)
        value = int.from_bytes(hashlib.blake2b(msg, key=self.seed, digest_size=8).digest(), "little")
        return ((value >> 12) + .5) * 2.**-52

    def exponential(self, node, tag):
        return -math.log1p(-self.uniform(node, tag))

    def children(self, node):
        start, width = node
        half = width//2
        x, y = (start, half), (start + half, half)
        if x not in self.clock:
            t = self.clock[node]
            first, rest = (x,y) if self.uniform(node, 1) < .5 else (y,x)
            self.clock[first] = t
            self.clock[rest] = t + self.exponential(node, 2)/half
        return x, y

    def complete(self, pool):
        marks = np.empty(pool)
        pending = self.partition.copy()
        while pending:
            node = pending.pop()
            start, width = node
            if width == 1:
                marks[start] = -math.expm1(-self.clock[node])
            else:
                pending.extend(self.children(node))
        return marks


def first_levels(weights, marks, logtaus):
    threshold = np.log(weights) - np.log(marks)[None, :]
    return np.stack([np.searchsorted(-lts, -h) for lts, h in zip(logtaus, threshold)])


def stat_test(j, ticks, tau, vmax, light, heavy, weights, v, v2, anchor, prev_entry):
    """Run the existing Bennett test on the exact visible events of one head."""
    wh, vh = weights[heavy], v[heavy]
    d, num, sq = ticks[0] + wh.sum(), ticks[1] + wh @ vh, ticks[2] + wh @ v2[heavy]
    if d <= 0:
        return False, None, anchor
    center = num / d
    sl, sl2 = v[light].sum(0), v2[light].sum()
    lower = tau[prev_entry[light, 0].astype(np.int64)] * prev_entry[light, 1]
    k = int(light.sum())
    est = (num + tau[j] * sl) / (d + tau[j] * k)
    if anchor is None and d/tau[j] >= 1/EPS:
        anchor = j
    ans = bennett_test(d, center, est, sq, sl, sl2, lower.sum(), lower @ v[light], lower @ v2[light], k,
                      tau[j], vmax, level_spend(anchor,j))
    return ans, est, anchor


def evidence(q, k, v, m, vmax, layers, bounds_by_level, seed, multiplier):
    pool = m
    tail = q @ k[m:].T / math.sqrt(q.shape[-1])
    roots_at_level = roots(layers)
    nodes = [(i * b.width, b.width) for b, row in zip(layers, roots_at_level.values()) for i in np.flatnonzero(row)]
    # Pick a common log-weight shift and threshold ladder from the paid
    # window. Subtract the shift in log space when testing loose node caps.
    # A root cap is allowed to exceed this shift by hundreds of log units.
    shift = tail.max(1)
    wtail = np.exp(tail - shift[:,None])
    start = wtail.sum(1) * multiplier
    taus = start[:,None] * GRID
    if not np.all(np.isfinite(taus)) or np.any(taus <= 0):
        raise ArithmeticError("underflow or nonfinite threshold in constrained pilot")
    logs = np.log(taus)
    dims = {b.width: i for i,b in enumerate(layers)}
    floor_width = layers[0].width
    v2 = np.einsum("ij,ij->i",v,v)
    known = list(zip(wtail.sum(1), wtail @ v[m:], wtail @ v2[m:]))
    reached = set()
    state = ClockForest(nodes, seed)
    heap = []
    active = np.ones(len(q), dtype=bool)
    levels = np.full(len(q),-1,dtype=int)
    anchor = [None] * len(q)
    cap_events = 0
    stale = 0
    peak_heap = 0
    exact = np.zeros(m, dtype=bool)
    vals_seen = np.zeros(m,dtype=bool)
    row_w = np.zeros((len(q),m))
    row_u = np.zeros(m)
    events = np.full((len(q),m),len(GRID),dtype=np.int64)
    trace, survival = [], []

    def queue(node, cap):
        nonlocal cap_events, peak_heap
        idx, width = node
        if width >= floor_width:
            reached.add(node)
            cap = bounds_by_level[dims[width]][:,idx//width]
        mark = -math.expm1(-state.clock[node])
        # A padded FP64 compare is audited against all completed row marks.
        upper = up(cap - shift) - math.log(mark)
        upper = up(upper + 2. ** -39)
        stage = np.array([np.searchsorted(-row, -z) for row,z in zip(logs, upper)])
        cap_events += 1
        soon = int(stage[active].min())
        if soon < len(GRID):
            heapq.heappush(heap,(soon,idx,width,stage,cap))
            peak_heap = max(peak_heap, len(heap))

    for node in nodes:
        queue(node,None)
    for j in range(len(GRID)):
        opened = []
        while heap and heap[0][0] <= j:
            _, idx, width, check, cap = heapq.heappop(heap)
            node = idx,width
            if not np.any(check[active] <= j):
                future = int(check[active].min())
                if future < len(GRID):
                    heapq.heappush(heap,(future,idx,width,check,cap))
                stale += 1
            elif width > 1:
                for child in state.children(node):
                    queue(child,cap)
            else:
                opened.append(idx)
        if opened:
            exact[opened] = True
            row_u[opened] = [-math.expm1(-state.clock[row,1]) for row in opened]
            row_w[:,opened] = np.exp(q @ k[opened].T / math.sqrt(q.shape[-1]) - shift[:,None])
            if not np.isfinite(row_w[:, opened]).all():
                raise ArithmeticError("window-based scale exceeds binary64 range on opened rows")
            with np.errstate(divide="ignore"):
                events[:,opened] = first_levels(row_w[:,opened], row_u[opened], logs)
        record = []
        for h in np.flatnonzero(active):
            hit = exact & (events[h] <= j)
            heavy = np.zeros(m,dtype=bool)
            heavy[hit] = row_w[h,hit] >= taus[h,j]
            vals_seen |= hit
            light = hit & ~heavy
            data = np.column_stack((events[h],row_u))
            accepted, _, anchor[h] = stat_test(j,known[h],taus[h],vmax,light,heavy,row_w[h],v[:m],v2[:m],
                                               anchor[h],data)
            record.append((h,np.flatnonzero(hit).tolist(), np.flatnonzero(heavy).tolist()))
            if accepted:
                levels[h] = j
                active[h] = False
        trace.append(record)
        survival.append(int(active.sum()))
        if not active.any():
            break
    count_states, key_rows = len(state.clock), int(exact.sum())
    # Complete only after fixing the transcript and every cost counter.
    dense_u = state.complete(pool)
    true_w = np.exp(q @ k.T / math.sqrt(q.shape[-1]) - shift[:,None])
    with np.errstate(divide="ignore"):
        true_entry = first_levels(true_w[:,:m], dense_u, logs)
    for j, rec in enumerate(trace):
        for h, hit, heavy in rec:
            mask = true_entry[h] <= j
            assert np.flatnonzero(mask).tolist() == hit, (h,j,hit)
            assert np.flatnonzero(mask & (true_w[h,:m] >= taus[h,j])).tolist() == heavy
    fallback = bool(active.any())
    read_rows = m if fallback else key_rows
    sample_rows = m if fallback else int(vals_seen.sum())
    ptiles = m//128 if fallback else int(exact.reshape(-1,128).any(1).sum())
    return dict(levels=levels.tolist(), fallback=fallback, marked_only_after_completing=pool,
                paid_exact_keys=read_rows, paid_exact_values=sample_rows, distinct_clock_states=count_states,
                mark_sha=hashlib.sha256(dense_u.astype("<f8").tobytes()).hexdigest(),
                cap_tests=cap_events, stale_queue_events=stale, peak_heap_items=peak_heap, headers=len(reached),
                physical_key_tiles=ptiles, tail_rows=len(k)-m,
                startup_scale_over_true_mass=(start/true_w.sum(1)).tolist(), completed_event_checks=sum(map(len,trace)),
                frozen_active_counts=survival,
                key_aligned=256*(read_rows + len(k)-m) + 384*len(reached))


def run(args):
    pin=json.loads(args.manifest.read_bytes())
    rows=[]
    for pid, prompt in enumerate(pin["prompts"]):
        if args.prompt and prompt["id"] not in args.prompt:
            continue
        for name, digest in prompt["layer_file_sha256"].items():
            layer=int(Path(name).stem.split("_")[-1])
            if args.layer is not None and layer not in args.layer:
                continue
            qq,kk,vv=read_operands(args.captures,prompt,name,digest)
            for group in (0,1):
                keys, vals = decode(kk[:,group]), decode(vv[:,group])
                queries=decode(qq[:,group*6:group*6+6])
                for offset in args.offset:
                    pos=prompt["query_positions"][offset]
                    n=pos+1
                    pool=(n-64)//128*128
                    order=key_order(keys[:pool]) if args.spatial else np.arange(pool)
                    indexes=geometry(keys[:pool],order,args.width)
                    full=np.r_[order,np.arange(pool,n)]
                    q=queries[offset]
                    anchor={}
                    if offset>0:
                        old=offset-1
                        anchor["lag1"]=(queries[old],exact_old(queries[old],keys[:pool],
                                                              prompt["query_positions"][old]+1)[:,order])
                    caps=bounds(q,indexes,scores(q,keys[order])[1],anchor,False)
                    vmax=float(np.linalg.norm(vals[:pool],axis=1).max())
                    spec=dict(prompt=prompt["id"],workload=prompt["workload"],layer=layer,group=group,
                              position=pos,n=n,pool=pool,arms={})
                    for name in args.arm:
                        if name not in caps:
                            continue
                        spec["arms"][name]=evidence(q,keys[full],vals[full],pool,vmax,indexes,caps[name],
                                                   [41,pid,layer,group,pos],args.scale*n/(n-pool))
                    assert len({a["mark_sha"] for a in spec["arms"].values()}) <= 1
                    assert len({tuple(a["levels"]) for a in spec["arms"].values()}) <= 1
                    rows.append(spec)
                    print(prompt["id"],layer,group,offset,[(k,v["fallback"],v["paid_exact_keys"]) for k,v in spec["arms"].items()],flush=True)
    return rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for field in ("captures","manifest","output"):
        p.add_argument(field,type=Path)
    p.add_argument("--prompt",nargs="+")
    p.add_argument("--layer",nargs="+",type=int)
    p.add_argument("--offset",nargs="+",type=int,default=[0,63])
    p.add_argument("--spatial",action="store_true")
    p.add_argument("--width",type=int,default=32)
    p.add_argument("--scale",type=float,default=1.)
    p.add_argument("--arm",nargs="+",default=["lag1","static_ball","exact_max"])
    args=p.parse_args()
    rows=run(args)
    write_gzip(args.output,dict(source_sha256=sha(Path(__file__)),manifest_sha256=sha(args.manifest),
                                options=dict(scale=args.scale,width=args.width,spatial=args.spatial),rows=rows))


if __name__ == "__main__":
    main()
