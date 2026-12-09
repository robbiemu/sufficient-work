#!/usr/bin/env python3
"""Physical warm-query replay of 3+1 key prefixes and a lossless rank backing."""
import argparse
import heapq
import importlib.util
import json
import math
from pathlib import Path
import sys

import numpy as np

REPO = Path.cwd()
PRIOR_PACKET = REPO / "artifacts/kv-cache-reuse/rolling-pilots/native-buckets"
sys.path.insert(0, str(PRIOR_PACKET))
import replay as wire

from kv_bf16_rank_suffix import RankSuffix, bf16_bin_orders, decode_rank_record
from kv_cert_intervals import box_scores
from live_clock import stat_test

prior, ref = wire.prior, wire.ref
D, PAGE, LINE, ROW, GRID = wire.D, wire.PAGE, wire.LINE, wire.ROW, wire.GRID
END = len(GRID)
ROWS_PER_FINE_LINE = LINE//(D//8)
BASE_B = 2*ROW + PAGE*3*D//8
FINE_B = PAGE*D//8
HEADER_B = 2*ROW


def ceil_line(length):
    return (int(length)+LINE-1)//LINE*LINE


def load_producer(path):
    spec = importlib.util.spec_from_file_location("three_bit_producer", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def midpoints(header, codes):
    lo, hi = prior.decode(np.frombuffer(header,dtype="<u2").reshape(2,D))
    numerator = 2*codes.astype(np.float64)+1
    return np.ldexp(lo*(16-numerator),-4)+np.ldexp(hi*numerator,-4)


def widths(lower, upper):
    first, last = bf16_bin_orders(lower, upper)
    return ((np.frexp((last-first).astype(np.float64))[1].sum(1)+7)//8).astype(np.int64)


class Writer:
    def __init__(self, producer):
        self.producer = producer
        self.base = bytearray()
        self.fine = bytearray()
        self.rank = bytearray()
        self.offsets = [0]
        self.pool = 0
        self.vmax = 0.

    def advance(self, keys, values, stop):
        assert stop % PAGE == 0 and stop > self.pool
        start_pool, start_rank = self.pool, len(self.rank)
        for start in range(self.pool, stop, PAGE):
            page = keys[start:start+PAGE]
            blob = self.producer.encode(page)
            assert len(blob) == BASE_B
            header, data = blob[:HEADER_B], blob[HEADER_B:]
            low, high, codes = self.producer.boxes(header, data)
            half = prior.decode(page) >= midpoints(header, codes)
            self.base.extend(blob)
            self.fine.extend(np.packbits(half, axis=1, bitorder="little").tobytes())
            ranked = RankSuffix.encode(page,low,high)
            assert np.array_equal(np.diff(ranked.offsets),widths(low,high))
            self.rank.extend(ranked.payload.tobytes())
            self.rank.extend(b"\0" * (ceil_line(len(self.rank))-len(self.rank)))
            self.offsets.append(len(self.rank))
            value_cap = prior.norm_bounds(prior.decode(values[start:start+PAGE]))[1].max()
            self.vmax = max(self.vmax, float(value_cap))
        assert len(self.base) == stop//PAGE*BASE_B
        assert len(self.fine) == stop//PAGE*FINE_B
        self.pool = stop
        return dict(pool=stop, new_rows=stop-start_pool,
                    base_write_B=(stop-start_pool)//PAGE*BASE_B,
                    fine_write_B=(stop-start_pool)//PAGE*FINE_B,
                    rank_write_B=len(self.rank)-start_rank,
                    index_and_backing_B=len(self.base)+len(self.fine)+len(self.rank)+
                    ceil_line(len(self.offsets)*8),
                    writer_extra_read_if_unfused_B=(stop-start_pool)*ROW,
                    base_sha256=prior.sha(self.base), fine_sha256=prior.sha(self.fine),
                    rank_sha256=prior.sha(self.rank))


class Reader:
    def __init__(self, writer, q):
        self.writer, self.q = writer, q
        h, m = len(q), writer.pool
        self.lower, self.upper = np.empty((2,h,m))
        self.fine_upper = {}
        self.rank_offsets = {}
        self.rank_lines = set()
        self.header_array = np.asarray(writer.offsets,dtype="<u8").tobytes()
        self.directory = np.frombuffer(self.header_array,dtype="<u8")
        for page in range(m//PAGE):
            low, high, _ = self.base_boxes(page)
            lo, hi = box_scores(q,low,high)
            rows = slice(page*PAGE,(page+1)*PAGE)
            self.lower[:,rows], self.upper[:,rows] = lo[0], hi[1]

    def base_boxes(self, page):
        """Read a page of the already purchased 3-bit stream from retained workspace."""
        offs = page*BASE_B
        header = bytes(self.writer.base[offs:offs+HEADER_B])
        data = bytes(self.writer.base[offs+HEADER_B:offs+BASE_B])
        return self.writer.producer.boxes(header,data)

    def fine_bound(self, row):
        line, within = divmod(row,ROWS_PER_FINE_LINE)
        if line not in self.fine_upper:
            page, first = divmod(line*ROWS_PER_FINE_LINE,PAGE)
            rows = slice(first,first+ROWS_PER_FINE_LINE)
            lo, hi, codes = self.base_boxes(page)
            start = page*BASE_B
            header = bytes(self.writer.base[start:start+HEADER_B])
            mids = midpoints(header,codes[rows])
            blob = bytes(self.writer.fine[line*LINE:(line+1)*LINE])
            high_half = np.unpackbits(np.frombuffer(blob,dtype=np.uint8),bitorder="little")
            high_half = high_half.reshape(ROWS_PER_FINE_LINE,D).astype(bool)
            lo4 = np.where(high_half,prior.down(mids),lo[rows])
            hi4 = np.where(high_half,hi[rows],prior.up(mids))
            precise = box_scores(self.q,lo4,hi4)[1][1]
            base = self.upper[:,line*ROWS_PER_FINE_LINE:(line+1)*ROWS_PER_FINE_LINE]
            self.fine_upper[line] = np.minimum(precise,base)
        return self.fine_upper[line][:,within]

    def keys(self, ids):
        keys = np.empty((len(ids),D),dtype="<u2")
        pages = ids//PAGE
        for page in np.unique(pages):
            where = np.flatnonzero(pages == page)
            local = ids[where]%PAGE
            lo, hi, _ = self.base_boxes(page)
            if page not in self.rank_offsets:
                self.rank_offsets[page] = np.r_[0,np.cumsum(widths(lo,hi))]
                assert self.rank_offsets[page][-1] <= self.directory[page+1]-self.directory[page]
            offsets = self.rank_offsets[page] + int(self.directory[page])
            for j,r in zip(where,local):
                start, end = offsets[r:r+2]
                self.rank_lines.update(range(start//LINE,(end+LINE-1)//LINE) if end > start else ())
                payload = bytes(self.writer.rank[start:end])
                keys[j] = decode_rank_record(np.frombuffer(payload,dtype=np.uint8),lo[r],hi[r])
        return keys


class Keys:
    def __init__(self, reader, tail_words):
        self.reader, self.q = reader, reader.q
        self.m, self.tail = reader.writer.pool, tail_words
        shape = len(self.q), self.m+len(tail_words)
        self.paid = np.zeros(shape[1],dtype=bool)
        self.lo, self.hi, self.nominal = np.full((3,*shape),np.nan)
        self.loaded = {}
        self.best = np.full(shape[0],-np.inf)
        self.fetch(np.arange(self.m,shape[1]))

    def fetch(self, ids):
        todo = ids[~self.paid[ids]]
        if not len(todo):
            return
        sealed = todo < self.m
        words = np.empty((len(todo),D),dtype="<u2")
        words[sealed] = self.reader.keys(todo[sealed])
        words[~sealed] = self.tail[todo[~sealed]-self.m]
        self.loaded.update(zip(todo.tolist(),words))
        decoded = prior.decode(words)
        self.lo[:,todo], self.hi[:,todo] = prior.scores(self.q,decoded)
        self.nominal[:,todo] = self.q @ decoded.T / math.sqrt(D)
        self.best = np.maximum(self.best,self.lo[:,todo].max(1))
        self.paid[todo] = True

    def pivot(self):
        winners = []
        for h in range(len(self.q)):
            lower = self.reader.lower[h].max()
            upper = self.reader.upper[h]
            candidates = np.flatnonzero(upper >= max(lower,self.best[h]))
            for i in candidates[np.argsort(-upper[candidates],kind="stable")]:
                if upper[i] < max(lower,self.best[h]):
                    break
                self.fetch(np.asarray([i]))
            ids = np.flatnonzero(self.paid & (self.hi[h] >= self.best[h]))
            if len(ids) > 1:
                ties = prior.decode(np.asarray([self.loaded[i] for i in ids]))
                raw = np.concatenate([dots[0] for _,dots in prior.exact_dots(self.q[h:h+1],ties)])
                ids = ids[[np.argmax(raw)]]
            assert len(ids) == 1
            winners.append(int(ids[0]))
        proof = np.arange(len(self.q)), winners
        return self.nominal[proof], self.lo[proof], winners


def adaptive(keys, values, seed, shift, shift_lo, vmax):
    h, m = len(keys.q), keys.m
    base = wire.upper_weights(keys.reader.upper,shift_lo)
    clock = ref.ClockForest(ref.dyadic_roots(m),seed)
    active = np.ones(h,dtype=bool)
    levels = np.full(h,END)
    anchor = [None]*h
    marks = np.zeros(m)
    w = np.zeros((h,m))
    first = np.full((h,m),END,dtype=np.uint16)
    heavy = np.zeros((h,m),dtype=bool)
    tail = prior.decode(values[m:])
    tw = np.exp(keys.nominal[:,m:]-shift[:,None])
    known = list(zip(tw.sum(1),tw@tail,tw@np.einsum("ij,ij->i",tail,tail)))
    retained = {}
    out = np.empty((h,D))
    path, todo = [], []
    max_pending, tests = 0, 0

    def schedule(node, fine=False):
        nonlocal max_pending, tests
        start, count = node
        if fine:
            upper = keys.reader.fine_bound(start)
            cap = wire.upper_weights(upper[:,None],shift_lo)[:,0]
        else:
            cap = base[:,start:start+count].max(axis=1)
        mark = -math.expm1(-clock.clock[node])
        search = np.searchsorted(-GRID,-prior.up(cap/mark))
        future = int(search[active].min())
        tests += 1
        if future < END:
            heapq.heappush(todo,(future,start,count,fine,search))
            max_pending = max(max_pending,len(todo))

    for node in wire.subnodes(clock,PAGE):
        schedule(node)
    for j, threshold in enumerate(GRID):
        discovered = []
        while todo and todo[0][0] <= j:
            _,start,count,fine,search = heapq.heappop(todo)
            future = int(search[active].min())
            if future > j:
                if future < END:
                    heapq.heappush(todo,(future,start,count,fine,search))
            elif count > 1:
                for child in clock.children((start,count)):
                    schedule(child)
            elif not fine:
                schedule((start,count),fine=True)
            else:
                discovered.append(start)
        if discovered:
            ids = np.asarray(discovered,dtype=np.int64)
            assert not np.any(marks[ids])
            keys.fetch(ids)
            marks[ids] = [-math.expm1(-clock.clock[i,1]) for i in discovered]
            w[:,ids] = np.exp(keys.nominal[:,ids]-shift[:,None])
            first[:,ids] = np.searchsorted(-GRID,-w[:,ids]/marks[ids])
        for head in np.flatnonzero(active):
            hits = np.flatnonzero(first[head] <= j)
            weights = w[head,hits]
            hot = weights >= threshold
            new = [int(i) for i in hits if i not in retained]
            if new:
                retained.update(zip(new,prior.decode(values[new])))
            v = np.asarray([retained[i] for i in hits]).reshape(-1,D)
            v2 = np.einsum("ij,ij->i",v,v)
            mark_data = np.column_stack((first[head,hits],marks[hits]))
            ok, issued, anchor[head] = stat_test(j,known[head],GRID,vmax,~hot,hot,
                weights,v,v2,anchor[head],mark_data)
            path.append((head,j,hits,hits[hot]))
            if ok:
                active[head] = False
                levels[head] = j
                heavy[head,hits[hot]] = True
                out[head] = issued
        if not active.any():
            break
    assert not active.any(), "This pinned experiment expects a sparse stop in all heads."
    first = np.where(first <= levels[:,None],first,END)
    scratch = dict(score_and_sample_arrays_B=sum(a.nbytes for a in (
        keys.lo,keys.hi,keys.nominal,keys.paid,keys.reader.lower,keys.reader.upper,
        marks,w,base,first,heavy,tail,tw,out)),
        retained_exact_key_payload_B=len(keys.loaded)*ROW,
        retained_exact_V_payload_B=len(retained)*D*8,
        rank_directory_and_locators_B=ceil_line(len(keys.reader.header_array))+
            sum(r.nbytes for r in keys.reader.rank_offsets.values()),
        fine_upper_payload_B=sum(a.nbytes for a in keys.reader.fine_upper.values()),
        clock_payload_B=24*len(clock.clock), peak_frontier_payload_B=64*max_pending)
    work = dict(mark_states=len(clock.clock),envelope_checks=tests,peak_frontier=max_pending,
                scratch=scratch,scratch_full_round_trip_model_B=2*sum(scratch.values()))
    return levels,first,heavy,out,path,marks,len(retained),work


def run_query(writer, q, words, values, row, comparator):
    m,n = row["m"],row["n"]
    words, values = words[:n],values[:n]
    reader = Reader(writer,q)
    keys = Keys(reader,words[m:])
    shift, shift_lo, winners = keys.pivot()
    pivot_rows = keys.paid[:m].copy()
    identity = tuple(row[k] for k in ("model","workload","nominal","layer","group","position"))
    seed = ref.seed_for(identity,0)
    levels,first,heavy,out,path,marks,vcount,work = adaptive(keys,values,seed,shift,shift_lo,writer.vmax)
    checks = comparator["signed_selective"]
    digest = prior.transcript(first,heavy)
    assert digest == checks["transcript"]
    assert levels.tolist() == row["replicas"][0]["stops"]["entry"]["levels"]
    tape = ref.ClockForest(ref.dyadic_roots(m),seed).complete(m)
    assert np.array_equal(marks[marks > 0],tape[marks > 0])
    assert prior.sha(tape.astype("<f8").tobytes()) == row["replicas"][0]["shared_mark_sha256"]
    dense = q @ prior.decode(words).T / math.sqrt(D)
    assert np.array_equal(shift,dense.max(1))
    weights = np.exp(dense-shift[:,None])
    events = np.searchsorted(-GRID,-weights[:,:m]/tape)
    for head, j, hits, hot in path:
        assert np.array_equal(hits,np.flatnonzero(events[head] <= j))
        assert np.array_equal(hot,np.flatnonzero((events[head] <= j)&(weights[head,:m] >= GRID[j])))
    assert all(np.array_equal(x,words[i]) for i,x in keys.loaded.items())
    v = prior.decode(values)
    mass = weights.sum(axis=1)
    ref_out = (weights @ v)/mass[:,None]
    rms = np.sqrt(weights @ np.einsum("ij,ij->i",v,v)/mass)
    errors = np.linalg.norm(out-ref_out,axis=1)/rms
    rank_B = len(reader.rank_lines)*LINE
    directory_B = ceil_line(len(reader.header_array))
    base_B = len(writer.base)
    fine_B = len(reader.fine_upper)*LINE
    query_K_B = base_B+fine_B+rank_B+directory_B+ROW*(n-m)
    return dict(offset=row["offset"],position=row["position"],pool=m,tail=n-m,stops=levels.tolist(),
        base_B=base_B,fine_B=fine_B,rank_B=rank_B,directory_B=directory_B,paid_K_B=query_K_B,
        signed_K_B=checks["total_K_B"],K_margin_B=checks["total_K_B"]-query_K_B,
        funded_pivot_rows=int(pivot_rows.sum()),funded_pivot_winners=winners,
        rank_pool_rows=int(keys.paid[:m].sum()),sample_proposals=int((marks>0).sum()),
        sampled_rows=vcount,common_V_B=(vcount+n-m)*ROW,common_norm_read_B=LINE,
        event_checks=len(path),dense_audit_RMS=errors.tolist(),work=work,transcript=digest,
        rank_row_mask_sha256=prior.sha(np.packbits(keys.paid[:m],bitorder="little").tobytes()),
        fine_line_ids_sha256=prior.sha(np.asarray(sorted(reader.fine_upper),dtype="<u4").tobytes()),
        rank_line_ids_sha256=prior.sha(np.asarray(sorted(reader.rank_lines),dtype="<u4").tobytes()))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("producer",type=Path)
    p.add_argument("archive",type=Path)
    p.add_argument("output",type=Path)
    args = p.parse_args()
    assert prior.digest(args.archive) == prior.TEST_SHA
    rows_path = REPO/prior.INDEX/"rows/smollm3/pg19-65536/layer_17.json.gz"
    rows = prior.read_json_gz(rows_path)["rows"]
    comparator = json.loads((PRIOR_PACKET/"receipt.json").read_bytes())["queries"]
    with np.load(args.archive,allow_pickle=False) as z:
        positions = z["query_positions"]
        q = prior.decode(z["q"][[0,-1],:4])
        k,v = z["k"][:,0].copy(),z["v"][:,0].copy()
    assert [r["position"] for r in rows] == positions[[0,-1]].tolist()
    pools = np.unique((positions+1-64)//PAGE*PAGE).tolist()
    assert len(pools) == 4
    writer = Writer(load_producer(args.producer))
    seal,queries = [],[]
    for i,end in enumerate(pools):
        seal.append(writer.advance(k,v,end))
        if i in (0,3):
            t = int(i==3)
            result = run_query(writer,q[t],k,v,rows[t],comparator[t])
            print("offset",result["offset"],"K bytes",result["paid_K_B"],"signed",result["signed_K_B"],
                  "fine",result["fine_B"],"rank",result["rank_B"],flush=True)
            queries.append(result)
    prior.save_json(args.output,dict(
        raw_sha256=prior.TEST_SHA,source_sha256=prior.digest(Path(__file__)),
        producer_sha256=prior.digest(args.producer),tape_receipt_sha256=prior.digest(rows_path),
        writer=seal,queries=queries))


if __name__ == "__main__":
    main()
