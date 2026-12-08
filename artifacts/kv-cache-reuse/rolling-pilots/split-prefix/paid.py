#!/usr/bin/env python3
"""Paid split 2+1+1 replay on the pinned development stops."""
from collections import defaultdict
import heapq
import inspect
import json
from pathlib import Path
from textwrap import dedent
import types

import numpy as np

import screen

old, terminal, P, OUT, CAPTURES = screen.old, screen.terminal, screen.P, screen.OUT, screen.CAPTURES
prior, wire = old.prior, old.wire
PAGE, D, ROW, LINE, BAND = screen.PAGE, screen.D, screen.ROW, screen.LINE, screen.BAND
HEADER_B = old.HEADER_B
BASE_ROW_B = 2*D//8
BASE_PAGE_B = HEADER_B + PAGE*BASE_ROW_B
THIRD_ROW_B = D//8
OLD_SOURCE_SHA = "d322db68eb111869dfc0369eb09d0c612ee8a5a41615834f31664e32484f991e"


def unpack(blob, depth):
    raw = np.frombuffer(blob, dtype=np.uint8).reshape(-1, D*depth//8)
    bits = np.unpackbits(raw, axis=1, bitorder="little").reshape(-1, D, depth)
    return (bits << np.arange(depth,dtype=np.uint8)).sum(axis=2, dtype=np.uint8)


def pack(codes, depth):
    tiles = ((codes[:, :, None] >> np.arange(depth,dtype=np.uint8)) & 1).reshape(-1,D*depth)
    return np.packbits(tiles,axis=1,bitorder="little").tobytes()


def paid_patch(function, replacements, scope=None):
    # The experiment adds one addressable bound to the reviewed heap
    # schedule and leaves the stop, tape and dense assertions shared.
    assert prior.digest(Path(old.__file__)) == OLD_SOURCE_SHA
    code = dedent(inspect.getsource(function))
    for before, after in replacements:
        assert code.count(before) == 1, before
        code = code.replace(before, after)
    env = {**function.__globals__, **(scope or {})}
    exec(compile(code, f"{function.__code__.co_filename}[paid-2+1+1]", "exec"), env)
    return env[function.__name__]


paid_adaptive = paid_patch(old.adaptive, [
    ("def schedule(node, fine=False):", "def schedule(node, depth=2):"),
    ("if fine:\n            upper = keys.reader.fine_bound(start)",
     "if depth > 2:\n            upper = keys.reader.depth_bound(start, depth)"),
    ("if future < END:\n            heapq.heappush(todo,(future,start,count,fine,search))",
     "if future < END:\n            heapq.heappush(todo,(future,start,count,depth,search))"),
    ("_,start,count,fine,search = heapq.heappop(todo)", "_,start,count,depth,search = heapq.heappop(todo)"),
    ("heapq.heappush(todo,(future,start,count,fine,search))", "heapq.heappush(todo,(future,start,count,depth,search))"),
    ("elif not fine:\n                schedule((start,count),fine=True)",
     "elif depth < 4:\n                schedule((start,count),depth+1)"),
])

fund_pivot = paid_patch(old.Keys.pivot, [
    ("""        lower = self.reader.lower[h].max()
        upper = self.reader.upper[h]
        candidates = np.flatnonzero(upper >= max(lower,self.best[h]))
        for i in candidates[np.argsort(-upper[candidates],kind="stable")]:
            if upper[i] < max(lower,self.best[h]):
                break
            self.fetch(np.asarray([i]))""",
     """        for i in self.pivot_candidates(h):
            self.fetch(np.asarray([i]))"""),
])


class SplitWriter:
    def __init__(self, producer):
        self.producer = producer
        self.base = bytearray()
        self.plane3 = bytearray()
        self.fine = bytearray()
        self.rank = bytearray()
        self.locators = bytearray()
        self.offsets = [0]
        self.pool = 0
        self.vmax = 0.

    def advance(self, keys, values, stop):
        """Split the previous producer's unchanged code and rank records."""
        chunk = old.Writer(self.producer)
        m0 = self.pool
        result = chunk.advance(keys[m0:stop], values[m0:stop], stop-m0)
        for at in range(0,len(chunk.base),old.BASE_B):
            header = bytes(chunk.base[at:at+HEADER_B])
            packed_three = bytes(chunk.base[at+HEADER_B:at+old.BASE_B])
            lo, hi, codes = self.producer.boxes(header, packed_three)
            upper, bit = codes >> 1, codes & 1
            raw_upper, raw_bit = pack(upper, 2), pack(bit, 1)
            reassembled = (unpack(raw_upper,2) << 1) | unpack(raw_bit,1)
            assert pack(reassembled, 3) == packed_three
            self.base.extend(header+raw_upper)
            self.plane3.extend(raw_bit)
            page_offsets = np.r_[0, np.cumsum(old.widths(lo, hi))]
            assert page_offsets[-1] <= PAGE*ROW and page_offsets[-1] < 2**16
            self.locators.extend(page_offsets[:-1:BAND].astype("<u2").tobytes())
        new_rank_start = len(self.rank)
        self.offsets.extend(new_rank_start+x for x in chunk.offsets[1:])
        self.rank.extend(chunk.rank)
        self.fine.extend(chunk.fine)
        self.vmax = max(self.vmax,chunk.vmax)
        self.pool = stop
        assert len(self.base) == stop//PAGE*BASE_PAGE_B
        assert len(self.plane3) == len(self.fine) == stop*THIRD_ROW_B
        assert len(self.locators) == stop//BAND*2
        resident = (
            len(self.base) + len(self.plane3) + len(self.fine) + len(self.rank)
            + old.ceil_line(len(self.offsets)*8) + old.ceil_line(len(self.locators))
        )
        assert resident - old.ceil_line(len(self.locators)) == (
            len(self.base) + len(self.plane3) + len(self.fine) + self.offsets[-1]
            + old.ceil_line(len(self.offsets)*8)
        )
        assert len(self.base)+len(self.plane3) == stop//PAGE*old.BASE_B
        return dict(pool=stop, index_and_backing_B=resident,
                    new_data_without_directories_B=result["base_write_B"]+
                        result["fine_write_B"]+result["rank_write_B"],
                    added_directory_B=old.ceil_line(len(self.locators)),
                    rank_stream_sha256=prior.sha(self.rank),
                    original_fourth_plane_sha256=prior.sha(self.fine))


class SplitReader(old.Reader):
    def __init__(self, writer, q):
        super().__init__(writer,q)
        self.third_lines = {}
        self.third_upper = {}
        self.locator_lines = {}
        self.pivot_bytes = None

    def coarse_blob(self, page, first=0, count=PAGE):
        start = page*BASE_PAGE_B
        header = bytes(self.writer.base[start:start+HEADER_B])
        data0 = start+HEADER_B+first*BASE_ROW_B
        data = bytes(self.writer.base[data0:data0+count*BASE_ROW_B])
        return header, unpack(data,2)

    def base_boxes(self, page):
        header, codes = self.coarse_blob(page)
        lo,hi = screen.low_high(self.writer.producer,header,codes,2)
        return lo,hi,codes

    def third_boxes(self, line):
        page, first = divmod(line*BAND,PAGE)
        header, codes = self.coarse_blob(page,first,BAND)
        if line not in self.third_lines:
            raw = bytes(self.writer.plane3[line*LINE:(line+1)*LINE])
            assert len(raw) == LINE
            self.third_lines[line] = raw
        codes = (codes << 1) | unpack(self.third_lines[line],1)
        lo,hi = screen.low_high(self.writer.producer,header,codes,3)
        return lo,hi,codes,header

    def depth_bound(self, row, depth):
        line, within = divmod(row,BAND)
        place = slice(line*BAND,(line+1)*BAND)
        if line not in self.third_upper:
            lo,hi,_,_ = self.third_boxes(line)
            enclosure = old.box_scores(self.q,lo,hi)[1][1]
            self.third_upper[line] = np.minimum(enclosure,self.upper[:,place])
        if depth == 3:
            return self.third_upper[line][:,within]
        if line not in self.fine_upper:
            lo,hi,codes,header = self.third_boxes(line)
            mids = old.midpoints(header,codes)
            blob = bytes(self.writer.fine[line*LINE:(line+1)*LINE])
            assert len(blob) == LINE
            bits = unpack(blob,1).astype(bool)
            lo4 = np.where(bits,prior.down(mids),lo)
            hi4 = np.where(bits,hi,prior.up(mids))
            enclosure = old.box_scores(self.q,lo4,hi4)[1][1]
            self.fine_upper[line] = np.minimum(enclosure,self.third_upper[line])
        return self.fine_upper[line][:,within]

    def rank_checkpoint(self, third_line):
        line, byte = divmod(third_line*2,LINE)
        if line not in self.locator_lines:
            data = bytes(self.writer.locators[line*LINE:(line+1)*LINE])
            self.locator_lines[line] = data.ljust(LINE,b"\0")
        return int.from_bytes(self.locator_lines[line][byte:byte+2],"little")

    def keys(self, ids):
        keys = np.empty((len(ids), D), dtype="<u2")
        groups = defaultdict(list)
        for dst,i in enumerate(ids):
            group,local = divmod(int(i),BAND)
            groups[group].append((dst,local))
        for line,writes in groups.items():
            page = line*BAND//PAGE
            lo,hi,_,_ = self.third_boxes(line)
            if line not in self.rank_offsets:
                base = int(self.directory[page])+self.rank_checkpoint(line)
                offsets = base + np.r_[0,np.cumsum(old.widths(lo,hi))]
                assert self.directory[page] <= offsets[0] <= offsets[-1] <= self.directory[page+1]
                self.rank_offsets[line] = offsets
            offsets = self.rank_offsets[line]
            for dst,row in writes:
                start,end = offsets[row:row+2]
                if start < end:
                    self.rank_lines.update(range(start//LINE,(end+LINE-1)//LINE))
                payload = np.frombuffer(bytes(self.writer.rank[start:end]),dtype=np.uint8)
                keys[dst] = old.decode_rank_record(payload,lo[row],hi[row])
        return keys


class SplitKeys(old.Keys):
    def pivot_candidates(self, h):
        # Best-first with the third-plane bound inserted in the same
        # descending-upper order as the original. Coarse ties refine first.
        lower = self.reader.lower[h].max()
        upper = self.reader.upper[h]
        ids = np.flatnonzero(upper >= max(lower,self.best[h]))
        frontier = [(-upper[i],2,i) for i in ids]
        heapq.heapify(frontier)
        while frontier:
            neg,depth,i = heapq.heappop(frontier)
            if -neg < max(lower,self.best[h]):
                break
            if depth == 2:
                refined = self.reader.depth_bound(i,3)[h]
                if refined >= max(lower,self.best[h]):
                    heapq.heappush(frontier,(-refined,3,i))
            else:
                yield i

    def pivot(self):
        result = fund_pivot(self)
        self.reader.pivot_bytes = dict(
            exact_rows=int(self.paid[:self.m].sum()),
            third_B=len(self.reader.third_lines)*LINE,
            locator_B=len(self.reader.locator_lines)*LINE,
            rank_B=len(self.reader.rank_lines)*LINE)
        return result


def run_query(writer,q,keys,values,row,comparator):
    capture = {}
    def new_reader(w,queries):
        capture["reader"] = SplitReader(w,queries)
        return capture["reader"]
    patched = types.FunctionType(old.run_query.__code__, {
        **old.run_query.__globals__,
        "Reader":new_reader,
        "Keys":SplitKeys,
        "adaptive":paid_adaptive,
    })
    result = patched(writer,q,keys,values,row,comparator)
    reader = capture["reader"]
    added = {
        "third_B":len(reader.third_lines)*LINE,
        "checkpoint_directory_B":len(reader.locator_lines)*LINE,
    }
    result.update(added,pivot_bytes=reader.pivot_bytes,
                  third_line_ids_sha256=terminal.lines_hash(sorted(reader.third_lines)),
                  checkpoint_line_ids_sha256=terminal.lines_hash(sorted(reader.locator_lines)))
    result["paid_K_B"] += sum(added.values())
    result["K_margin_B"] = result["signed_K_B"]-result["paid_K_B"]
    scratch = result["work"]["scratch"]
    scratch.update(retained_third_plane_B=added["third_B"],
                   third_upper_payload_B=sum(x.nbytes for x in reader.third_upper.values()),
                   retained_checkpoint_payload_B=added["checkpoint_directory_B"])
    result["work"]["scratch_full_round_trip_model_B"] = 2*sum(scratch.values())
    return result


def main():
    archive = CAPTURES/"smollm3"/"pg19-65536"/"layer_17.npz"
    assert prior.digest(archive) == prior.TEST_SHA
    rows_path = Path.cwd()/prior.INDEX/"rows/smollm3/pg19-65536/layer_17.json.gz"
    rows = prior.read_json_gz(rows_path)["rows"]
    comparator = json.loads((old.PRIOR_PACKET/"receipt.json").read_bytes())["queries"]
    data = json.loads((OUT/"smollm3-pg19-65536-L17-G0.json").read_text())
    addresses = {r["offset"]:r for r in data["rows"]}
    original = json.loads((screen.SOURCES/"progressive-rows.json").read_text())
    old_results = {r["offset"]:r for r in original["queries"]}
    with np.load(archive,allow_pickle=False) as z:
        pos = z["query_positions"]
        q = prior.decode(z["q"][[0,-1],:4])
        k,v = z["k"][:,0].copy(),z["v"][:,0].copy()
    assert pos[[0,-1]].tolist() == [r["position"] for r in rows]
    pools = np.unique((pos+1-64)//PAGE*PAGE).tolist()
    writer = SplitWriter(old.load_producer(P))
    publication = []
    replays = []
    for m in pools:
        result = writer.advance(k,v,m)
        expect = next(r for r in original["writer"] if r["pool"] == m)
        assert result["rank_stream_sha256"] == expect["rank_sha256"]
        assert result["original_fourth_plane_sha256"] == expect["fine_sha256"]
        assert result["index_and_backing_B"] == expect["index_and_backing_B"] + result["added_directory_B"]
        publication.append(result)
        for z,r,c in zip(q,rows,comparator):
            if r["m"] != m:
                continue
            replay = run_query(writer,z,k,v,r,c)
            offset = replay["offset"]
            before = old_results[offset]
            for field in ("stops","transcript","funded_pivot_rows","funded_pivot_winners","rank_pool_rows",
                          "sample_proposals","sampled_rows","fine_line_ids_sha256","rank_line_ids_sha256",
                          "rank_row_mask_sha256","event_checks","dense_audit_RMS"):
                assert replay[field] == before[field], (offset,field,replay[field],before[field])
            ref = addresses[offset]["variants"]["base2-checkpoint8"]
            for field, source in (
                ("rank_B","rank_B"),("base_B","base_B"),("fine_B","fourth_B"),
                ("checkpoint_directory_B","row_directory_B")):
                assert replay[field] == ref[source], (offset,field,replay[field],ref[source])
            assert replay["checkpoint_line_ids_sha256"] == ref["row_directory_line_sha256"]
            replay["terminal_optimistic_K_B"] = ref["paid_K_B"]
            replay["pivot_warm_over_terminal_B"] = replay["paid_K_B"]-ref["paid_K_B"]
            assert replay["pivot_warm_over_terminal_B"] == replay["third_B"]-ref["addressed_plane_B"]["3"]
            assert replay["pivot_warm_over_terminal_B"] >= 0
            replays.append(replay)
            print(offset, replay["paid_K_B"], replay["K_margin_B"], replay["third_B"],
                  replay["checkpoint_directory_B"], replay["pivot_bytes"],
                  replay["pivot_warm_over_terminal_B"], flush=True)
    assert len(replays) == 2
    (OUT/"paid.json").write_text(json.dumps(dict(
        scope="two pinned sparse development endpoints", raw_sha256=prior.TEST_SHA,
        source_sha256=prior.digest(Path(__file__)), old_reader_sha256=OLD_SOURCE_SHA,
        screen_sha256=prior.digest(Path(screen.__file__)), publication=publication,
        replays=replays),indent=2,sort_keys=True)+"\n")


if __name__ == "__main__":
    main()
