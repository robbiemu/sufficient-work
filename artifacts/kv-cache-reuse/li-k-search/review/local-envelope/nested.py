"""Append from the archived words, then run two cold readers on detached byte ports."""
import argparse
import copy
from fractions import Fraction
from heapq import heapify, heappop, heappush
from itertools import combinations
import json
import struct
import zlib
from pathlib import Path

import numpy as np

from common import (BLOCK, DIM, LINE, ROW, SUBJECT, T, Port, Source, Tickets, decode, digest, dumps,
                    grid, ids_hash, integer_dot, pack, pad, read_layer, tape, unpack)
from probability import POW_SCALE, ValueObserver, group4, in_published, occupancy, weight_bounds

PLANE = 4096
GEOMETRY = 512
PACKET = GEOMETRY + 2 * PLANE


def codec(raw):
    z = zlib.compressobj(9)
    data = b"".join(z.compress(raw[i:i+65536]) for i in range(0, len(raw), 65536)) + z.flush()
    header = pad(struct.pack("<4sQQ", b"ZLB9", len(raw), len(data)))
    actual = header + pad(data)
    tag, plain, coded = struct.unpack_from("<4sQQ", actual)
    restored = zlib.decompress(actual[LINE:LINE+coded])
    assert tag == b"ZLB9" and len(restored) == plain and restored == raw
    return {"wire_sha256": digest(raw), "raw_aligned_B": len(pad(raw)), "deflate_payload_B": len(data),
            "compressed_with_header_aligned_B": len(actual), "smaller_sequential_B": min(len(pad(raw)), len(actual))}


def seal(words):
    e = grid(words)
    values = decode(words, e)
    low, high = values.min(axis=0), values.max(axis=0)
    columns = np.arange(DIM)
    end = np.stack([words[values.argmin(axis=0), columns], words[values.argmax(axis=0), columns]])
    span = high - low
    code = np.zeros(values.shape, dtype=np.uint8)
    for j in np.flatnonzero(span):
        # Count the 15 interior demarcations actually reached; the right endpoint is clipped.
        edges = np.arange(1, 16, dtype=np.int64) * span[j]
        code[:, j] = np.searchsorted(edges, 16 * (values[:, j] - low[j]), side="right")
    assert np.all(16 * (values - low) >= code.astype(np.int64) * span)
    assert np.all(16 * (values - low) <= (code.astype(np.int64) + 1) * span)
    return end.astype("<u2").tobytes(), pack(code // 4, 2), pack(code % 4, 2), pack(code, 4), e


class Online:
    def __init__(self):
        self.incoming = bytearray()
        self.seals = []
        self.positions = []
        self.e = None
        self.n = 0
        self.headers = [pad(struct.pack("<4sIh", b"LP01", 0, 0))]
        self.seal_reads = set()

    def append(self, word_row):
        assert len(word_row) == ROW
        self.n += 1
        self.incoming.extend(word_row)
        blocks_due = max(0, (self.n - 64) // BLOCK)
        if blocks_due == len(self.seals):
            return
        assert blocks_due == 1 + len(self.seals)
        i = len(self.seals) * BLOCK
        physical = range(i * ROW // LINE, (i + BLOCK) * ROW // LINE)
        assert not self.seal_reads.intersection(physical)
        self.seal_reads.update(physical)
        raw = self.incoming[i*ROW:(i+BLOCK)*ROW]
        packet = seal(np.frombuffer(raw, "<u2").reshape(BLOCK, DIM))
        self.seals.append(packet)
        self.positions.append(self.n)
        e = packet[-1]
        self.e = min(e, self.e) if self.e is not None else e
        self.headers.append(pad(struct.pack("<4sIh", b"LP01", blocks_due*BLOCK, self.e)))

    def wire(self):
        return self.headers[-1] + b"".join(b"".join(p[:3]) for p in self.seals)

    def check(self, old):
        wire = self.wire()
        plane = b"".join(p[1]+p[2] for p in self.seals)
        nibble = b"".join(p[3] for p in self.seals)
        assert len(wire) == old["resident_index_B"] and self.n == old["native_appends"]
        assert len(self.seals) == old["seal_events"]
        assert len(self.seal_reads)*LINE == old["source_key_refetch_B"]
        assert len(self.headers)*LINE == old["header_writes_including_initial_B"]
        assert len(self.seals)*LINE == old["prior_header_read_B"]
        assert len(wire)-LINE == old["immutable_packet_writes_B"]
        assert codec(wire) == old["whole_index_sequential"]
        assert codec(plane) == old["4bit_planes_only"] and codec(nibble) == old["4bit_nibbles_only"]
        return digest(wire)


def copied_port(port):
    if hasattr(port, "fork"):
        return port.fork()
    other = copy.copy(port)
    other.lines = set(port.lines)
    return other


class Read:
    def __init__(self, wire, source, q, eager):
        self.s, self.index, self.q = source, Port(wire) if isinstance(wire, bytes) else wire, q
        magic, self.pool, e = struct.unpack_from("<4sIh", self.index.read(0, LINE))
        assert magic == b"LP01" and self.pool % BLOCK == 0
        self.e = min(grid(source.tail(self.pool)), e)
        self.dots = {i: integer_dot(decode(w[None], self.e), q)[0] for i,w in self.s.seen.items()}
        self.blocks = self.pool // BLOCK
        self.paid, self.fields = set(), []
        self.upper = np.empty((self.pool, len(q)), dtype=np.int64)
        for b in range(self.blocks):
            off = LINE + b * PACKET
            end = decode(np.frombuffer(self.index.read(off, GEOMETRY), "<u2").reshape(2,DIM), self.e)
            high = self.index.read(off + GEOMETRY, PLANE)
            self.fields.append((end, high))
            rows = slice(b*BLOCK, (b+1)*BLOCK)
            self.upper[rows] = self.support(b, unpack(high, 2, BLOCK), 4)
        self.coarse = self.upper.copy()
        if eager:
            for p in range(self.pool // 4):
                self.page(p)

    def support(self, b, codes, width):
        end, _ = self.fields[b]
        low, high = end
        span = high-low
        bottom = width * low + codes.astype(np.int64) * span
        top = bottom + span
        qpos, qneg = np.maximum(self.q, 0), np.minimum(self.q, 0)
        assert int(max(np.abs(bottom).max(), np.abs(top).max())) * int(np.abs(self.q).sum(axis=1).max()) < 2**63-1
        return -(-(integer_dot(top, qpos) + integer_dot(bottom, qneg)) // width)

    def page(self, p):
        if p in self.paid:
            return
        self.paid.add(p)
        b, z = divmod(p, BLOCK//4)
        shift = LINE + b*PACKET + GEOMETRY + PLANE + z*LINE
        lower = unpack(self.index.read(shift, LINE), 2, 4)
        start = z*LINE
        higher = unpack(self.fields[b][1][start:start+LINE], 2, 4)
        sl = slice(4*p, 4*p+4)
        fine = self.support(b, higher*4 + lower, 16)
        assert np.all(fine <= self.upper[sl])
        self.upper[sl] = fine

    def key(self, i):
        if i not in self.dots:
            self.dots[i] = integer_dot(decode(self.s.row(i)[None], self.e), self.q)[0]
        return self.dots[i]

    def max_search(self):
        """Compare ordered unopened pages to a heap of individually refined rows."""
        self.openings = []
        for h in range(len(self.q)):
            best = max(int(a[h]) for a in self.dots.values())
            remain, fine = [], []
            for p in range(self.pool//4):
                eligible = [(-int(self.upper[i,h]), i) for i in range(4*p,4*p+4) if i not in self.dots]
                if p in self.paid:
                    fine.extend(eligible)
                elif eligible:
                    remain.append(min(eligible))
            remain.sort(reverse=True)
            heapify(fine)
            rows, pages = [], []
            while fine or remain:
                use_row = bool(fine) and (not remain or fine[0] < remain[-1])
                neg, i = (heappop(fine) if use_row else remain.pop())
                if -neg <= best:
                    break
                if use_row:
                    best = max(best, int(self.key(i)[h]))
                    rows.append(i)
                else:
                    p = i//4
                    self.page(p)
                    pages.append(p)
                    for fid in range(4*p, 4*p+4):
                        if fid not in self.dots:
                            heappush(fine, (-int(self.upper[fid,h]), fid))
            self.openings.append((rows,pages))
        self.maximum = np.array([max(int(a[h]) for a in self.dots.values()) for h in range(len(self.q))])
        return self.maximum

    def effective(self, pool_upper=None):
        a = np.empty((self.s.n, len(self.q)), dtype=np.int64)
        a[:self.pool] = self.upper if pool_upper is None else pool_upper
        for i, dots in self.dots.items():
            a[i] = dots
        return a

    def fork(self):
        out = copy.copy(self)
        out.index = copied_port(self.index)
        out.s = copy.copy(self.s)
        out.s.k = copied_port(self.s.k)
        out.s.v = copied_port(self.s.v)
        out.s.seen = dict(self.s.seen)
        out.s.bought_v = dict(self.s.bought_v)
        out.dots = dict(self.dots)
        out.upper = self.upper.copy()
        out.paid = set(self.paid)
        return out

    def marks(self, marks, tau, num):
        high = num.floors(self.effective(), self.maximum)
        coarse_ids = np.flatnonzero((marks[:,None] <= high[:self.pool]//tau).any(axis=1))
        for p in sorted({int(i)//4 for i in coarse_ids}):
            self.page(p)
        fine = num.floors(self.effective(), self.maximum)
        possible = np.flatnonzero((marks[:,None] <= fine[:self.pool]//tau).any(axis=1))
        bits = [[],[]]
        before = len(self.dots)
        for i in map(int, possible):
            row = self.key(i)
            for h in range(len(self.q)):
                if marks[i] <= num.point(int(self.maximum[h])-int(row[h]))[0]//tau:
                    bits[h].append(i)
        union = sorted(set(bits[0]).union(bits[1]))
        value_ids = union + list(range(self.pool, self.s.n))
        vwords = self.s.values(value_ids)
        assert self.s.k.charged == ROW*len(self.dots) and self.s.v.charged == ROW*len(value_ids)
        return {"pool_proposals": len(possible), "extra_original_keys": len(self.dots)-before,
                "bought_original_keys":len(self.dots), "bought_original_values":len(value_ids),
                "pool_hits_by_head":[len(x) for x in bits], "distinct_pool_hits":len(union),
                "ID_sha256_by_head":[ids_hash(a) for a in bits], "value_words_sha256":digest(vwords),
                "exact_original_dot_sha256_by_head":[digest(np.array([self.dots[i][h] for i in ids], dtype="<i8").tobytes())
                                                     for h,ids in enumerate(bits)],
                "source_index_B":self.index.charged+self.s.v.charged+self.s.k.charged,
                "total_low_plane_lines":len(self.paid)}, bits


def mark_expected(reader, coarse, fine, truth, tau):
    p = reader.pool
    levels = np.max(coarse[:p]//tau,axis=1).reshape(-1, 4).tolist()
    page = 0
    den = T**4
    for j, row in enumerate(levels):
        if j in reader.paid:
            continue
        # Direct inclusion-exclusion on four independent original-row marks.
        s1 = sum(row)
        s2 = sum(x*y for x,y in combinations(row,2))
        s3 = sum(x*y*z for x,y,z in combinations(row,3))
        page += s1*T**3 - s2*T**2 + s3*T - row[0]*row[1]*row[2]*row[3]
    k = sum(int(max(fine[i]))//tau for i in range(p) if i not in reader.dots)
    v = sum(int(max(a))//tau for a in truth[:p])
    fixed = reader.index.charged + reader.s.k.charged + (reader.s.n - p)*ROW
    exact = fixed*den + LINE*page + ROW*(k+v)*T**3
    return page, k, v, exact


def run(layer):
    data = read_layer(layer)
    published = json.loads((SUBJECT / f"progressive-{layer:02}.json").read_text())["result"]
    online = Online()
    out = []
    for j,pos in enumerate(data["query_positions"]):
        n, old = int(pos)+1, published["calls"][j]
        k, v = data["key_words"][:n], data["value_words"][:n]
        while online.n < n:
            online.append(k[online.n].astype("<u2").tobytes())
        wire_hash = online.check(old["writer"])
        wire = online.wire()
        qwords = data["query_words"][j]
        qg = grid(qwords)
        q = decode(qwords,qg)
        p = len(online.seals)*BLOCK
        marks, tape_B, thash = tape(layer,n,p)
        obs = ValueObserver(v)
        obs.check_extrema(old["value_extrema"])
        group = {"rows":n,"pool":p,"writer_packet_sha256":wire_hash,"append_seal_positions_sha256":ids_hash(online.positions),
                 "external_tape_B":tape_B,"packed_53bit_tape_sha256":thash,"variants":{}}
        readers = {}
        for name in ("eager", "lazy"):
            prior = old["variants"][name]
            reader = Read(wire, Source(k.astype("<u2").tobytes(), v.astype("<u2").tobytes(), n), q, name=="eager")
            m = reader.max_search()
            readers[name] = reader
            assert reader.index.charged == prior["after_max_fields_B"]
            assert len(reader.paid) == prior["after_max_fine_lines"]
            assert len(reader.dots) == prior["after_max_original_keys"]
            assert len(reader.paid) <= p//4 == prior["total_fine_lines"]
            assert qg+reader.e == prior["dot_lattice_exponent"]
            assert m.tolist() == prior["exact_max_dot"]
            for (rows,pages), s in zip(reader.openings,prior["maximum_steps"]):
                assert len(rows) == s["new_pool_keys"] and len(pages) == s["new_low_lines"]
                assert ids_hash(rows) == s["source_open_order_sha256"]
            if name=="eager":
                num = Tickets(qg+reader.e)
                dense = integer_dot(decode(k,reader.e),q)
                fine = reader.upper.copy()
                assert np.array_equal(m,dense.max(axis=0))
                assert np.all(reader.coarse >= fine) and np.all(fine >= dense[:p])
                truth = num.floors(dense,m)
                lower, upper = weight_bounds(num,dense,m)
                value = occupancy(lower,upper,None,[obs.draws]*2,set())
            else:
                assert reader.dots.keys() == readers["eager"].dots.keys()
                assert np.array_equal(m,dense.max(axis=0))
                assert np.all(reader.upper >= fine) and np.all(reader.coarse >= reader.upper)
            c = num.floors(reader.effective(),m)
            f = num.floors(reader.effective(fine),m)
            assert np.all(c >= f) and np.all(f >= truth)
            report = {"max_original_ids_sha256":ids_hash(sorted(reader.dots)),
                      "max_refined_page_ids_sha256":ids_hash(sorted(reader.paid)), "max_keys":len(reader.dots),
                      "max_low_pages":len(reader.paid),"first_levels":[]}
            for idx,tau in enumerate((1,8)):
                trace = reader.fork()
                executed, heads = trace.marks(marks,tau,num)
                prev = prior["fixed_tape"][idx]
                for key,val in executed.items():
                    assert val == prev[key], (layer,n,name,tau,key,val,prev[key])
                for h in range(2):
                    assert heads[h] == np.flatnonzero(marks <= truth[:p,h]//tau).tolist()
                page,keys,values,exact = mark_expected(reader,c,f,truth,tau)
                eold = prior["expected_marks"][idx]
                assert (page,keys,values,exact) == tuple(eold[x] for x in (
                    "low_lines_bought_after_max_numerator","raw_extra_key_numerator","hit_value_numerator","expected_source_index_B_numerator"))
                report["first_levels"].append({"tau":tau, "fixed_B":executed["source_index_B"],
                    "fixed_index_B":trace.index.charged,"fixed_key_B":trace.s.k.charged,"fixed_value_B":trace.s.v.charged,
                    "fixed_low_line_ids_sha256":ids_hash(sorted(trace.paid)),
                    "fixed_original_key_ids_sha256":ids_hash(sorted(trace.dots)),
                    "fixed_original_value_ids_sha256":ids_hash(sorted(trace.s.bought_v)),
                    "expected_B_over_T4_numerator":exact,"expected_B":float(Fraction(exact,T**4)),
                    "extra_expected_pages":float(Fraction(page,T**4))})
            cat = prior["expected_categorical"]
            cf, ff = np.minimum(T,c+1), np.minimum(T,f+1)
            klh = occupancy(lower,upper,ff,[obs.draws]*2,set(reader.dots))
            skip = reader.paid.union(range(p//4,p//4+n-p))
            plh = occupancy(group4(lower,p),group4(upper,p),group4(cf,p),[obs.draws]*2,skip)
            for pair, key in ((value,"value_occupancy_ticks"),(klh,"additional_raw_key_occupancy_ticks"),(plh,"additional_low_lines_occupancy_ticks")):
                in_published(pair,cat[key])
            fixed = reader.index.charged+reader.s.k.charged+LINE
            clh = tuple(fixed*POW_SCALE + ROW*(vl+kl) + LINE*pl for vl,kl,pl in zip(value,klh,plh))
            in_published(clh,cat["expected_source_index_B_outward_ticks"])
            report["categorical_outward_B"] = [clh[0]//POW_SCALE,-(-clh[1]//POW_SCALE)]
            report["categorical_B_ticks_at_2p112"] = list(clh)
            group["categorical_value_occupancy_ticks_at_2p112"] = list(value)
            group["resident_raw_index_B"] = len(wire)
            group["variants"][name] = report
        lazy, eager = (group["variants"][a]["first_levels"][0]["expected_B_over_T4_numerator"] for a in ("lazy","eager"))
        w = old["writer"]
        full = w["whole_index_sequential"]["smaller_sequential_B"]
        eager_coded = eager - (w["resident_index_B"]-full)*T**4
        baseline = min(w[a]["smaller_sequential_B"] for a in ("4bit_planes_only","4bit_nibbles_only"))
        group.update({"matched_compressed_eager_B":float(Fraction(eager_coded,T**4)),
                      "lazy_below_matched_compressed":lazy<eager_coded,
                      "code_only_competitor_B":baseline,"lazy_plus_tape_below_code_only":lazy+tape_B*T**4<baseline})
        out.append(group)
    return {"layer":layer,"calls":out}


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("--layer",type=int,choices=(0,13,27),required=True)
    a.add_argument("--output",type=Path,required=True)
    args = a.parse_args()
    dumps(args.output,run(args.layer))
