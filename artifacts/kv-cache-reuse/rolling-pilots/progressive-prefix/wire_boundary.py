import json
import sys
from pathlib import Path
import runpy
import math
from types import SimpleNamespace

import numpy as np

from audit import subject, prior, ref, LINE, PAGE, ROW, D, GRID


class PaidStream:
    """Cache original serialized lines once, and record all requested lines."""
    def __init__(self, payload):
        assert len(payload) % LINE == 0
        self.payload = bytes(payload)
        self.lines = {}
        self.requests = 0

    def __len__(self):
        return len(self.payload)

    def __getitem__(self, sl):
        assert isinstance(sl, slice) and sl.step is None
        a, b = int(sl.start), int(sl.stop)
        assert 0 <= a <= b <= len(self.payload)
        if a == b:
            return b""
        first, stop = a//LINE, (b-1)//LINE+1
        data = bytearray()
        for line in range(first,stop):
            self.requests += 1
            if line not in self.lines:
                off = line*LINE
                self.lines[line] = self.payload[off:off+LINE]
            data.extend(self.lines[line])
        return bytes(data[a-first*LINE:b-first*LINE])


class PaidV:
    """Allow the current raw suffix and log the rows requested by the sampler."""
    def __init__(self, v, m):
        self.v, self.m, self.open = v, m, set()

    def __getitem__(self, ids):
        if isinstance(ids, slice):
            assert ids == slice(self.m,None)
        else:
            assert np.all(np.asarray(ids)<self.m) and np.all(np.asarray(ids)>=0)
            self.open.update(ids)
        return self.v[ids]


def ordinary_gate(keys, reader, wins):
    p = keys.paid
    h = len(keys.q)
    pivot_lo = keys.lo[np.arange(h), wins]
    pivot_hi = keys.hi[np.arange(h), wins]
    lo, _ = prior.exp_bounds(prior.down(keys.lo[:,p]-pivot_hi[:,None]),
                             prior.up(keys.hi[:,p]-pivot_lo[:,None]))
    open_lower = prior.pos_sum(lo)[0]
    unopened_caps = reader.upper.copy()
    for line, cap in reader.fine_upper.items():
        start = line * subject.ROWS_PER_FINE_LINE
        unopened_caps[:,start:start+subject.ROWS_PER_FINE_LINE] = cap
    hi = subject.wire.upper_weights(unopened_caps[:,~p[:keys.m]],pivot_lo)
    unopened_upper = prior.pos_sum(hi)[1]
    return prior.up(unopened_upper / prior.down(unopened_upper+open_lower))


def main():
    selection = (0,127,181,255,273,382,383)
    raw = Path(sys.argv[1]).resolve()
    producer = Path(__file__).resolve().with_name("row_reader.py")
    path = producer.with_name("progressive-cadence.jsonl")
    signed_path = producer.parent / "cadence.jsonl"
    history = {r["offset"]:r for r in map(json.loads,path.read_text().splitlines())}
    compared = {r["offset"]:r for r in map(json.loads,signed_path.read_text().splitlines())}
    script = subject.PRIOR_PACKET / "signed_adaptive.py"
    sys.argv = [str(script), str(raw), str(subject.PRIOR_PACKET)]
    adaptive_signed = runpy.run_path(str(script))["adaptive_read"]
    with np.load(raw,allow_pickle=False) as r:
        positions = r["query_positions"]
        queries = prior.decode(r["q"][:,:4])
        raw_k,raw_v = r["k"][:,0].copy(),r["v"][:,0].copy()
    writer = subject.Writer(subject.load_producer(producer))
    for i in selection:
        item = history[i]
        m,n,q = item["pool"], item["pool"]+item["tail"], queries[i]
        if m > writer.pool:
            writer.advance(raw_k,raw_v,m)
        base,fine,rank = (PaidStream(getattr(writer,name)) for name in ("base","fine","rank"))
        # The query has an immutable set of streams, directory, and the already
        # charged common norm. It has no accessible sealed raw K allocation.
        state = SimpleNamespace(pool=m, offsets=tuple(writer.offsets), vmax=writer.vmax,
            producer=writer.producer, base=base, fine=fine, rank=rank)
        reader = subject.Reader(state,q)
        keys = subject.Keys(reader,raw_k[m:n].copy())
        shift, pivot_lo, wins = keys.pivot()
        vmax=writer.vmax
        ident=("smollm3","pg19",65536,17,0,int(positions[i]))
        seed=ref.seed_for(ident,0)
        value=PaidV(raw_v[:n],m)
        stops,first,heavy,out,events,seen,vcount,work = subject.adaptive(keys,value,seed,shift,pivot_lo,vmax)
        assert stops.tolist()==item["stops"]
        assert prior.transcript(first,heavy)==item["transcript"]
        assert len(base.lines)*LINE==item["base_B"]
        assert len(fine.lines)*LINE==item["fine_B"]
        assert len(rank.lines)*LINE==item["rank_B"]
        assert value.open == set(np.flatnonzero((first<len(GRID)).any(0)))
        assert len(value.open)==vcount==item["sampled_rows"]
        assert len(keys.loaded)==int(keys.paid.sum())
        assert int(keys.paid[:m].sum())==item["rank_pool_rows"]
        assert all(np.array_equal(k,raw_k[j]) for j,k in keys.loaded.items())
        assert item["fine_line_ids_sha256"]==prior.sha(np.asarray(sorted(fine.lines),dtype="<u4").tobytes())
        assert item["rank_line_ids_sha256"]==prior.sha(np.asarray(sorted(rank.lines),dtype="<u4").tobytes())
        assert item["rank_row_mask_sha256"]==prior.sha(np.packbits(keys.paid[:m],bitorder="little").tobytes())
        # Candidate queries have completed at this point.
        marks=ref.ClockForest(ref.dyadic_roots(m),seed).complete(m)
        assert np.array_equal(seen[seen>0],marks[seen>0])
        truth = q @ prior.decode(raw_k[:n]).T/math.sqrt(D)
        weights=np.exp(truth-shift[:,None])
        actual=weights[:,~keys.paid].sum(1)/weights.sum(1)
        upper=ordinary_gate(keys,reader,wins)
        assert np.all(actual <= upper)
        # Signed gets the same marks, V rule and stop; re-run signed adaptively.
        signed,_,_ = prior.physical_signed(raw_k[:n],q,m,marks,stops,item["transcript"])
        exponents=((raw_k[:m]>>7)&255).astype("u1")
        signed_cache=prior.SignedCache.encode(raw_k[:m], prior.exact_widths(exponents,prior.LAYOUT,"row"),
                                prior.SignedPlan.encode(raw_k[:m]),prior.LAYOUT,"row")
        got=adaptive_signed(signed_cache,q,raw_k[:n],raw_v[:n],m,marks,signed)
        assert got["stops"]==item["stops"]
        assert got["signed_K"]==item["signed_K_B"]
        assert got["line_counts"]==compared[i]["line_counts"]
        print(json.dumps(dict(offset=i,paid=item["paid_K_B"],signed=got["signed_K"],
              raw_request_byte_equivalent_without_stream_retention=((base.requests+fine.requests+rank.requests)*LINE+
                    item["directory_B"]+item["tail"]*ROW),
              raw_request_repeat_B=dict(base=(base.requests-len(base.lines))*LINE,
                   fine=(fine.requests-len(fine.lines))*LINE,rank=(rank.requests-len(rank.lines))*LINE),
              max_unopened_mass=float(actual.max()),max_ordinary_upper=float(upper.max()),
              unopened_mass=actual.tolist(),ordinary_upper=upper.tolist())),flush=True)


if __name__ == "__main__":
    main()
