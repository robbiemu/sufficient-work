#!/usr/bin/env python3
"""Use serialized, query-specific maximum grants without reading a flat prefix."""

import argparse
import heapq
import importlib.util
import json
import math
from pathlib import Path
import sys

import numpy as np


LEAF = 16


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def build_grant(q, k, pool):
    """Full original K purchase during current-query manufacture of the grant."""
    _, scores = iv.scores(q, p.prior.decode(k[:pool]))
    starts = {}
    payload = bytearray()
    for log_size in range(LEAF.bit_length()-1,pool.bit_length()):
        size = 1 << log_size
        count = pool//size
        starts[size] = len(payload)
        upper = scores[:, :count*size].reshape(len(q),count,size).max(axis=-1).T
        payload.extend(upper.astype("<f8").tobytes())
    payload.extend(b"\0"*(p.ceil_line(len(payload))-len(payload)))
    directory = np.asarray(list(starts.values()),dtype="<u8")
    return bytes(payload),directory


class Caps:
    def __init__(self, payload, directory, heads):
        self.payload = payload
        self.directory = directory
        self.record_B = 8*heads
        self.retained = {}
        self.touched = set()

    def get(self, node):
        start, size = node
        assert size >= LEAF
        address = int(self.directory[size.bit_length()-LEAF.bit_length()]) + self.record_B*(start//size)
        line, offset = divmod(address,p.LINE)
        self.touched.add(node)
        assert offset+self.record_B <= p.LINE
        if line not in self.retained:
            self.retained[line] = self.payload[line*p.LINE:(line+1)*p.LINE]
            assert len(self.retained[line]) == p.LINE
        return np.frombuffer(self.retained[line],dtype="<f8",count=self.record_B//8,offset=offset)


def children(node):
    start,size = node
    half = size//2
    return (start,half),(start+half,half)


class KeyReads:
    def __init__(self,q,k,pool,visible):
        self.q, self.source, self.pool = q,k,pool
        self.dots,self.nominal,self.lower = {},{},{}
        self.tail = np.arange(pool,visible)
        self.read(self.tail)

    def read(self, ids):
        ids = [j for j in ids if j not in self.dots]
        if not ids:
            return
        k = p.prior.decode(self.source[ids])
        exact = np.concatenate([b for _,b in iv.iter_bf16_dots(self.q,k)],axis=1)
        low, _ = iv.scores(self.q,k)
        nominal = self.q@k.T/math.sqrt(p.D)
        self.dots.update(zip(ids,exact.T))
        self.nominal.update(zip(ids,nominal.T))
        self.lower.update(zip(ids,low.T))


def pivot(roots, caps, keys):
    winners = []
    for head in range(len(keys.q)):
        incumbent = max(keys.dots,key=lambda i:keys.dots[i][head])
        queue = [(-caps.get(r)[head],r) for r in roots]
        heapq.heapify(queue)
        while queue and -queue[0][0] >= keys.lower[incumbent][head]:
            _,node = heapq.heappop(queue)
            start,size = node
            if size > LEAF:
                for ch in children(node):
                    cap = caps.get(ch)[head]
                    if cap >= keys.lower[incumbent][head]:
                        heapq.heappush(queue,(-cap,ch))
            else:
                rows = range(start,start+size)
                keys.read(rows)
                incumbent = max((incumbent,*rows),key=lambda i:keys.dots[i][head])
        winners.append(int(incumbent))
    h = range(len(winners))
    return (winners, np.array([keys.dots[i][j] for j,i in zip(h,winners)],dtype=object),
            np.array([keys.lower[i][j] for j,i in zip(h,winners)]),
            np.array([keys.nominal[i][j] for j,i in zip(h,winners)]))


def exact_weights(keys, ids, dots):
    raw = np.asarray([keys.dots[i] for i in ids],dtype=object).T
    assert np.all(raw <= dots[:,None])
    lower,upper=iv.exp_bounds(*iv.shifted_dot_bounds(raw,dots,p.D))
    return lower,np.minimum(upper,1.)


def serve(q,k,v,m,n,vmax,seed,payload,directory,issuer,gate):
    caps = Caps(payload,directory,len(q))
    keys = KeyReads(q,k,m,n)
    vals = issuer.ValueStore(v[:n],m)
    roots = p.ref.dyadic_roots(m)
    won, dots, lower, shift = pivot(roots,caps,keys)
    pivot_count = len(keys.dots)-(n-m)
    lo,hi = issuer.glo,issuer.ghi
    tape = issuer.TapeOracle(m,seed)
    tail_intervals = exact_weights(keys,keys.tail,dots)
    nt = np.exp(np.asarray([keys.nominal[i] for i in keys.tail]).T-shift[:,None])
    ticks = nt.sum(1),nt @ vals.tail
    armed = set(range(len(q)))
    pending, path, sample, checks, accepted, output = [], [], {}, {}, {}, {}
    marks = {}
    tested,peak = 0,0
    anchors = [None]*len(q)

    def schedule(node, bound=None):
        nonlocal tested,peak
        if bound is None:
            bound = caps.get(node)
        weights = p.wire.upper_weights(bound[:,None],lower)[:,0]
        mark = issuer.mark(tape,node)
        minimum = max(0.,float(iv.down(mark)))
        ratio = iv.up(weights/minimum) if minimum else np.full(len(q),np.inf)
        levels = np.searchsorted(-lo,-ratio)
        first = min(levels[h] for h in armed)
        if first < p.END:
            heapq.heappush(pending,(int(first),*node,levels,bound))
            peak = max(peak,len(pending))
        tested += 1

    for root in roots:
        schedule(root)
    for j in range(p.END):
        fresh = []
        while pending and pending[0][0] <= j:
            _,a,b,levels,bound = heapq.heappop(pending)
            first = min(levels[h] for h in armed)
            if first > j:
                if first < p.END:
                    heapq.heappush(pending,(int(first),a,b,levels,bound))
            elif b==1:
                fresh.append(a)
                marks[a] = issuer.mark(tape,(a,1))
            else:
                for child in tape.children((a,b)):
                    inherited = np.minimum(bound,caps.get(child)) if b>LEAF else bound
                    schedule(child,inherited)
        if fresh:
            keys.read(fresh)
            rl,ru = exact_weights(keys,fresh,dots)
            u = np.array([marks[i] for i in fresh])
            fl,fh = issuer.entry_bounds(rl,ru,u)
            hl,hh = np.searchsorted(-lo,-ru),np.searchsorted(-hi,-rl)
            for col,i in enumerate(fresh):
                sample[i] = (rl[:,col],ru[:,col],fl[:,col],fh[:,col],hl[:,col],hh[:,col])
        ids = sorted(sample)
        fields = np.asarray([sample[i] for i in ids]).T if ids else np.empty((len(q),6,0))
        ids = np.asarray(ids,dtype=np.int64)
        for h in sorted(armed):
            rl,ru,fl,fh,hl,hh = fields[h]
            mask = fh <= j
            assert np.array_equal(mask,fl<=j)
            hot = hh[mask]<=j
            assert np.array_equal(hot,hl[mask]<=j)
            assert np.array_equal(fh[mask],fl[mask])
            candidates = ids[mask]
            selected = vals.rows(candidates)
            nominal = np.exp(np.asarray([keys.nominal[i][h] for i in candidates])-shift[h])
            x = issuer.emitted(h,j,ticks,nominal,selected,hot)
            wl = np.r_[tail_intervals[0][h],rl[mask][hot]]
            wu = np.r_[tail_intervals[1][h],ru[mask][hot]]
            mark = np.asarray([marks[i] for i in candidates])[~hot]
            rec,anchors[h] = gate.check(j,(lo,hi),vmax,(wl,wu),np.concatenate((vals.tail,selected[hot])),
                                      selected[~hot],fh[mask][~hot].astype(np.int64),mark,x,anchors[h])
            path.append((h,j,candidates,candidates[hot]))
            if rec["passed"]:
                checks[h] = max(e["ratio_upper"] for e in rec["endpoints"])
                accepted[h] = j
                output[h] = x
                armed.remove(h)
        if not armed:
            break
    assert not armed, "sparse certificate unavailable in this grant diagnostic"
    words = np.asarray([output[h] for h in range(len(q))], dtype="<f4")
    directory_B = p.ceil_line(directory.nbytes)
    cap_B = len(caps.retained)*p.LINE
    k_B = len(keys.dots)*p.ROW
    return dict(stops=list(accepted[h] for h in range(len(q))), upper_RMS=list(checks[h] for h in range(len(q))),
                output_sha256=p.prior.sha(words.tobytes()),pivot=won,pivot_pool_rows=pivot_count,
                unique_pool_rows=len(keys.dots)-(n-m),cap_line_B=cap_B,cap_records_accessed=len(caps.touched),
                directory_B=directory_B,raw_reveal_and_suffix_B=k_B,paid_K_B=cap_B+directory_B+k_B,
                V_B=(len(vals.stored)+n-m)*p.ROW,norm_B=p.LINE,states=len(tape.exposed),
                frontier_peak=peak,cap_and_mark_tests=tested), (tape, path, words, keys.dots.keys())


def validate(result, working, q, k, v, m, n, seed, reference):
    tape,path,words,paid_ids = working
    keys,value = p.prior.decode(k[:n]),p.prior.decode(v[:n])
    score = q @ keys.T/math.sqrt(p.D)
    assert np.array_equal(score.argmax(1),result["pivot"])
    weights = np.exp(score-score.max(1,keepdims=True))
    dense = (weights@value)/weights.sum(1,keepdims=True)
    rms = np.sqrt((weights@np.einsum("ij,ij->i",value,value))/weights.sum(1))
    marks = p.ref.ClockForest(tape.partition,seed).complete(m)
    assert p.prior.sha(marks.astype("<f8").tobytes())==reference["shared_mark_sha256"]
    raw = weights[:,:m]
    for h,j,ids,heavy in path:
        assert np.array_equal(ids,np.flatnonzero(raw[h]/marks >= p.GRID[j]))
        assert np.array_equal(heavy,np.flatnonzero(raw[h] >= p.GRID[j]))
    levels = np.asarray(result["stops"])
    first = np.searchsorted(-p.GRID,-raw/marks)
    first = np.where(first<=levels[:,None],first,p.END)
    transcript=p.prior.transcript(first,raw>=p.GRID[levels,None])
    result["transcript"] = transcript
    result["observed_RMS"] = (np.linalg.norm(words.astype(np.float64)-dense,axis=1)/rms).tolist()
    unread = np.ones(n, dtype=bool)
    unread[list(paid_ids)] = False
    result["observed_ordinary_unopened_fraction"] = (weights[:,unread].sum(1)/weights.sum(1)).tolist()
    result["same_nominal_stops"] = result["stops"] == reference["stops"]
    result["same_nominal_transcript"] = transcript == reference["transcript"]


def main():
    global p,iv
    if not __debug__:
        raise RuntimeError("use assertion-enabled Python")
    ap=argparse.ArgumentParser(description=__doc__)
    for field in ("repo","raw","ledger","output"):
        ap.add_argument(field,type=Path)
    args=ap.parse_args()
    assert not args.output.exists()
    root=args.repo/"artifacts/kv-cache-reuse/rolling-pilots"
    sys.path.insert(0,str(root/"progressive-prefix"))
    import progressive_rows as p
    import kv_cert_intervals as iv
    issuer=load("issuer",root/"directed-sampled-output/replay.py")
    gate=load("directed_gate",root/"directed-sampled-output/gate.py")
    issuer.p,issuer.iv=p,iv
    issuer.glo,issuer.ghi=gate.exact_grid(p.GRID)
    results=[]
    for case in json.loads(args.ledger.read_bytes())["cases"]:
        history=case["case"].removeprefix("smollm3-")
        archive=args.raw/"smollm3"/history/"layer_17.npz"
        assert p.prior.digest(archive)==case["archive_sha256"]
        with np.load(archive,allow_pickle=False) as z:
            k,v=z["k"][:,0],z["v"][:,0]
            query=p.prior.decode(z["q"][:,:4]); pos=z["query_positions"]
        for ref in case["rows"]:
            off=ref["offset"]; m=ref["pool"]; n=int(pos[off])+1
            q=query[off]
            seed=p.ref.seed_for(("smollm3",history.split("-")[0],case["nominal"],17,0,n-1),0)
            vmax=float(iv.norm_bounds(p.prior.decode(v[:m]))[1].max())
            payload,directory=build_grant(q,k,m)
            result,debug=serve(q,k,v,m,n,vmax,seed,payload,directory,issuer,gate)
            validate(result,debug,q,k,v,m,n,seed,ref)
            result.update(case=case["case"],offset=off,pool=m,grant_payload_B=len(payload),
                          grant_manufacture_sealed_K_B=m*p.ROW,
                          grant_manufacture_write_B=len(payload)+p.ceil_line(directory.nbytes),
                          split_K_B=ref["split"]["query_K_B"],signed_K_B=ref["signed"]["query_K_B"],
                          original_V_B=ref["common"]["V_B"])
            results.append(result)
            print(history,off,result["paid_K_B"],result["cap_records_accessed"],result["same_nominal_transcript"],flush=True)
    args.output.write_text(json.dumps(dict(results=results, ledger_sha256=p.prior.digest(args.ledger)),
                                      indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    main()
