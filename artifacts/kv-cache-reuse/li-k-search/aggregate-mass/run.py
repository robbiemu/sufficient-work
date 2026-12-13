"""Execute the registered Alice-only aggregate and matched cap-only closures."""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
from types import SimpleNamespace
import zlib

import numpy as np

from moment import (BINS, DIM, HERE, LEAF, LINE, T, Tickets, aligned, block_summary,
                    ceil_div, group_bounds, integers, native_grid, ticket_bounds, wire)
from common import tape
from adaptive_closure import Values, audit_result, dense_audits, sufficient
from closure import digest_ids, issue, low_grid_words
from geometry import packed_codes, unpack_codes
from packing import Packets
from progressive import Block, Reader, Writer, effective, prepare
from replay import ROW_BYTES, load
from weights import weight_units

LOCAL = HERE.parent / "local-envelope"
CAPTURE = HERE.parent / "native-screen" / "capture"
KINDS = ("mass_1_over_40", "RMS_value")


def digest(raw):
    return sha256(raw).hexdigest()


def json_input(name,root=LOCAL):
    return json.loads((root/name).read_text())


def global_eager(packets, layout):
    """Build and actually decode the winning frozen sequential representation."""
    variants = {"planes": b"".join(b.endpoints+b.high+b.low for b in packets.blocks),
                "nibbles": b"".join(b.endpoints+n for b,n in zip(packets.blocks,packets.nibbles))}
    name = min(variants, key=lambda k: layout["global_eager_full_index_formats"][k]["smaller_sequential_B"])
    raw = packets.header + variants[name]
    encoded = zlib.compress(raw,level=9)
    if LINE+len(aligned(encoded)) < len(aligned(raw)):
        payload = len(raw).to_bytes(8,"little") + len(encoded).to_bytes(8,"little")
        stored = aligned(payload) + aligned(encoded)
        decoded = zlib.decompress(stored[LINE:LINE+int.from_bytes(stored[8:16],"little")])
        assert len(decoded) == int.from_bytes(stored[:8],"little")
    else:
        stored,decoded = aligned(raw),raw
    assert len(stored) == layout["best_global_full_index_B"] and decoded == raw
    blocks=[]
    for start in range(LINE,len(decoded),8704):
        ep = decoded[start:start+512]
        body = decoded[start+512:start+8704]
        if name == "planes":
            hi, low = body[:4096], body[4096:]
        else:
            codes = unpack_codes(body,4,LEAF)
            hi = packed_codes(codes >> 2,2).tobytes()
            low = packed_codes(codes & 3,2).tobytes()
        blocks.append(Block(ep,hi,low))
    assert blocks == packets.blocks
    return SimpleNamespace(header=decoded[:LINE],blocks=blocks), len(stored), digest(stored),name


def stage(packets, layout, cells, keys, query, layer, n, use_marks=True):
    qexp = native_grid(query)
    q = integers(query,qexp)
    pool = len(packets.blocks)*LEAF
    if cells == 16:
        backing,full_price,wire_sha,form = global_eager(packets,layout)
    else:
        backing = packets
        form,wire_sha = "selective low planes",layout["wire_sha256_excluding_reserved_holes"]
    reader = Reader(backing,q,native_grid(keys[pool:]),cells==16)
    source,maxima,max_steps = prepare(reader,keys)
    num = Tickets(reader.grid+qexp)
    if use_marks:
        marks,tape_B,tape_sha = tape(layer,n,pool)
        coarse,_ = ticket_bounds(num,effective(reader,source),maxima)
        coarse_events = np.flatnonzero((marks[:,None] <= coarse[:pool]).any(axis=1))
        for page in np.unique(coarse_events//4):
            reader.refine(int(page))
    else:
        tape_B,tape_sha = 0,None
    fine,caphi = ticket_bounds(num,effective(reader,source),maxima)
    candidates = np.flatnonzero((marks[:,None] <= fine[:pool]).any(axis=1)) if use_marks else np.array([],dtype=int)
    fresh = candidates[~source.seen[candidates]]
    if len(fresh):
        source.buy(fresh)
    floor = np.zeros((n,2),dtype="i8")
    upper = np.zeros_like(floor)
    floor[source.seen],upper[source.seen] = ticket_bounds(num,source.dots[source.seen],maxima)
    hits = candidates[(marks[candidates,None] <= floor[candidates]).any(axis=1)] if use_marks else candidates
    seed = np.r_[hits,np.arange(pool,n)]
    code_B = (full_price if cells==16 else layout["prefix_descriptor_B"]+layout["directory_B"]
              +layout["mandatory_high_body_B"]+LINE*int(reader.paid.sum()))
    initial={
        "initial_K":int(source.seen.sum()),"initial_V":len(seed),"initial_K_ID_sha256":digest_ids(np.flatnonzero(source.seen)),
        "pool_hit_IDs":hits.tolist(),"actual_max_dot":maxima.tolist(),"max_search":max_steps,
        "fine_lines":int(reader.paid.sum()),"base_code_B":code_B,"base_layout":form,"base_wire_sha256":wire_sha,
        "external_tape_B":tape_B,"external_tape_wire_sha256":tape_sha,
        "frozen_firstlevel_source_index_B":code_B+ROW_BYTES*(int(source.seen.sum())+len(seed))}
    # caphi of all as-yet-unprobed rows was obtained through the actual frozen tape.
    rest=np.flatnonzero(~source.seen[:pool])
    ranking=rest[np.argsort(-caphi[rest].max(axis=1),kind="stable")]
    return reader,source,maxima,num,seed,ranking,floor,upper,qexp,initial


def compact_norms(pool_wire, tail_values):
    tail_wire=low_grid_words(tail_values)
    codes=np.r_[np.frombuffer(pool_wire,"<u2"),np.frombuffer(tail_wire,"<u2",count=len(tail_values))]
    s=[weight_units(int(c)) for c in codes]
    unit=0
    for v in s:
        unit=gcd(unit,v)
    unit=max(unit,1)
    z=[v//unit for v in s]
    return np.array(z,dtype="i8" if max(z,default=0)<2**63 else object),unit


def combine_groups(groups,source,norm,energy):
    simple,aggregate=[0]*3,[0]*3
    for i,group in enumerate(groups):
        sl=slice(LEAF*i,LEAF*(i+1))
        naive,bounded=group.unknown(source.seen[sl],source.dots[sl],None if norm is None else norm[sl],energy)
        for j in range(3):
            simple[j]+=naive[j]
            aggregate[j]+=bounded[j]
    return simple,aggregate


@dataclass
class Moments:
    a:int=0
    err:int=0
    sa:int=0
    sa2:int=0
    es:int=0

    def add(self,lo,hi,s):
        self.a+=lo
        self.err+=hi-lo
        self.sa+=lo*s
        self.sa2+=lo*s*s
        self.es+=(hi-lo)*s


def acc(ids,lo,hi,norm):
    z=Moments()
    for i in ids:
        z.add(int(lo[i]),int(hi[i]),int(norm[i]) if norm is not None else 0)
    return z


def gains(ids,hi,norm):
    total=sum(map(int,hi[ids]))
    weighted=sum(int(hi[i])*int(norm[i]) for i in ids) if norm is not None else 0
    return total,weighted


def independent_caps(ids,cap,norm,energy):
    mass,weighted=gains(ids,cap,norm)
    sq=sum(int(cap[i])*int(norm[i])**2 for i in ids) if energy else 0
    return [mass,weighted,sq]


def passes(kind,z,u,us):
    return sufficient(kind,z.a,z.err,z.sa,z.sa2,z.es,u,us)


def final_prefix(kind,bound,seed,seen,dots,lo,hi,norm,snapshot):
    """The all-bought test controls entry. Prefixes use a paid dot ordering."""
    candidates=np.flatnonzero(seen)
    seedmask=np.zeros(len(seen),dtype=bool)
    seedmask[seed]=True
    extra=candidates[~seedmask[candidates]]
    z=acc(seed,lo,hi,norm)
    add_mass,add_norm=gains(extra,hi,norm)
    u,us=bound[0]+add_mass,(bound[1]+add_norm if norm is not None else 0)
    initial={"unopened_upper_ticks":u,"retained_lower_ticks":z.a,"passes":passes(kind,z,u,us)}
    if kind=="RMS_value":
        initial["unopened_weight_times_norm_upper"]=us
    if not initial["passes"]:
        full=acc(candidates,lo,hi,norm)
        if not passes(kind,full,bound[0],bound[1]):
            return None,initial
        rank=extra[np.argsort(-dots[extra],kind="stable")]
        stop=0
        while not passes(kind,z,u,us):
            assert stop < len(rank)
            i=int(rank[stop])
            stop+=1
            l,h=int(lo[i]),int(hi[i])
            s=int(norm[i]) if norm is not None else 0
            z.add(l,h,s)
            u-=h
            us-=h*s
        ids=np.r_[seed,rank[:stop]]
    else:
        ids=seed.copy()
    result={
        "additional_K_probes":snapshot,"source_keys_at_stop":int(seen.sum()),"retained_rows":len(ids),
        "retained_ID_order_sha256":digest_ids(ids),"unopened_upper_ticks":u,"retained_lower_ticks":z.a,
        "retained_rounding_allowance_ticks":z.err,"unopened_upper_weight_times_norm":us,
        "retained_lower_weight_times_norm":z.sa,"retained_lower_weight_times_squared_norm":z.sa2,
        "retained_rounding_times_norm":z.es}
    return (ids,result),initial


def writer_extra(data):
    count=len(data)
    scalar=ceil_div(2*count,LINE)*LINE
    return {
        "schema_and_count_resident_B":LINE,"mean_resident_and_publish_B":count*DIM*2,"radius_resident_B":scalar,
        "radius_line_writes_B":count*LINE,"prior_radius_line_reads_B":count*LINE-scalar,
        "descriptor_writes_including_init_B":(count+1)*LINE,"descriptor_prior_reads_B":count*LINE,
        "extra_original_K_reads_given_common_seal_buffer_B":0,
        "shared_original_K_input_at_seals_B":count*LEAF*ROW_BYTES,
        "extra_publish_and_RMW_B":count*DIM*2+count*LINE+(count*LINE-scalar)+(count+1)*LINE+count*LINE}


def run_arm(cells, packet, layout, extra, keys, values, query, norms_wire, layer, n, prior, audit_prior, key_prior):
    reader,source,maximum,num,seed,ranks,lo,hi,qexp,opening=stage(packet,layout,cells,keys,query,layer,n)
    pool=reader.pool
    frozen=prior["variants"]["eager" if cells==16 else "lazy"]["fixed_tape"][0]
    assert (opening["initial_K"],opening["initial_V"],opening["fine_lines"])==(
        frozen["bought_original_keys"],frozen["bought_original_values"],frozen["total_low_plane_lines"])
    summary=wire(cells,extra)
    head_groups=group_bounds(summary,reader,maximum,qexp)
    native_caps=ticket_bounds(num,reader.upper,maximum)[1]
    norms,unit=compact_norms(norms_wire,values[pool:])
    assert len(norms)==n
    seeds=set(map(int,seed))
    # Four deterministic operators share only the arithmetic replay. Each cold
    # ledger below charges its own stopping prefix and the required channels.
    outcomes={k:{a:[None,None] for a in ("cap","moment")} for k in KINDS}
    init={}
    stages=[]
    checkpoints=sorted({0,len(ranks),*(min(len(ranks),ceil_div(pool,d)) for d in (256,128,64,32,16,8,4,2))})
    previous=0
    for bought in checkpoints:
        fresh=ranks[previous:bought]
        if len(fresh):
            source.buy(fresh)
            lo[fresh],hi[fresh]=ticket_bounds(num,source.dots[fresh],maximum)
        previous=bought
        record={"additional_K_probes":bought,"unprobed_K":int((~source.seen).sum()),"heads":[]}
        for h in range(2):
            live=any(outcomes[k][v][h] is None for k in KINDS for v in ("cap","moment"))
            if not live:
                record["heads"].append(None)
                continue
            view=SimpleNamespace(seen=source.seen,dots=source.dots[:,h])
            plain,moment=combine_groups(head_groups[h],view,norms,bought==0)
            direct=independent_caps(np.flatnonzero(~source.seen[:pool]),native_caps[:,h],norms,bought==0)
            assert plain==direct
            record["heads"].append({"cap_upper":plain,"moment_upper":moment})
            for kind in KINDS:
                ss=norms if kind=="RMS_value" else None
                for name,bound in (("cap",direct),("moment",moment)):
                    if outcomes[kind][name][h] is not None:
                        continue
                    answer,initial=final_prefix(kind,bound,seed,source.seen,source.dots[:,h],lo[:,h],hi[:,h],ss,bought)
                    if bought==0:
                        init[f"{kind}/{name}/{h}"]=initial
                    if answer is not None:
                        ids,metric=answer
                        # Real staged value loads for this cold operator are the
                        # union of the two final ID sets, counted below.
                        returned=issue(values,ids,lo[:,h])
                        metric["FP32_sha256"]=digest(returned.tobytes())
                        outcomes[kind][name][h]=(ids,metric,returned)
        stages.append(record)
        if all(all(x is not None for x in states) for variants in outcomes.values() for states in variants.values()):
            break
    assert all(all(x is not None for x in states) for variants in outcomes.values() for states in variants.values())
    # The following section runs only after all frozen decisions have returned.
    raw = integers(keys,reader.grid)
    assert int(np.max(np.abs(raw)))*int(np.abs(reader.q).sum(axis=1).max())<2**63
    dense=raw @ reader.q.T
    assert np.array_equal(dense.max(axis=0),maximum)
    dlo,dhi=ticket_bounds(num,dense,maximum)
    marks,_,_=tape(layer,n,pool)
    assert sorted(seeds.intersection(range(pool)))==np.flatnonzero((marks[:,None]<=dlo[:pool]).any(axis=1)).tolist()
    audits=dense_audits(values,dlo,dhi)
    initial_ids=set(range(n))-set(map(int,ranks))
    dense_seed=[]
    for h in range(2):
        om=np.array(sorted(set(range(n))-seeds),dtype=int)
        dense_seed.append({"omitted_ticks":[sum(map(int,dlo[om,h])),sum(map(int,dhi[om,h]))],
                           "retained_ticks":[sum(map(int,dlo[seed,h])),sum(map(int,dhi[seed,h]))]})
    for st in stages:
        ix=ranks[st["additional_K_probes"]:]
        for h,bounds in enumerate(st["heads"]):
            if bounds is None:
                continue
            factors=[None,norms]+([norms.astype(object)**2] if st["additional_K_probes"]==0 else [])
            for j,f in enumerate(factors):
                observer=sum(int(dhi[i,h])*(1 if f is None else int(f[i])) for i in ix)
                assert observer <= bounds["moment_upper"][j] <= bounds["cap_upper"][j]
    results={}
    for kind,variants in outcomes.items():
        results[kind]={}
        for name,states in variants.items():
            selected=set().union(*(set(map(int,s[0])) for s in states))
            assert seeds <= selected
            cold_store=Values(values)
            cold_store.buy(seed)
            cold_store.buy(np.array(sorted(selected),dtype=int))
            assert int(cold_store.seen.sum())==len(selected)
            stop=max(s[1]["additional_K_probes"] for s in states)
            known=initial_ids | set(map(int,ranks[:stop]))
            assert len(known)==opening["initial_K"]+stop
            ledger={"base_code_B":opening["base_code_B"],"moment_B":summary.size if name=="moment" else 0,
                    "value_norm_B":len(norms_wire) if kind=="RMS_value" else 0,"original_K_B":ROW_BYTES*len(known),
                    "original_V_B":ROW_BYTES*len(selected)}
            cold=sum(ledger.values())
            with_tape=cold+opening["external_tape_B"]
            frozen_eager=audit_prior["criteria"][kind]["eager"]["best_global_eager_index_and_KV_B"]
            fully=key_prior["criteria"][kind]
            controls={"frozen_eager_4bit_B":frozen_eager,"raw_allK_select_V_B":fully["cold_raw_score_index_and_KV_B"],
                      "compressed_allK_select_V_B":fully["cold_whole_packed_K_plus_norm_and_V_B"]}
            for h,(ids,res,returned) in enumerate(states):
                unknown=np.ones(n,dtype=bool)
                unknown[ids]=False
                omitted=sum(map(int,dhi[unknown,h]))
                true_retained=sum(map(int,dlo[ids,h]))
                assert omitted<=res["unopened_upper_ticks"] and true_retained==res["retained_lower_ticks"]
                assert np.array_equal(returned,issue(cold_store.staged,ids,dlo[:,h]))
                res["dense_omitted_upper_ticks"]=omitted
                res["dense_original_RMS_error_upper_times_1e8"]=audit_result(audits[h],returned,kind)
                if name=="moment":
                    res["materialized_knot_table_active_row_reads_B"]=sum(
                        (len(ranks)-b)*(2+BINS)*8 for b in checkpoints if b<=res["additional_K_probes"])
            results[kind][name]={"heads":[s[1] for s in states],"charged_source_index":ledger,
                "cold_source_index_B":cold,"cold_including_external_tape_B":with_tape,
                "bought_K_ID_sha256":digest_ids(sorted(known)),"bought_V_ID_sha256":digest_ids(sorted(selected)),
                "raw_vs_controls":{key:cold<cost for key,cost in controls.items()},
                "with_external_tape_vs_controls":{key:with_tape<cost for key,cost in controls.items()},
                "controls":controls}
    query_numeric=sum(g.caps.nbytes+g.bases.nbytes+g.jumps.nbytes for gs in head_groups for g in gs)
    return {"cells":cells,"opening":opening,"writer_extra":writer_extra(extra),
            "moment_wire":{"B":summary.size,"sha256":digest(summary.header+summary.means+summary.radii),
                "published_radius_range":[int(summary.decode()[2].min()),int(summary.decode()[2].max())]},
            "value_norm_wire_sha256":digest(norms_wire),"value_norm_common_divisor_of_2_neg140_units":unit,
            "scratch_account":{"materialized_two_head_cap_base_jump_arrays_B":query_numeric,
                "write_then_read_once_if_externally_backed_B":2*query_numeric,
                "jump_row_B":BINS*8,"per_head_per_block_cap_base_jump_arrays_B":LEAF*(2+BINS)*8,
                "max_materialized_native_dot_and_two_weight_tables_B":3*n*2*8,
                "replay_post_decision_dense_audit_excluded":True},
            "initial_frozen_set_tests":init,"initial_dense_observer":dense_seed,
            "stages":stages,"closures":results}


class SealSource:
    """One raw backing fetch into a shared, current-block writer buffer."""
    def __init__(self,words):
        self.words=words
        self.buffer=None
        self.next_start=0
        self.read_B=0

    def __getitem__(self,sl):
        assert sl.start==self.next_start and sl.stop==sl.start+LEAF and sl.step is None
        self.buffer=self.words[sl].copy()
        self.read_B+=self.buffer.nbytes
        self.next_start=sl.stop
        return self.buffer


def run(layer,capture=CAPTURE,baselines=LOCAL):
    data,source_sha=load(capture,layer)
    writer=Writer()
    seal_source=SealSource(data["key_words"])
    summaries={4:[],16:[]}
    norms=[]
    calls=[]
    prior=json_input(f"progressive-{layer:02}.json",baselines)["result"]["calls"]
    audit=json_input(f"adaptive-{layer:02}.json",baselines)["result"]["calls"]
    full=json_input(f"allkeys-{layer:02}.json",baselines)["result"]["calls"]
    for j,position in enumerate(data["query_positions"]):
        n=int(position)+1
        keys,values=data["key_words"][:n],data["value_words"][:n]
        while writer.n<n:
            last=len(writer.blocks)
            writer.append(seal_source)
            if len(writer.blocks)!=last:
                sl=slice(last*LEAF,(last+1)*LEAF)
                for cells in (4,16):
                    summaries[cells].append(block_summary(seal_source.buffer,writer.blocks[-1],cells))
                norms.append(low_grid_words(values[sl]))
        packets=Packets(writer)
        layout=packets.layout()
        norms_wire=b"".join(norms)
        pool=LEAF*len(writer.blocks)
        assert seal_source.read_B==pool*ROW_BYTES
        arms=[run_arm(b,packets,layout,summaries[b],keys,values,data["query_words"][j],norms_wire,layer,n,
                      prior[j],audit[j],full[j]) for b in (4,16)]
        assert arms[0]["opening"]["pool_hit_IDs"]==arms[1]["opening"]["pool_hit_IDs"]
        calls.append({"rows":n,"pool":pool,"arms":arms,"base_writer":layout,
                      "optional_norm_writer":{"original_V_at_seals_B":pool*ROW_BYTES,"immutable_publish_B":len(norms_wire)},
                      "fixed_Q_B":data["query_words"][j].nbytes,"fixed_FP32_answer_B":2*DIM*4})
        print(f"layer {layer}, rows {n} complete",flush=True)
    return {"layer":layer,"capture_sha256":source_sha,"capture_manifest_sha256":digest((capture/"manifest.json").read_bytes()),
            "calls":calls,"plan_sha256":digest((HERE/"plan.md").read_bytes()),
            "moment_source_sha256":digest((HERE/"moment.py").read_bytes()),"run_source_sha256":digest(Path(__file__).read_bytes())}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--layer",type=int,required=True,choices=(0,13,27))
    p.add_argument("--output",required=True,type=Path)
    a=p.parse_args()
    a.output.write_text(json.dumps(run(a.layer),sort_keys=True,indent=2,allow_nan=False)+"\n")
