"""Per-key fine-cell controls under the separately registered development sensitivity."""
import argparse
import json
from pathlib import Path

import numpy as np

from run import (BINS, CAPTURE, DIM, HERE, KINDS, LEAF, LOCAL, Packets, ROW_BYTES, SealSource, Values, Writer,
                 acc, audit_result, block_summary, compact_norms, dense_audits, digest, digest_ids,
                 final_prefix, gains, group_bounds, independent_caps, integers, issue, json_input, load,
                 low_grid_words, passes, stage, ticket_bounds, wire)


def one(packets,layout,extra,keys,values,query,norm_wire,layer,n,mark,audit_prior,key_prior):
    reader,source,maximum,num,seed,ranks,lo,hi,qexp,opening=stage(packets,layout,16,keys,query,layer,n,use_marks=mark)
    pool=reader.pool
    summary=wire(16,extra)
    variants=["cap"] if mark else ["cap","moment"]
    groups=group_bounds(summary,reader,maximum,qexp) if "moment" in variants else None
    native_cap=ticket_bounds(num,reader.upper,maximum)[1]
    norms,unit=compact_norms(norm_wire,values[pool:])
    unknown=np.flatnonzero(~source.seen[:pool])
    seen0=np.flatnonzero(source.seen)
    others=np.setdiff1d(seen0,seed)
    seed_stats=[acc(seed,lo[:,h],hi[:,h],norms) for h in range(2)]
    all_stats=[acc(seen0,lo[:,h],hi[:,h],norms) for h in range(2)]
    known_offseed=[list(gains(others,hi[:,h],norms)) for h in range(2)]
    cap_total=[independent_caps(unknown,native_cap[:,h],norms,False)[:2] for h in range(2)]
    block_mass=[[],[]]
    moment_total=[[0,0],[0,0]]
    group_calls=[0,0]
    scratch_reads=[0,0]
    if groups is not None:
        for h in range(2):
            for g,grp in enumerate(groups[h]):
                sl=slice(LEAF*g,LEAF*(g+1))
                _,v=grp.unknown(source.seen[sl],source.dots[sl,h],norms[sl])
                block_mass[h].append(v[:2])
                for j in (0,1):
                    moment_total[h][j]+=v[j]
            group_calls[h]=len(groups[h])
            scratch_reads[h]=len(unknown)*(2+BINS)*8

    done={v:{k:[None,None] for k in KINDS} for v in variants}
    def check(i,h):
        for name in variants:
            u,us=cap_total[h] if name=="cap" else moment_total[h]
            for kind in KINDS:
                if done[name][kind][h] is not None:
                    continue
                prior,full=seed_stats[h],all_stats[h]
                x0,xs=known_offseed[h]
                if not (passes(kind,prior,u+x0,us+xs) or passes(kind,full,u,us)):
                    continue
                funded=norms if kind=="RMS_value" else None
                result,_=final_prefix(kind,(u,us),seed,source.seen,source.dots[:,h],lo[:,h],hi[:,h],funded,i)
                assert result is not None
                ids,metric=result
                words=issue(values,ids,lo[:,h])
                metric["FP32_sha256"]=digest(words.tobytes())
                if name=="moment":
                    metric["group_bounds_recomputed"]=group_calls[h]
                    metric["materialized_knot_table_active_row_reads_B"]=scratch_reads[h]
                done[name][kind][h]=(ids,metric,words)

    for h in range(2):
        check(0,h)
    for count,i in enumerate(ranks,start=1):
        if all(all(x is not None for x in rows) for criteria in done.values() for rows in criteria.values()):
            break
        i=int(i)
        source.buy(i)
        lo[i:i+1],hi[i:i+1]=ticket_bounds(num,source.dots[i:i+1],maximum)
        s=int(norms[i])
        g=i//LEAF
        sl=slice(LEAF*g,LEAF*(g+1))
        for h in range(2):
            if all(done[v][k][h] is not None for v in variants for k in KINDS):
                continue
            l,w=int(lo[i,h]),int(hi[i,h])
            all_stats[h].add(l,w,s)
            known_offseed[h][0]+=w
            known_offseed[h][1]+=w*s
            oldcap=int(native_cap[i,h])
            cap_total[h][0]-=oldcap
            cap_total[h][1]-=oldcap*s
            if groups is not None and any(done["moment"][k][h] is None for k in KINDS):
                _,v=groups[h][g].unknown(source.seen[sl],source.dots[sl,h],norms[sl])
                for j in (0,1):
                    moment_total[h][j]+=v[j]-block_mass[h][g][j]
                block_mass[h][g]=v[:2]
                group_calls[h]+=1
                scratch_reads[h]+=int((~source.seen[sl]).sum())*(2+BINS)*8
            check(count,h)
    assert all(all(x is not None for x in rows) for criteria in done.values() for rows in criteria.values())
    # Independent access paths see dense original rows after decisions are fixed.
    raw=integers(keys,reader.grid)
    assert int(np.abs(raw).max())*int(np.abs(reader.q).sum(axis=1).max())<2**63
    dots=raw @ reader.q.T
    assert np.array_equal(maximum,dots.max(axis=0))
    dl,dh=ticket_bounds(num,dots,maximum)
    auditor=dense_audits(values,dl,dh)
    results={}
    for name,criteria in done.items():
        results[name]={}
        for kind,rows in criteria.items():
            stop=max(x[1]["additional_K_probes"] for x in rows)
            ids=set().union(*(set(map(int,x[0])) for x in rows))
            bought=np.r_[seen0,ranks[:stop]]
            stored=Values(values)
            stored.buy(seed)
            stored.buy(np.array(sorted(ids),dtype=int))
            ledger={"base_code_B":opening["base_code_B"],"moment_B":summary.size if name=="moment" else 0,
                    "optional_norm_B":len(norm_wire) if kind=="RMS_value" else 0,
                    "original_K_B":ROW_BYTES*len(bought),"original_V_B":ROW_BYTES*len(ids),
                    "external_tape_B":opening["external_tape_B"]}
            for h,(keep,metric,words) in enumerate(rows):
                assert np.array_equal(words,issue(stored.staged,keep,dl[:,h]))
                omitted=np.ones(n,dtype=bool)
                omitted[keep]=False
                dense_u=sum(map(int,dh[omitted,h]))
                assert dense_u<=metric["unopened_upper_ticks"] and sum(map(int,dl[keep,h]))==metric["retained_lower_ticks"]
                metric["dense_omitted_upper_ticks"]=dense_u
                metric["dense_original_RMS_error_upper_times_1e8"]=audit_result(auditor[h],words,kind)
            frozen=audit_prior["criteria"][kind]["eager"]["best_global_eager_index_and_KV_B"]
            fully=key_prior["criteria"][kind]
            controls={"frozen_eager_4bit_B":frozen,"raw_allK_select_V_B":fully["cold_raw_score_index_and_KV_B"],
                      "compressed_allK_select_V_B":fully["cold_whole_packed_K_plus_norm_and_V_B"]}
            results[name][kind]={"heads":[q[1] for q in rows],"charged":ledger,
                "cold_including_external_tape_B":sum(ledger.values()),"controls":controls,
                "bought_K_ID_sha256":digest_ids(sorted(bought)),"bought_V_ID_sha256":digest_ids(sorted(ids))}
    return {"mark_stage":mark,"opening":opening,"results":results,"norm_divisor":unit}


def run_layer(layer,capture=CAPTURE,baselines=LOCAL):
    data,source_sha=load(capture,layer)
    writer=Writer()
    staging=SealSource(data["key_words"])
    norms,extra,calls=[],[],[]
    audit=json_input(f"adaptive-{layer:02}.json",baselines)["result"]["calls"]
    full=json_input(f"allkeys-{layer:02}.json",baselines)["result"]["calls"]
    for j,pos in enumerate(data["query_positions"]):
        n=int(pos)+1
        K,V=data["key_words"][:n],data["value_words"][:n]
        while writer.n<n:
            last=len(writer.blocks)
            writer.append(staging)
            if len(writer.blocks)!=last:
                extra.append(block_summary(staging.buffer,writer.blocks[-1],16))
                norms.append(low_grid_words(V[last*LEAF:(last+1)*LEAF]))
        packet=Packets(writer)
        layout=packet.layout()
        modes=[one(packet,layout,extra,K,V,data["query_words"][j],b"".join(norms),layer,n,m,audit[j],full[j])
               for m in (True,False)]
        calls.append({"rows":n,"modes":modes})
        print(f"incremental layer {layer}, rows {n} complete",flush=True)
    return {"layer":layer,"capture_sha256":source_sha,"calls":calls,
            "registration_sha256":digest((HERE/"sensitivity-plan.md").read_bytes()),
            "script_sha256":digest(Path(__file__).read_bytes()),"moment_sha256":digest((HERE/"moment.py").read_bytes()),
            "base_sha256":digest((HERE/"run.py").read_bytes())}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--layer",type=int,required=True,choices=(0,13,27))
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(json.dumps(run_layer(a.layer),sort_keys=True,indent=2,allow_nan=False)+"\n")
