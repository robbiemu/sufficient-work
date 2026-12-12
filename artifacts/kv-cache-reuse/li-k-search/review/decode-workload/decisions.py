"""Reissue every registered call with review arithmetic. No subject reader, receipt or cost enters a decision."""
import argparse
import gc
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np

from sources import ARMS, CAP, D, HERE, KINDS, POSITIONS, arrays, file_hash, manifest, sha, write
sys.path.insert(0,str(HERE.parent/"small-scratch"))
from panel import sum_groups, transcript
from bounds import audit_block
from arithmetic import ExpFloors, block_writer, decode, grid, ids_digest, issued, scalar_norms, summary_wire, writer_layout
from reader import KeyPort, Observer, open_stage, pass_test, short_prefix, stats


def compare_reader(mode, criterion, stage, obs, factors, norm_unit, fine_B):
    """Reconstruct full-score and eager baselines' first passing prefixes and both heads' exact word vectors."""
    pool,n = len(stage.cap), len(factors)
    tail = np.arange(pool,n)
    touched = set(range(n)) if mode=="full" else set(np.flatnonzero(stage.before_marks))
    kept,heads = set(),[]
    for h in (0,1):
        if mode=="full":
            upper = obs.hi[:pool,h]
            order = np.lexsort((np.arange(pool),-obs.dots[:pool,h]))
        else:
            upper = stage.cap[:,h].copy()
            known = np.flatnonzero(stage.before_marks[:pool])
            upper[known] = obs.hi[known,h]
            order = np.lexsort((np.arange(pool),-upper))
        z = stats(tail,obs.lo[:,h],factors)
        u = sum(map(int,upper))
        us = int(upper.astype(object) @ factors[:pool].astype(object))
        count = 0
        while not pass_test(criterion,z,u,us):
            i = int(order[count])
            u -= int(upper[i])
            us -= int(upper[i])*int(factors[i])
            z.add(obs.lo[i,h],factors[i])
            touched.add(i)
            count += 1
        ids = np.r_[order[:count],tail]
        kept.update(ids)
        words = issued(obs.values[ids],obs.lo[ids,h])
        omitted,rms = obs.original(h,ids,words)
        assert omitted<=u
        if criterion==KINDS[0]:
            assert 39*omitted<=z.a
        else:
            assert rms<=5000000
        heads.append({"pool_retained":count,"order":ids_digest(ids),"FP32_sha256":sha(words.tobytes()),
                      "retained_floor":z.a,"rounding_allowance":z.err,"unopened_upper":u,"dense_omitted":omitted,
                      "dense_RMS_upper_x1e8":rms,"retained_norm":z.s*norm_unit,
                      "retained_norm2":z.s2*norm_unit**2,"rounding_norm":z.es*norm_unit,
                      "unopened_norm_upper":us*norm_unit})
    normB=2*pool if criterion==KINDS[1] else 0
    k,v=256*len(touched),256*len(kept)
    return {"K_rows":len(touched),"K_IDs":ids_digest(sorted(touched)),"V_rows":len(kept),
            "V_IDs":ids_digest(sorted(kept)),"K_B":k,"V_B":v,"norm_B":normB,"heads":heads,
            "cold_B":k+v+normB+(fine_B if mode=="eager" else 0)}


def compact_word(criterion, h, step, purchased, answer, obs, weights, norms, u, us):
    ids,z,mass,nmass = answer
    assert np.all(purchased[ids])
    words = issued(obs.values[ids],weights[ids])
    omitted,rms = obs.original(h,ids,words)
    assert omitted<=mass
    omit = np.ones(len(norms),bool)
    omit[ids] = False
    norm_omitted = int(obs.hi[omit,h].astype(object) @ norms[omit].astype(object))
    assert norm_omitted<=nmass
    if criterion==KINDS[1]:
        assert rms<=5000000
    else:
        assert 39*omitted<=z.a
    out = {"additional_K_probes":step,"source_keys_at_stop":int(purchased.sum()),"retained_rows":len(ids),
           "retained_ID_order_sha256":ids_digest(ids),"FP32_sha256":sha(words.tobytes()),
           "retained_lower_ticks":z.a,"retained_rounding_allowance_ticks":z.err,"unopened_upper_ticks":mass,
           "retained_lower_weight_times_norm":z.s,"retained_lower_weight_times_squared_norm":z.s2,
           "retained_rounding_times_norm":z.es,"unopened_upper_weight_times_norm":nmass,
           "unknown_mass_bound_at_checkpoint":u,"unknown_norm_mass_bound_at_checkpoint":us,
           "dense_omitted_upper_ticks":omitted}
    if criterion==KINDS[1]:
        out["dense_omitted_upper_weight_times_norm"]=norm_omitted
    return out,rms


def one(key,value,query,layer,block_cache):
    n=len(key)
    pool=128*((n-64)//128)
    kg,qg=grid(key),grid(query)
    address=(pool,kg)
    if address not in block_cache:
        # These block bytes precede every reader. Reuse their immutable construction within this audit process only.
        ki=decode(key[:pool],kg)
        blocks=[block_writer(key[s:s+D],ki[s:s+D]) for s in range(0,pool,D)]
        block_cache[address]=(blocks,writer_layout(blocks,grid(key[:pool])),summary_wire(blocks,16))
    blocks,layout,wire=block_cache[address]
    codes,norms,unit=scalar_norms(value)
    q=decode(query,qg)
    oracle=ExpFloors(kg+qg)
    st=open_stage(blocks,16,KeyPort(key,kg,q),oracle,layer,n,False)
    audit=Observer(key,q,qg,kg,value,oracle)
    assert np.array_equal(st.maximum,audit.maximum)
    assert np.all(st.raw_upper >= audit.dots[:pool])
    groups,block_bounds=sum_groups(blocks,q,st,kg+qg,audit,norms)
    total=np.array([sum(b) for b in block_bounds],dtype=object)
    initial=total.copy()
    known=st.source.clone()
    weights=st.floor.copy()
    factors={KINDS[0]:np.zeros(n,dtype="i8"),KINDS[1]:norms}
    seeds={(k,h):stats(st.seed,weights[:,h],factors[k]) for k in KINDS for h in (0,1)}
    full={(k,h):stats(np.flatnonzero(known.seen),weights[:,h],factors[k]) for k in KINDS for h in (0,1)}
    finished,kept={},{}
    checks=[len(blocks),len(blocks)]
    head_hashes=[sha256(),sha256()]
    for step in range(len(st.rank)+1):
        if step:
            row=int(st.rank[step-1])
            assert not known.seen[row]
            known.read(row)
            j=row//D
            sl=slice(j*D,(j+1)*D)
            for h in (0,1):
                weights[row,h]=oracle.floor(int(st.maximum[h])-int(known.dots[row,h]))
                for k in KINDS:
                    full[k,h].add(weights[row,h],factors[k][row])
                if all((k,a,h) in finished for k in KINDS for a in ARMS):
                    continue
                group=groups[h][j]
                # Recompute over all unknown rows of the touched block. The author's operator updates compact fields.
                now=group.evaluate(known.seen[sl],known.dots[sl,h])
                audit_block(group,known.seen[sl],known.dots[sl,h],audit.dots[sl,h],audit.hi[sl,h],norms[sl],now)
                total[h] += now-block_bounds[h][j]
                block_bounds[h][j]=now
                checks[h]+=1
        for h in (0,1):
            if all((k,a,h) in finished for k in KINDS for a in ARMS):
                continue
            transcript(head_hashes[h],total[h])
            for col,arm in enumerate(ARMS):
                for k in KINDS:
                    if (k,arm,h) in finished:
                        continue
                    u=int(total[h,0,col])
                    us=int(total[h,1,col]) if k==KINDS[1] else 0
                    seed,all_z=seeds[k,h],full[k,h]
                    rm=all_z.a+all_z.err-seed.a-seed.err
                    rn=all_z.s+all_z.es-seed.s-seed.es
                    if not (pass_test(k,seed,u+rm,us+rn) or pass_test(k,all_z,u,us)):
                        continue
                    answer=short_prefix(k,st.seed,np.flatnonzero(known.seen),known.dots[:,h],weights[:,h],
                                        factors[k],u,us,seed,all_z)
                    assert answer is not None
                    rec,rms=compact_word(k,h,step,known.seen,answer,audit,weights[:,h],factors[k],u,us)
                    finished[k,arm,h]=(rec,rms)
                    kept[k,arm,h]=answer[0]
        if len(finished)==12:
            break
    assert len(finished)==12
    info={"rows":n,"pool":pool,"grid":kg,"query_grid":qg,"fine_B":layout["best_B"],"fine_sha256":layout["best_sha256"],
          "fine_format":layout["best"],"spectral_sha256":sha(wire),"spectral_B":len(wire),
          "norm_wire_sha256":sha(codes[:pool].tobytes()),"norm_unit":unit,
          "initial_selected_K_bitmap_hex":np.packbits(st.source.seen,bitorder="little").tobytes().hex(),
          "initial_K_rows":int(st.source.seen.sum()),"initial_K_IDs":ids_digest(np.flatnonzero(st.source.seen)),
          "initial_V_rows":len(st.seed),"initial_V_IDs":ids_digest(st.seed),"rank_count":len(st.rank),
          "rank_sha256":ids_digest(st.rank),"maxima":st.maximum.tolist(),
          "opening_order":list(st.open_order),"paid_fine_lines":int(st.refined.sum()),
          "second_pass_blocks_by_head":[[j for j,b in enumerate(g) if b.Q0] for g in groups],
          "expanded_nonzero_digit_refs_by_head":[sum(b.digit_refs for b in g) for g in groups],
          "block_head_evaluations_including_initial":checks,"head_checkpoint_transcript_sha256":[x.hexdigest() for x in head_hashes],
          "compact":[],"controls":{}}
    for k in KINDS:
        factor=factors[k]
        for j,arm in enumerate(ARMS):
            heads=[finished[k,arm,h] for h in (0,1)]
            steps=[h[0]["additional_K_probes"] for h in heads]
            k_ids=np.union1d(np.flatnonzero(st.source.seen),st.rank[:max(steps)])
            v_ids=np.union1d(kept[k,arm,0],kept[k,arm,1])
            assert np.all(known.seen[k_ids])
            gaps=set()
            for h in (0,1):
                m=int(st.maximum[h])
                gaps.update(m-int(s) for s in st.raw_upper[:,h])
                gaps.update(m-int(s) for s in known.dots[k_ids,h])
            bill={"globally_packed_fine_index_B":layout["best_B"],"spectral_summary_B":len(wire) if j else 0,
                  "value_norm_metadata_B":2*pool if k==KINDS[1] else 0,"original_K_B":256*len(k_ids),
                  "original_V_B":256*len(v_ids),"external_tape_B":0}
            info["compact"].append({"criterion":k,"arm":arm,"charged_sources":bill,"cold_source_index_B":sum(bill.values()),
                "bought_K_ID_sha256":ids_digest(k_ids),"retained_ID_union_sha256":ids_digest(v_ids),
                "postdecision_original_K_words_in_ID_order_sha256":sha(key[k_ids].tobytes()),
                "postdecision_original_V_words_in_ID_order_sha256":sha(value[v_ids].tobytes()),
                "bought_original_K_rows":len(k_ids),"bought_original_V_rows":len(v_ids),"expected_native_exp_cache_entries":len(gaps),
                "norm_common_divisor":unit if k==KINDS[1] else None,
                "initial_unopened_bounds_by_head":[[int(initial[h,0,j]),int(initial[h,1,j]) if k==KINDS[1] else 0] for h in (0,1)],
                "head_results":[h[0] for h in heads],"independent_dense_RMS_upper_x1e8":[h[1] for h in heads]})
        info["controls"][k]={mode:compare_reader(mode,k,st,audit,factor,unit,layout["best_B"]) for mode in ("full","eager")}
    return info


def run(layer,digest,work):
    m=manifest(digest)
    source=arrays(m,layer)
    cache={}
    results=[]
    for j,pos in enumerate(POSITIONS):
        n=pos+1
        result=one(source["key_words"][:n],source["value_words"][:n],source["query_words"][j],layer,cache)
        results.append(result)
        if work:
            write(work/f"check-{layer:02}-{n}.json",result)
        ExpFloors.factor.cache_clear()
        gc.collect()
        print(f"Layer {layer}, {n}: six compact, two full and two eager head-pair decisions verified",flush=True)
    return {"layer":layer,"capture_manifest_sha256":digest,"layer_sha256":file_hash(CAP/f"layer-{layer:02}.npz"),"calls":results}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("layer",type=int,choices=(0,13,27))
    p.add_argument("manifest_sha256")
    p.add_argument("--checkpoints",type=Path)
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    write(a.output or HERE/f"decisions-{a.layer:02}.json",run(a.layer,a.manifest_sha256,a.checkpoints))
