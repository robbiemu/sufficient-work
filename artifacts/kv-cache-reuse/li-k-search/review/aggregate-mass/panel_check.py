"""Reconstruct the two frozen operators from original words without subject implementation imports."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from arithmetic import (D, I64, ROW, T, ExpFloors, block_writer, decode, digest, grid, ids_digest,
                        issued, scalar_norms, sequential, summary_wire, upward, writer_layout)
from reader import AggregateBlock, KINDS, KeyPort, Observer, Sum, caps, open_stage, pass_test, short_prefix, stats, verify_answer


def load(path):
    return json.loads(path.read_text())


def opening(subject, stage, geometry, bins):
    store = stage.source
    price = geometry["best_B"] if bins==16 else geometry["prefix_high_B"]+D*int(stage.refined.sum())
    assert subject["base_code_B"]==price
    assert subject["base_wire_sha256"]==geometry["best_sha256" if bins==16 else "lazy_sha256"]
    assert (subject["initial_K"],subject["initial_V"],subject["fine_lines"])==(
        int(store.seen.sum()),len(stage.seed),int(stage.refined.sum()))
    assert subject["actual_max_dot"]==stage.maximum.tolist()
    assert subject["external_tape_B"]==stage.tape_B and subject["external_tape_wire_sha256"]==stage.tape_sha
    assert subject["initial_K_ID_sha256"]==ids_digest(np.flatnonzero(store.seen))
    assert subject["pool_hit_IDs"]==stage.seed[stage.seed<len(stage.cap)].tolist()
    for record,(keys,lines,sha) in zip(subject["max_search"],stage.open_order):
        assert (record["new_pool_keys"],record["new_low_lines"],record["source_open_order_sha256"])==(keys,lines,sha)
    return price


def ledger(stage, stop, retention, norm_B, moment_B, code_B, subject):
    acquired = set(np.flatnonzero(stage.source.seen))|set(stage.rank[:stop])
    selected = set().union(*map(set,retention))
    assert subject["bought_K_ID_sha256"]==ids_digest(sorted(acquired))
    assert subject["bought_V_ID_sha256"]==ids_digest(sorted(selected))
    fields = {"base_code_B":code_B,"moment_B":moment_B,"original_K_B":ROW*len(acquired),
              "original_V_B":ROW*len(selected),"value_norm_B":norm_B}
    if "charged_source_index" in subject:
        assert subject["charged_source_index"]==fields
    else:
        other = dict(subject["charged"])
        other["value_norm_B"] = other.pop("optional_norm_B")
        assert other.pop("external_tape_B")==stage.tape_B and other==fields
    charged = sum(fields.values())+stage.tape_B
    assert charged==subject["cold_including_external_tape_B"]
    return charged


def prefix_report(kind,seed,store,weights,norms,u,us,h,seed_z,all_z):
    z = seed_z
    initial = (u+all_z.a+all_z.err-z.a-z.err, us+all_z.s+all_z.es-z.s-z.es)
    seed_pass = pass_test(kind,z,*initial)
    if seed_pass or pass_test(kind,all_z,u,us):
        obtained = short_prefix(kind,seed,np.flatnonzero(store.seen),store.dots[:,h],weights,norms,u,us,
                                seed_z=seed_z,all_z=all_z)
        assert obtained is not None
    else:
        obtained = None
    return obtained,(z.a,initial[0],initial[1],seed_pass)


def group_tables(blocks,bins,stage,q,exp,observer):
    f = 512*bins
    oracle = ExpFloors(exp-(f.bit_length()-1))
    out = [[],[]]
    for g,b in enumerate(blocks):
        sl = slice(g*D,(g+1)*D)
        for h in range(2):
            grp = AggregateBlock(b,bins,q[h],stage.maximum[h],stage.raw_upper[sl,h],oracle,stage.cap[sl,h])
            # Offline audit. No true unpurchased dots are passed to unknown().
            actual = sum((grp.F*int(t)-int(p))**2 for t,p in zip(observer.dots[sl,h],grp.proxy))
            assert actual <= grp.energy
            out[h].append(grp)
    return out


def criterion_record(subject, head, count, answer, store, weights, norms, observer, kind):
    return verify_answer(subject["heads"][head],kind,head,count,answer,store.seen,store,weights,norms,observer)


def primary(arm,stage,groups,observer,oracle,norms,code_B,mom_B):
    start = np.flatnonzero(stage.source.seen)
    p = len(stage.cap)
    n = len(norms)
    candidate = stage.source.clone()
    weights = stage.floor.copy()
    checkpoints = sorted({0,len(stage.rank),*(min(len(stage.rank),upward(p,k)) for k in (256,128,64,32,16,8,4,2))})
    prev = 0
    all_ans, heads = {},{}
    tested = 0
    table_reads = [0,0]
    initial = {k:[] for k in KINDS}
    steps = []
    seed_z = [stats(stage.seed,weights[:,h],norms) for h in range(2)]
    for pos,count in enumerate(checkpoints):
        if len(heads)==8:
            break
        new = stage.rank[prev:count]
        prev = count
        candidate.read(new)
        if len(new):
            weights[new] = caps(oracle,stage.maximum,candidate.dots[new])[0]
        record = arm["stages"][pos]
        assert record["additional_K_probes"]==count and record["unprobed_K"]==n-int(candidate.seen.sum())
        for h in (0,1):
            remaining = [(kind,a) for kind in KINDS for a in ("cap","moment") if (kind,a,h) not in heads]
            assert bool(remaining)==(record["heads"][h] is not None)
            if not remaining:
                continue
            table_reads[h] += (p-int(candidate.seen[:p].sum()))*34*8
            powers = (0,1,2) if count==0 else (0,1)
            totals = [[0,0] for _ in powers]
            for g,G in enumerate(groups[h]):
                sl = slice(g*D,(g+1)*D)
                bounds = G.unknown(candidate.seen[sl],candidate.dots[sl,h],norms[sl],powers)
                for j,(cap,moment) in enumerate(bounds):
                    totals[j][0]+=cap
                    totals[j][1]+=moment
                tested+=1
            claim = record["heads"][h]
            for j,(c,m) in enumerate(totals):
                assert (c,m)==(claim["cap_upper"][j],claim["moment_upper"][j]),(p,h,j,count,c-claim["cap_upper"][j],m-claim["moment_upper"][j])
                unknown = np.flatnonzero(~candidate.seen[:p])
                actual = sum(int(observer.hi[i,h])*(int(norms[i])**j) for i in unknown)
                assert actual<=m<=c
            all_z = stats(np.flatnonzero(candidate.seen),weights[:,h],norms)
            for kind,method in remaining:
                col = int(method=="moment")
                u,us = totals[0][col],totals[1][col]
                answer, first = prefix_report(kind,stage.seed,candidate,weights[:,h],norms,u,us,h,seed_z[h],all_z)
                if count==0:
                    r = arm["initial_frozen_set_tests"][f"{kind}/{method}/{h}"]
                    assert (r["retained_lower_ticks"],r["unopened_upper_ticks"],r["passes"])==(first[0],first[1],first[3])
                    if kind==KINDS[1]:
                        assert r["unopened_weight_times_norm_upper"]==first[2]
                    if method=="moment":
                        initial[kind].append(first[3])
                if answer is not None:
                    subject = arm["closures"][kind][method]
                    heads[kind,method,h] = criterion_record(subject,h,count,answer,candidate,weights[:,h],norms,observer,kind)
                    if method=="moment":
                        assert subject["heads"][h]["materialized_knot_table_active_row_reads_B"]==table_reads[h]
                        heads[kind,method,h]["active_typed_array_reads_B"]=table_reads[h]
                    all_ans[kind,method,h] = answer[0]
        steps.append(count)
    assert len(heads)==8 and len(steps)==len(arm["stages"])
    results = {}
    for kind in KINDS:
        results[kind] = {}
        for method in ("cap","moment"):
            hs = [heads[kind,method,h] for h in (0,1)]
            subject = arm["closures"][kind][method]
            bill = ledger(stage,max(h["probe"] for h in hs),[all_ans[kind,method,h] for h in (0,1)],
                          2*p if kind==KINDS[1] else 0,mom_B if method=="moment" else 0,code_B,subject)
            results[kind][method] = {"cold_B":bill,"heads":hs,
                "shared_K_rows":len(start)+max(h["probe"] for h in hs),
                "shared_V_rows":len(set(all_ans[kind,method,0])|set(all_ans[kind,method,1]))}
    return {"checkpoint_group_head_checks":tested,"checkpoints":steps,"initial_seed_pass":initial,"results":results}


def sensitivity(mode,stage,groups,observer,oracle,norms,code_B,mom_B):
    p = len(stage.cap)
    candidate = stage.source.clone()
    weights = stage.floor.copy()
    marked = mode["mark_stage"]
    methods = ("cap",) if marked else ("cap","moment")
    hs,ids = {},{}
    seed_z = [stats(stage.seed,weights[:,h],norms) for h in (0,1)]
    all_z = [stats(np.flatnonzero(candidate.seen),weights[:,h],norms) for h in (0,1)]
    now = np.flatnonzero(~candidate.seen[:p])
    direct = [[sum(map(int,stage.cap[now,h])),sum(int(stage.cap[i,h])*int(norms[i]) for i in now)] for h in (0,1)]
    field = [[],[]]
    ag = [[0,0],[0,0]]
    touched = [0,0]
    table_reads = [len(now)*34*8]*2
    if not marked:
        for h in (0,1):
            for g,G in enumerate(groups[h]):
                sl = slice(g*D,(g+1)*D)
                x = [b[1] for b in G.unknown(candidate.seen[sl],candidate.dots[sl,h],norms[sl])]
                field[h].append(x)
                for j in (0,1):
                    ag[h][j]+=x[j]
                touched[h]+=1
    for step in range(len(stage.rank)+1):
        if step:
            i = int(stage.rank[step-1])
            candidate.read(i)
            for h in (0,1):
                lo = oracle.floor(int(stage.maximum[h])-int(candidate.dots[i,h]))
                weights[i,h]=lo
                all_z[h].add(lo,norms[i])
                u = int(stage.cap[i,h])
                direct[h][0]-=u
                direct[h][1]-=u*int(norms[i])
                if not marked and any(("moment",k,h) not in hs for k in KINDS):
                    g = i//D
                    sl = slice(g*D,(g+1)*D)
                    new = [b[1] for b in groups[h][g].unknown(candidate.seen[sl],candidate.dots[sl,h],norms[sl])]
                    for j in (0,1):
                        ag[h][j]+=new[j]-field[h][g][j]
                    field[h][g]=new
                    touched[h]+=1
                    table_reads[h] += (D-int(candidate.seen[sl].sum()))*34*8
        for h in (0,1):
            for method in methods:
                u,us = (direct if method=="cap" else ag)[h]
                for kind in KINDS:
                    key = (method,kind,h)
                    if key in hs:
                        continue
                    answer,_ = prefix_report(kind,stage.seed,candidate,weights[:,h],norms,u,us,h,seed_z[h],all_z[h])
                    if answer is not None:
                        subject = mode["results"][method][kind]
                        hs[key] = criterion_record(subject,h,step,answer,candidate,weights[:,h],norms,observer,kind)
                        if method=="moment":
                            assert subject["heads"][h]["group_bounds_recomputed"]==touched[h]
                            assert subject["heads"][h]["materialized_knot_table_active_row_reads_B"]==table_reads[h]
                            hs[key]["active_typed_array_reads_B"]=table_reads[h]
                        ids[key] = answer[0]
        if len(hs)==4*len(methods):
            break
    results = {kind:{} for kind in KINDS}
    for kind in KINDS:
        for method in methods:
            title = ("marked_" if marked else "unmarked_")+method
            per = [hs[method,kind,h] for h in (0,1)]
            bill = ledger(stage,max(r["probe"] for r in per),[ids[method,kind,h] for h in (0,1)],
                          2*p if kind==KINDS[1] else 0,mom_B if method=="moment" else 0,code_B,mode["results"][method][kind])
            results[kind][title]={"cold_B":bill,"heads":per,
                    "shared_K_rows":int(stage.source.seen.sum())+max(h["probe"] for h in per),
                    "shared_V_rows":len(set(ids[method,kind,0])|set(ids[method,kind,1]))}
    return results


def comparator(mode,kind,st,obs,norms,code_B,rawK,packK):
    p = len(st.cap)
    n = len(norms)
    tail = np.arange(p,n)
    touched = set(np.flatnonzero(st.before_marks))
    retained = set()
    if mode=="full":
        touched = set(range(n))
    for h in (0,1):
        if mode=="full":
            charges = obs.hi[:p,h]
            order = np.lexsort((np.arange(p),-obs.dots[:p,h]))
        else:
            charges = st.cap[:,h].copy()
            already = np.flatnonzero(st.before_marks[:p])
            charges[already]=obs.hi[already,h]
            order = np.lexsort((np.arange(p),-charges))
        z = stats(tail,obs.lo[:,h],norms)
        u = sum(map(int,charges))
        us = sum(int(a)*int(b) for a,b in zip(charges,norms))
        j = 0
        while not pass_test(kind,z,u,us):
            i = int(order[j])
            j+=1
            c = int(charges[i])
            u-=c
            us-=c*int(norms[i])
            z.add(obs.lo[i,h],norms[i])
            touched.add(i)
        retained.update(tail)
        retained.update(order[:j])
    vb = len(retained)*ROW+(2*p if kind==KINDS[1] else 0)
    if mode=="full":
        return {"raw_allK_select_V_B":rawK+vb,"compressed_allK_select_V_B":packK+vb}
    return {"frozen_eager_4bit_B":code_B+len(touched)*ROW+vb}


def writer_charges(call,blocks,layout):
    g=len(blocks)
    rwire=upward(2*g,D)*D
    for arm in call["arms"]:
        w=arm["writer_extra"]
        assert w["radius_resident_B"]==rwire and w["radius_line_writes_B"]==g*D and w["prior_radius_line_reads_B"]==g*D-rwire
        assert w["extra_publish_and_RMW_B"]==256*g+(2*g*D-rwire)+(2*g+1)*D
        assert w["extra_original_K_reads_given_common_seal_buffer_B"]==0 and w["shared_original_K_input_at_seals_B"]==g*D*ROW
        assert arm["scratch_account"]["materialized_two_head_cap_base_jump_arrays_B"]==2*g*D*34*8
    w=call["base_writer"]
    assert (w["occupied_index_B"],w["reserved_index_B"])==(layout["occupied_B"],D+layout["directory_B"]+g*8704)
    assert w["raw_K_refetched_at_seals_B"]==g*D*ROW and w["packet_body_writes_B"]==layout["high_B"]+g*4096
    assert w["directory_line_writes_B"]==g*D and w["directory_prior_line_reads_B"]==g*D-layout["directory_B"]
    assert call["optional_norm_writer"]=={"immutable_publish_B":2*g*D,"original_V_at_seals_B":g*D*ROW}
    assert call["fixed_Q_B"]==512 and call["fixed_FP32_answer_B"]==1024


def run_layer(capture, receipts, layer, manifest, calls):
    assert digest((capture/"manifest.json").read_bytes())==manifest
    meta=load(capture/"manifest.json")
    name=f"layer-{layer:02}.npz"
    actual=digest((capture/name).read_bytes())
    assert actual==meta["captures"][name]["file_sha256"]
    with np.load(capture/name,allow_pickle=False) as file:
        arrays={k:file[k] for k in file.files}
    for name0,w in arrays.items():
        assert digest(w.tobytes())==meta["captures"][name]["arrays"][name0]["sha256"]
    primary_data=load(receipts/f"receipt-{layer:02}.json")
    extra_data=load(receipts/f"incremental-{layer:02}.json")
    assert primary_data["capture_sha256"]==extra_data["capture_sha256"]==actual
    assert primary_data["capture_manifest_sha256"]==manifest
    assert arrays["query_positions"].tolist()==[4096,4097,16384,16385]
    results=[]
    for j,position in enumerate(arrays["query_positions"]):
        n=int(position)+1
        if calls and n not in calls:
            continue
        p=D*((n-64)//D)
        orig=primary_data["calls"][j]
        additional=extra_data["calls"][j]
        assert orig["rows"]==additional["rows"]==n and orig["pool"]==p
        kw=arrays["key_words"][:n]
        vw=arrays["value_words"][:n]
        qw=arrays["query_words"][j]
        kg,qe=grid(kw),grid(qw)
        # Prefix geometry supplies a running grid; tail contributes its purchased BF16 words.
        assert min(grid(kw[:p]),grid(kw[p:]))==kg
        q=decode(qw,qe)
        ki=decode(kw,kg)
        blocks=[block_writer(kw[t:t+D],ki[t:t+D]) for t in range(0,p,D)]
        layout=writer_layout(blocks,grid(kw[:p]))
        writer_charges(orig,blocks,layout)
        codes,norms,nunit=scalar_norms(vw)
        oracle=ExpFloors(kg+qe)
        observer=Observer(kw,q,qe,kg,vw,oracle)
        out={"rows":n,"pool":p,"cells":{},"controls":{},"sensitivity":{}}
        summaries={}
        for arm in orig["arms"]:
            b=arm["cells"]
            wire=summary_wire(blocks,b)
            assert len(wire)==arm["moment_wire"]["B"] and digest(wire)==arm["moment_wire"]["sha256"]
            assert arm["value_norm_wire_sha256"]==digest(codes[:p].tobytes()) and arm["value_norm_common_divisor_of_2_neg140_units"]==nunit
            st=open_stage(blocks,b,KeyPort(kw,kg,q),oracle,layer,n,True)
            assert np.array_equal(st.maximum,observer.maximum)
            price=opening(arm["opening"],st,layout,b)
            gs=group_tables(blocks,b,st,q,kg+qe,observer)
            out["cells"][str(b)]=primary(arm,st,gs,observer,oracle,norms,price,len(wire))
            omit=np.ones(n,dtype=bool)
            omit[st.seed]=False
            dense_seed=[]
            for h in (0,1):
                unknown=[sum(map(int,w[omit,h])) for w in (observer.lo,observer.hi)]
                retained=[sum(map(int,w[~omit,h])) for w in (observer.lo,observer.hi)]
                assert arm["initial_dense_observer"][h]=={"omitted_ticks":unknown,"retained_ticks":retained}
                passes=(39*unknown[1]<=retained[0])
                fails=(39*unknown[0]>retained[1])
                assert passes!=fails
                dense_seed.append(passes)
            out["cells"][str(b)]["actual_seed_mass_pass"]=dense_seed
            if b==16:
                fine_stage,fine_groups=st,gs
                fine_price,fine_mom=price,len(wire)
            summaries[b]=digest(wire)
        sf=sequential(kw.astype("<u2").tobytes())
        for kind in KINDS:
            ctl=comparator("full",kind,fine_stage,observer,norms,fine_price,n*ROW,len(sf))
            ctl.update(comparator("eager",kind,fine_stage,observer,norms,fine_price,n*ROW,len(sf)))
            for subject in orig["arms"]:
                for typ in ("cap","moment"):
                    assert subject["closures"][kind][typ]["controls"]==ctl
            out["controls"][kind]=ctl
        out["sensitivity"]={k:{} for k in KINDS}
        for md in additional["modes"]:
            st=fine_stage if md["mark_stage"] else open_stage(blocks,16,KeyPort(kw,kg,q),oracle,layer,n,False)
            assert opening(md["opening"],st,layout,16)==fine_price
            per=sensitivity(md,st,fine_groups,observer,oracle,norms,fine_price,fine_mom)
            for kind in KINDS:
                out["sensitivity"][kind].update(per[kind])
                for v in md["results"].values():
                    assert v[kind]["controls"]==out["controls"][kind]
        out["summary_wire_sha256"]=summaries
        results.append(out)
        print(f"verified original words and all criteria: layer {layer}, {n} rows",flush=True)
    return {"manifest_sha256":manifest,"layer_sha256":actual,"layer":layer,"calls":results}


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("--capture",type=Path,required=True)
    a.add_argument("--receipts",type=Path,required=True)
    a.add_argument("--manifest",required=True)
    a.add_argument("--layer",type=int,choices=(0,13,27),required=True)
    a.add_argument("--call",type=int,nargs="*",default=[])
    a.add_argument("--output",type=Path,required=True)
    args=a.parse_args()
    data=run_layer(args.capture,args.receipts,args.layer,args.manifest,args.call)
    args.output.write_text(json.dumps(data,indent=2,sort_keys=True)+"\n")
