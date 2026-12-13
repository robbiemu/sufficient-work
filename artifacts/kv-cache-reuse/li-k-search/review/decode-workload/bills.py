"""Independent closed-form cost reconstruction from restored frames, exact issuer decisions and causal seal geometry."""
import argparse
from pathlib import Path

from sources import ARMS, HERE, KINDS, LAYERS, POSITIONS, SUBJECT, file_hash, read, write

COMPACT = set(ARMS)
METHODS = (*ARMS,"fine_eager","raw_K","append_complete_blocks","append_frozen_pool","whole_prefix_seven","whole_prefix_native")
CONTROLS = ("cap",)+METHODS[3:]
PHASES = {"early_two":(0,2),"long_sixteen":(2,18),"all_eighteen":(0,18)}
SCHEDULES = ("requested_pools","every_fine_seal")


def comparisons(totals):
    output={}
    for arm in ARMS:
        margins={m:totals[m]-totals[arm] for m in CONTROLS if m!=arm}
        output[arm]={"savings_relative_to_control_B":margins,"strictly_beats_every_control":all(v>0 for v in margins.values()),
                     "margin_vs_lowest_control_B":min(margins.values())}
    return output


def cold(dec, backing, j, kind):
    d=dec["calls"][j]
    b=backing["calls"][j]
    n=d["rows"]
    supply={a["arm"]:sum(a["charged_sources"].values()) for a in d["compact"] if a["criterion"]==kind}
    eager,full=d["controls"][kind]["eager"],d["controls"][kind]["full"]
    extra=256*full["V_rows"]+(2*d["pool"] if kind==KINDS[1] else 0)
    supply.update(fine_eager=d["fine_B"]+256*(eager["K_rows"]+eager["V_rows"])+eager["norm_B"],
                  raw_K=256*n+extra,whole_prefix_seven=b["whole_prefix_seven"]["winner"]["frame_B"]+extra,
                  whole_prefix_native=b["native_prefix"]["selected_B"]+extra)
    for m in ("append_complete_blocks","append_frozen_pool"):
        g=n//128 if m=="append_complete_blocks" else (n-64)//128
        extent=backing["blocks"][g-1]["end_byte"]
        # One root line, a cumulative uint64 per sealed block, every selected frame and all unsealed words.
        supply[m]=128+128*((g+15)//16)+extent+256*(n-128*g)+extra
        assert supply[m]-extra==b[m]["cold_K_B"]
    return supply


def writer(b, start, stop, kind, dom, schedule):
    prefix=b["calls"][start:stop]
    ns=[c["rows"] for c in prefix]
    p=(ns[-1]-64)//128
    fields={}
    if kind==KINDS[1]:
        fields["original_V_read_for_sealed_norms_B"]=32768*p
        fields["immutable_norm_writes_B"]=256*p
    if dom in COMPACT or dom=="fine_eager":
        fields.update(raw_original_K_at_fine_seals_B=32768*p,raw_fine_immutable_writes_B=8704*p,
                      fine_descriptor_prior_reads_B=128*p,fine_descriptor_writes_including_initial_B=128*(p+1))
        snapshots=sorted(set((n-64)//128 for n in ns)) if schedule=="requested_pools" else range(1,p+1)
        fields["global_raw_fine_snapshot_reads_B"]=sum(128+8704*s for s in snapshots)
        fields["global_selected_fine_snapshot_writes_B"]=sum(b["fine_snapshots"][s-1]["global_snapshot_write_B"] for s in snapshots)
        if dom in ("chord","quadratic"):
            lines=(p+63)//64
            fields.update(spectral_immutable_mean_writes_B=256*p,spectral_radius_line_writes_B=128*p,
                          spectral_prior_radius_line_reads_B=128*(p-lines),
                          spectral_descriptor_writes_including_initial_B=128*(p+1),spectral_descriptor_prior_reads_B=128*p)
    elif dom.startswith("append_"):
        g=ns[-1]//128 if dom=="append_complete_blocks" else p
        lines=(g+15)//16
        selected=b["blocks"][:g]
        end=sum(row["winner"]["frame_B"] for row in selected)
        assert end==selected[-1]["end_byte"]
        fields.update(block_archive_initial_descriptor_write_B=128,block_archive_original_K_refetch_B=32768*g,
                      block_archive_frame_write_B=end,block_archive_descriptor_prior_read_B=128*g,
                      block_archive_descriptor_write_B=128*g,block_archive_directory_line_write_B=128*g,
                      block_archive_directory_prior_line_read_B=128*(g-lines))
    elif dom.startswith("whole_prefix"):
        fields["whole_prefix_original_K_reads_B"]=sum(256*n for n in ns)
        fields["whole_prefix_selected_frame_writes_B"]=sum(
            c["whole_prefix_seven"]["winner"]["frame_B"] if dom=="whole_prefix_seven" else c["native_prefix"]["selected_B"] for c in prefix)
    else:
        assert dom=="raw_K"
    return fields


def phase_sum(dec,back,start,stop,kind,schedule):
    rows=[cold(dec,back,j,kind) for j in range(start,stop)]
    ingest=512*(POSITIONS[stop-1]+1)
    fixed=1536*(stop-start)
    result={}
    for dom in METHODS:
        build=writer(back,start,stop,kind,dom,schedule)
        build_B=sum(build.values())
        paid=sum(r[dom] for r in rows)
        result[dom]={"build_ledger":build,"build_B":build_B,"cold_sum_B":paid,"build_plus_cold_B":build_B+paid,
                     "with_common_ingress_and_Q_output_B":build_B+paid+ingest+fixed}
    return result,ingest,fixed


def run(author=None):
    by_layer={l:(read(HERE/f"decisions-{l:02}.json"),read(HERE/f"backing-{l:02}.json")) for l in LAYERS}
    rec=read(HERE/"reconciliation.json") if (HERE/"reconciliation.json").exists() else None
    if author:
        assert rec is not None
        prior=read(author)
        assert prior["policy_sha256"]==file_hash(SUBJECT/"policy.sha256")
        per={(r["layer"],r["position"],r["criterion"]):r for r in prior["per_call"]}
        p_groups={(r["phase"],r["layer"],r["criterion"],r["fine_publication"]):r for r in prior["lifecycle"]}
        p_combined={(r["phase"],r["criterion"],r["fine_publication"]):r for r in prior["sum_fixed_method_over_three_layers"]}
        p_cold={(r["phase"],r["layer"],r["criterion"]):r for r in prior["cold_summary"]}
        p_curve={(r["layer"],r["criterion"]):r for r in prior["long_prefix_trajectory"]}
        assert (len(per),len(p_groups),len(p_combined),len(p_cold),len(p_curve))==(108,36,12,24,6)
    checks={}
    for layer,(dec,back) in by_layer.items():
        for j,pos in enumerate(POSITIONS):
            for k in KINDS:
                a=cold(dec,back,j,k)
                checks[layer,j,k]=a
                if author:
                    r=per[layer,pos,k]
                    assert a==r["cold_source_index_B"] and r["comparisons"]==comparisons(a)
                    rc=next(x for x in rec["layers"] if x["layer"]==layer)["calls"][j]
                    for x in [c for c in rc["compact"] if c["criterion"]==k]:
                        assert r["scratch"][x["arm"]]=={"named_common_buffers_B":x["common_named_B"],
                           "materialized_private_logical_accesses_B":x["private_logical_B"],"private_peak_payload_upper_B":x["private_peak_B"]}
    phases_out,curves_out=[],[]
    for phase,(start,stop) in PHASES.items():
        for k in KINDS:
            for scope in (*LAYERS,"all_three_layers"):
                rows=[checks[l,j,k] for l in LAYERS if scope in (l,"all_three_layers") for j in range(start,stop)]
                sums={m:sum(r[m] for r in rows) for m in METHODS}
                cc={"phase":phase,"layer":scope,"criterion":k,"n":len(rows),"cold_sum_B":sums,
                   "comparisons_of_fixed_sums":comparisons(sums),"calls_strictly_beating_all_controls":{
                     a:sum(comparisons(r)[a]["strictly_beats_every_control"] for r in rows) for a in ARMS}}
                if author:
                    assert p_cold[phase,scope,k]==cc
            for sched in SCHEDULES:
                out=[]
                for layer,(dec,back) in by_layer.items():
                    methods,ingress,qout=phase_sum(dec,back,start,stop,k,sched)
                    v={m:methods[m]["build_plus_cold_B"] for m in METHODS}
                    parts={"phase":phase,"layer":layer,"criterion":k,"fine_publication":sched,"count":stop-start,
                         "common_original_KV_ingress_B":ingress,"common_query_plus_output_B":qout,
                         "methods":methods,"comparisons":comparisons(v)}
                    if author:
                        assert parts==p_groups[phase,layer,k,sched],(phase,layer,k,sched)
                    out.append(parts)
                combined={m:{field:sum(row["methods"][m][field] for row in out) for field in
                                ("build_B","cold_sum_B","build_plus_cold_B","with_common_ingress_and_Q_output_B")} for m in METHODS}
                combined_row={"phase":phase,"criterion":k,"fine_publication":sched,"methods":combined,
                      "common_original_KV_ingress_B":sum(row["common_original_KV_ingress_B"] for row in out),
                      "common_query_plus_output_B":sum(row["common_query_plus_output_B"] for row in out),
                      "comparisons":comparisons({m:combined[m]["build_plus_cold_B"] for m in METHODS})}
                if author:
                    assert p_combined[phase,k,sched]==combined_row
                phases_out.append({"phase":phase,"criterion":k,"schedule":sched,"layers":out,"all_three":combined_row})
    for layer,(dec,back) in by_layer.items():
        for k in KINDS:
            path=[]
            for j in range(1,17):
                methods,_,_=phase_sum(dec,back,2,2+j,k,"requested_pools")
                t={m:v["build_plus_cold_B"] for m,v in methods.items()}
                path.append({"count":j,"build_plus_observed_cold_B":t,"comparisons":comparisons(t)})
            line={"layer":layer,"criterion":k,"cumulative":path}
            if author:
                assert p_curve[layer,k]==line
            curves_out.append(line)
    return {"author_account_sha256":file_hash(author) if author else None,"recomputed_every_comparison":bool(author),
            "per_call_rows":len(checks),"per_call_method_costs":len(checks)*len(METHODS),"periods":phases_out,"trajectories":curves_out}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--author-accounting",type=Path)
    p.add_argument("--output",type=Path,default=HERE/"accounting.json")
    a=p.parse_args()
    write(a.output,run(a.author_accounting))
