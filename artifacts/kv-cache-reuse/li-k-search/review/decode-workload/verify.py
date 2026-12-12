"""Verify sealed manifests, both public CSVs, causal input overlap, sample limits and the complete review bundle."""
import argparse
import csv
from datetime import datetime
from fractions import Fraction
from pathlib import Path

from bills import CONTROLS, METHODS, PHASES, SCHEDULES, cold, comparisons
from sources import ARMS, CAP, HERE, KINDS, LAYERS, POSITIONS, REGISTERED, SEARCH, SUBJECT, file_hash, manifest, read, write

REPO=SEARCH.parents[2]
CAPTURE="8b16d2e291fb81ec6e10e9b795b9ab45882dd073ce3962b88758b3e58aff5913"
SEALS={
   "author_FINAL":"038512e74c946b5d9bf1f782bdeebfaaa3467443753ec2c7c282a4ca9cc5cd8f",
   "author_evidence":"cc8d61a542ef959d938d22970ed655ddc793bbb9ecfd214805445c70526e05a6",
   "author_summary":"9344e86f41e150653eae5d0155a89b9b55cb6da6e3b634766160be34137522fc",
   "prior_compact_review":"93ef0a0d40fccea38bcb741a41a577cab503e5aa45cc76423834a8a3685acbfd",
   "prior_full_codec_review":"8aba880a40a60c15267ac00bc1c3805fa9e409ce3b6ad293f0d1902392f770cf",
   "prior_aggregate_reader_review":"91e4e9c62ff3a59eb63357c24537a1c26f71889fb8051d79f30e35a10b477088",
}


def sums(name,base,expected=None):
    if expected:
        assert file_hash(name)==expected,(name,file_hash(name),expected)
    out={}
    for record in name.read_text().splitlines():
        checksum,loc=record.split(maxsplit=1)
        assert loc not in out and file_hash(base/loc)==checksum,(name,loc)
        out[loc]=checksum
    return len(out)


def csv_export(decisions,backing,acc):
    observed=set()
    with (SUBJECT/"calls.csv").open(newline="") as s:
        for r in csv.DictReader(s):
            l,p,k=int(r["layer"]),int(r["zero_based_position"]),r["criterion"]
            assert r["span"]==("early" if p<16384 else "consecutive_long") and int(r["rows"])==p+1
            assert (l,p,k) not in observed
            observed.add((l,p,k))
            costs=cold(decisions[l],backing[l],POSITIONS.index(p),k)
            assert all(int(r[m])==costs[m] for m in METHODS)
    assert len(observed)==108
    rows={}
    for group in acc["periods"]:
        for r in [*group["layers"],dict(group["all_three"],layer="all_three_layers")]:
            for method,m in r["methods"].items():
                rows[str(r["layer"]),r["phase"],r["criterion"],r["fine_publication"],method]=(
                    m["build_B"],m["cold_sum_B"],m["build_plus_cold_B"],r["common_original_KV_ingress_B"],
                    r["common_query_plus_output_B"],m["with_common_ingress_and_Q_output_B"])
    assert len(rows)==432
    n=0
    with (SUBJECT/"lifecycle.csv").open(newline="") as s:
        for r in csv.DictReader(s):
            key=tuple(r[c] for c in ("layer","span","criterion","fine_publication","method"))
            values=tuple(int(r[c]) for c in ("build_B","cold_sum_B","build_plus_cold_B","common_original_KV_ingress_B",
                         "common_query_and_output_B","with_common_ingress_and_Q_output_B"))
            assert rows.pop(key)==values
            n+=1
    assert not rows and n==432
    return {"per_call_csv_rows":len(observed),"lifecycle_csv_rows":n}


def run():
    manifest(CAPTURE)
    verified={}
    for path,base,seal in ((SUBJECT/"SHA256SUMS",SUBJECT,SEALS["author_FINAL"]),
            (SUBJECT/"evidence.sha256",SUBJECT,SEALS["author_evidence"]),
            (SUBJECT/"capture.sha256",SUBJECT,None),(SUBJECT/"policy.sha256",SUBJECT,REGISTERED["policy.sha256"]),
            (SUBJECT/"dependencies.sha256",SUBJECT,REGISTERED["dependencies.sha256"]),(SUBJECT/"audit-inputs.sha256",SUBJECT,None),
            (HERE.parent/"small-scratch"/"SHA256SUMS",REPO,SEALS["prior_compact_review"]),
            (HERE.parent/"key-codecs"/"SHA256SUMS",REPO,SEALS["prior_full_codec_review"]),
            (HERE.parent/"aggregate-mass"/"SHA256SUMS",HERE.parent/"aggregate-mass",SEALS["prior_aggregate_reader_review"])):
        verified[str(path.relative_to(SEARCH))]=sums(path,base,seal)
    author_summary=file_hash(SUBJECT/"summary.json")
    assert author_summary==SEALS["author_summary"]
    frozen,start,end=[read(SUBJECT/name) for name in ("registration.json","execution-start.json","execution-complete.json")]
    ordered=[frozen["registered_at_utc"],start["started_at_utc"],end["completed_at_utc"]]
    assert sorted(map(datetime.fromisoformat,ordered))==list(map(datetime.fromisoformat,ordered))
    assert frozen["plan_sha256"]==REGISTERED["plan.md"] and frozen["policy_sha256"]==REGISTERED["policy.sha256"]
    assert start["manifest_sha256"]==end["capture_manifest_sha256"]==CAPTURE
    assert end["registered_policy_changes"]==[] and not end["reader_failures"] and not end["native_control_failures"]
    native=read(HERE/"native.json")
    assert native["manifest_sha256"]==CAPTURE and native["total_SDPA_calls"]==952
    ov=read(SUBJECT/"overlap.json")
    assert ov["new_manifest_sha256"]==CAPTURE and ov["all_overlapping_words_and_token_ids_identical"]
    assert ov["unequal_overlapping_token_ids"]==0 and ov["overlap_token_count"]==native["input"]["overlap_verified_token_ids"]==16386
    for a,b in zip(ov["prefixes"],native["original_prefixes"],strict=True):
        assert (a["layer"],a["position"])==(b["layer"],b["position"])
        for field in ("key_words","value_words","query_words"):
            assert a[field]["unequal_words"]==0 and a[field]["words"]==b[field]["words"]
            assert a[field]["previous_sha256"]==a[field]["new_sha256"]==b[field]["word_sha256"]
    comp=read(HERE/"reconciliation.json")
    acc=read(HERE/"accounting.json")
    assert comp["manifest_sha256"]==CAPTURE and acc["author_account_sha256"]==author_summary and acc["recomputed_every_comparison"]
    dec={l:read(HERE/f"decisions-{l:02}.json") for l in LAYERS}
    back={l:read(HERE/f"backing-{l:02}.json") for l in LAYERS}
    csv_counts=csv_export(dec,back,acc)
    physical=read(HERE/"directories.json")
    seen_raw=set()
    counts={"compact":0,"eager":0,"append":0}
    ordinary=[]
    rms=[]
    nchecks=0
    for l in LAYERS:
        ports=read(HERE/f"isolation-{l:02}.json")
        assert ports["layer"]==l and ports["capture_manifest_sha256"]==CAPTURE
        assert ports["fine_format_constant"]=="nibbles"
        for i,pos in enumerate(POSITIONS):
            data=dec[l]["calls"][i]
            p=ports["calls"][i]
            assert data["rows"]==p["position"]+1==pos+1
            lines=back[l]["calls"][i]
            nchecks+=sum(data["block_head_evaluations_including_initial"])
            assert len(p["compact"])==6 and len(p["controls"])==6
            for row in p["compact"]:
                a,k=row["arm"],row["criterion"]
                key=(l,pos,a,k)
                assert key not in seen_raw
                seen_raw.add(key)
                rr=next(r for r in data["compact"] if r["arm"]==a and r["criterion"]==k)
                assert row["sources"]==rr["charged_sources"] and row["all_keys_before_first_pool_value"]
                assert row["FP32_sha256"]==[h["FP32_sha256"] for h in rr["head_results"]]
                counts["compact"]+=1
                for h,(rec,er) in enumerate(zip(rr["head_results"],rr["independent_dense_RMS_upper_x1e8"],strict=True)):
                    if k==KINDS[0]:
                        u,a0=rec["dense_omitted_upper_ticks"],rec["retained_lower_ticks"]
                        assert 39*u<=a0
                        ordinary.append((Fraction(u,u+a0),(l,pos,a,h)))
                    else:
                        assert er<=5000000
                        rms.append((er,(l,pos,a,h)))
            for r in p["controls"]:
                k=r["criterion"]
                if r["method"]=="fine_eager":
                    counts["eager"]+=1
                    assert r["cold_B"]==data["controls"][k]["eager"]["cold_B"]
                else:
                    counts["append"]+=1
                    assert r["cold_K_sources"]==lines[r["method"]]["sources"]
    assert counts=={"compact":324,"eager":108,"append":216} and (len(ordinary),len(rms))==(324,324)
    maxima={"mass_upper":str(max(ordinary)[0]),"mass_upper_coordinates":max(ordinary)[1],
            "RMS_upper_x1e8":max(rms)[0],"RMS_upper_coordinates":max(rms)[1]}
    mixed=[]
    curves=[]
    for k in KINDS:
        g=next(r for r in acc["periods"] if (r["phase"],r["schedule"],r["criterion"])==("long_sixteen","requested_pools",k))
        # This is a descriptive scope check, since the registered endpoints choose one comparator across layers.
        chosen=[min(CONTROLS,key=lambda m:row["methods"][m]["build_plus_cold_B"]) for row in g["layers"]]
        cost=sum(row["methods"][m]["build_plus_cold_B"] for m,row in zip(chosen,g["layers"],strict=True))
        mixed.append({"criterion":k,"choices_in_layer_order":chosen,"post_hoc_mixed_control_B":cost,
                      "fixed_quadratic_excess_over_mixed_B":g["all_three"]["methods"]["quadratic"]["build_plus_cold_B"]-cost})
        series=[row for row in acc["trajectories"] if row["criterion"]==k]
        steps=[]
        for j in range(16):
            totals={m:sum(r["cumulative"][j]["build_plus_observed_cold_B"][m] for r in series) for m in METHODS}
            compa=comparisons(totals)
            steps.append({"long_calls_per_layer":j+1,"strict_margin_B":{a:compa[a]["margin_vs_lowest_control_B"] for a in ARMS}})
        curves.append({"criterion":k,"three_layer_fixed_method_comparisons":steps})
    return {"subject_seals":SEALS,"capture_manifest_sha256":CAPTURE,"verified_manifest_entry_counts":verified,
            "registered_start_completion_UTC":ordered,"exports":csv_counts,"cold_isolated_two_head_calls":counts,
            "compact_head_certificates":len(ordinary)+len(rms),"baseline_distinct_head_vectors":432,
            "direct_dense_original_block_head_budget_checks":nchecks,"largest_direct_compact_errors":maxima,
            "all_six_queried_fine_snapshots_use_nibble_body":all(all(b["fine_snapshots"][g-1]["format"]=="nibbles"
                       for g in (31,127)) for b in back.values()),
            "file_backed_full_K_writer_totals":[r["writer_B"] for r in physical["file_backed_writer_by_layer"]],
            "descriptive_mixed_layer_reference":mixed,"summed_fixed_control_crossover":curves}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,default=HERE/"receipt.json")
    a=p.parse_args()
    write(a.output,run())
