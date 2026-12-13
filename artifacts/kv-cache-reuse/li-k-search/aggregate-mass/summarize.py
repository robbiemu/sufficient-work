"""Summarize exact source, matched controls, working tables, and writer receipts."""
import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path


HERE=Path(__file__).resolve().parent
KINDS=("mass_1_over_40","RMS_value")


def yes(table,key,flag):
    table[key]+=int(flag)


def read(path):
    return json.loads(path.read_text())


def bounds(row):
    u,a=row["unopened_upper_ticks"],row["retained_lower_ticks"]
    return float(Fraction(u,u+a))


def summarize(root):
    rows=[]
    counts={}
    initial={str(b):Counter() for b in (4,16)}
    publication=[]
    weighted={}
    maximum_error={}
    for l in (0,13,27):
        p=read(root/f"receipt-{l:02}.json")
        more=read(root/f"incremental-{l:02}.json")
        wp=root/f"writer-{l:02}.json"
        if wp.exists():
            wr=read(wp)
            for kind in KINDS:
                t=wr["query_and_publication"][kind]
                publication.append({"layer":l,"kind":kind,"on_demand_four_query_plus_build_B":{
                    k:v["schedules"]["two_requested_pool_prefixes"]["four_queries_plus_index_build_B"]
                    for k,v in t.items()},"every_seal_four_query_plus_build_B":{
                    k:v["schedules"]["every_seal"]["four_queries_plus_index_build_B"]
                    for k,v in t.items()}})
        for c,ic in zip(p["calls"],more["calls"]):
            assert c["rows"]==ic["rows"]
            row={"layer":l,"rows":c["rows"],"primary":{},"secondary":{},"initial":{}}
            marked,unmarked=ic["modes"]
            for a in c["arms"]:
                b=a["cells"]
                init=[]
                for h in (0,1):
                    k=f"mass_1_over_40/cap/{h}"
                    k2=f"mass_1_over_40/moment/{h}"
                    record=a["initial_frozen_set_tests"]
                    dense=a["initial_dense_observer"][h]
                    true=Fraction(dense["omitted_ticks"][1],dense["omitted_ticks"][1]+dense["retained_ticks"][0])
                    r={"cap_omitted_fraction_upper":bounds(record[k]),"moment_omitted_fraction_upper":bounds(record[k2]),
                       "dense_omitted_fraction_upper":float(true)}
                    yes(initial[str(b)],"true_le_1_over_40",true<=Fraction(1,40))
                    yes(initial[str(b)],"cap_certified",record[k]["passes"])
                    yes(initial[str(b)],"moment_certified",record[k2]["passes"])
                    init.append(r)
                    hs=a["stages"][0]["heads"][h]
                    for j,name in enumerate(("mass","weighted_norm","weighted_squared_norm")):
                        ratio=Fraction(hs["moment_upper"][j],hs["cap_upper"][j])
                        weighted.setdefault(f"{b}/{name}",[]).append(float(ratio))
                row["initial"][str(b)]=init
                for kind in KINDS:
                    pair=a["closures"][kind]
                    m,cap=pair["moment"],pair["cap"]
                    value=m["cold_including_external_tape_B"]
                    match=cap["cold_including_external_tape_B"]
                    cn=counts.setdefault(f"primary_{b}/{kind}",Counter())
                    higher=marked["results"]["cap"][kind]["cold_including_external_tape_B"]
                    no_mark=unmarked["results"]["cap"][kind]["cold_including_external_tape_B"]
                    all_cap=min(higher,no_mark,*(aa["closures"][kind]["cap"]["cold_including_external_tape_B"] for aa in c["arms"]))
                    controls=m["controls"]
                    for key,cost in controls.items():
                        yes(cn,key,value<cost)
                    yes(cn,"matched_cap",value<match)
                    yes(cn,"all_three_historical",value<min(controls.values()))
                    yes(cn,"all_historical_and_matched",value<min(match,*controls.values()))
                    yes(cn,"all_historical_and_all_four_cap_controls",value<min(all_cap,*controls.values()))
                    row["primary"][f"{b}/{kind}"]={
                        "cold_marked_moment_B":value,"cold_marked_cap_B":match,"strongest_historical_B":min(controls.values()),
                        "frozen_fourbit_B":controls["frozen_eager_4bit_B"],
                        "compressed_allK_B":controls["compressed_allK_select_V_B"],
                        "key_probes_after_mark":max(h["additional_K_probes"] for h in m["heads"]),
                        "distinct_V":m["charged_source_index"]["original_V_B"]//256,
                        "moment_table_logical_writes_and_active_reads_B":
                            a["scratch_account"]["materialized_two_head_cap_base_jump_arrays_B"]
                            +sum(h["materialized_knot_table_active_row_reads_B"] for h in m["heads"])}
                    tag=f"primary_{b}/{kind}"
                    maximum_error[tag]=max(maximum_error.get(tag,0),*(h["dense_original_RMS_error_upper_times_1e8"] for h in m["heads"]))
            for kind in KINDS:
                fine=c["arms"][1]
                m,cap=unmarked["results"]["moment"][kind],unmarked["results"]["cap"][kind]
                taped=marked["results"]["cap"][kind]
                v=m["cold_including_external_tape_B"]
                cb=cap["cold_including_external_tape_B"]
                ctl=m["controls"]
                cc=counts.setdefault(f"secondary_no_mark/{kind}",Counter())
                all_cap=min(cb,taped["cold_including_external_tape_B"],*(a["closures"][kind]["cap"]["cold_including_external_tape_B"] for a in c["arms"]))
                for key,cost in ctl.items():
                    yes(cc,key,v<cost)
                yes(cc,"matched_cap",v<cb)
                yes(cc,"all_three_historical",v<min(ctl.values()))
                yes(cc,"all_historical_and_matched",v<min(cb,*ctl.values()))
                yes(cc,"all_historical_and_all_four_cap_controls",v<min(all_cap,*ctl.values()))
                row["secondary"][kind]={"moment_B":v,"matched_cap_B":cb,"same_mark_per_key_cap_B":taped["cold_including_external_tape_B"],
                    "key_probes_after_maximum":max(h["additional_K_probes"] for h in m["heads"]),
                    "distinct_V":m["charged"]["original_V_B"]//256,"moment_table_logical_writes_and_active_reads_B":
                    fine["scratch_account"]["materialized_two_head_cap_base_jump_arrays_B"]
                    +sum(h["materialized_knot_table_active_row_reads_B"] for h in m["heads"])}
                tag=f"secondary_no_mark/{kind}"
                maximum_error[tag]=max(maximum_error.get(tag,0),*(h["dense_original_RMS_error_upper_times_1e8"] for h in m["heads"]))
            rows.append(row)
    return {"calls":rows,"strict_comparison_counts_over_12":counts,"initial_counts_over_24":initial,
            "initial_unknown_moment_bound_over_independent_cap_range":{k:[min(v),max(v)] for k,v in weighted.items()},
            "maximum_audited_RMS_error_upper_times_1e8_for_moment":maximum_error,
            "four_query_writer_comparisons":publication}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--receipts",type=Path,default=HERE)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(json.dumps(summarize(a.receipts),indent=2,sort_keys=True,allow_nan=False)+"\n")
