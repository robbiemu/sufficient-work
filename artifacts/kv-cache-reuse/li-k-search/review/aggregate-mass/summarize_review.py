"""Summarize paired outcomes derived by the independent BF16 and publisher replays."""
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path

from reader import KINDS


HERE=Path(__file__).resolve().parent


def read(p):
    return json.loads(p.read_text())


def digest_comparisons(panel,subjects,baselines):
    data=[]
    for layer in (0,13,27):
        p=read(HERE/f"{panel}-{layer:02}.json")
        subj=read(subjects/f"receipt-{layer:02}.json")
        baseline=read(baselines/f"adaptive-{layer:02}.json")["result"]["calls"]
        full=read(baselines/f"allkeys-{layer:02}.json")["result"]["calls"]
        data.extend((layer,c,raw,older,allk) for c,raw,older,allk in zip(p["calls"],subj["calls"],baseline,full))
    counts={}
    lists={}
    quality={}
    ordinary_at_rms=Counter()
    initial={b:{"dense":0,"ordinary_cap":0,"ordinary_moment":0,"two_head_moment":0,"RMS_moment":0} for b in ("4","16")}
    ratio={}
    higher={"historical_lazy_minus_global_eager_B":[],"historical_mass_RMS_minus_value_RMS_B":[]}
    total_groups=sum(c["cells"][b]["checkpoint_group_head_checks"] for _,c,_,_,_ in data for b in ("4","16"))
    for layer,c,p,older,allk in data:
        for alias,arm in zip(("4","16"),p["arms"]):
            inv=c["cells"][alias]
            ordinary_at_rms["primary"+alias]+=sum(39*h["unopened_upper_ticks"]<=h["retained_lower_ticks"] for h in arm["closures"][KINDS[1]]["moment"]["heads"])
            initial[alias]["dense"]+=sum(inv["actual_seed_mass_pass"])
            initial[alias]["ordinary_moment"]+=sum(inv["initial_seed_pass"][KINDS[0]])
            initial[alias]["two_head_moment"]+=int(all(inv["initial_seed_pass"][KINDS[0]]))
            initial[alias]["RMS_moment"]+=sum(inv["initial_seed_pass"][KINDS[1]])
            initial[alias]["ordinary_cap"]+=sum(arm["initial_frozen_set_tests"][f"mass_1_over_40/cap/{h}"]["passes"] for h in (0,1))
            for h in (0,1):
                g=arm["stages"][0]["heads"][h]
                for j,lab in enumerate(("mass","norm","norm_squared")):
                    ratio.setdefault((alias,lab),[]).append(Fraction(g["moment_upper"][j],g["cap_upper"][j]))
        inc=read(subjects/f"incremental-{layer:02}.json")["calls"][[4097,4098,16385,16386].index(c["rows"])]
        rhs=next(m for m in inc["modes"] if not m["mark_stage"])["results"]["moment"][KINDS[1]]["heads"]
        ordinary_at_rms["secondary"]+=sum(39*h["unopened_upper_ticks"]<=h["retained_lower_ticks"] for h in rhs)
        for k in KINDS:
            fine=c["cells"]["16"]["results"][k]
            coarse=c["cells"]["4"]["results"][k]
            s=c["sensitivity"][k]
            hist=c["controls"][k]
            highest_cap=min(fine["cap"]["cold_B"],coarse["cap"]["cold_B"],s["unmarked_cap"]["cold_B"],s["marked_cap"]["cold_B"])
            trio=min(hist.values())
            for label,methods,primary_caps in (("primary4",coarse,coarse["cap"]["cold_B"]),
                                              ("primary16",fine,fine["cap"]["cold_B"]),
                                              ("secondary",{"moment":s["unmarked_moment"]},s["unmarked_cap"]["cold_B"])):
                charge=methods["moment"]["cold_B"]
                flags={"matches_better_than_cap":charge<primary_caps,"vs_three_historical":charge<trio,
                       "vs_historical_plus_matched":charge<min(trio,primary_caps),
                       "vs_historical_plus_four_caps":charge<min(trio,highest_cap),**{f"vs_{name}":charge<v for name,v in hist.items()}}
                tag=f"{label}/{k}"
                row=counts.setdefault(tag,Counter())
                for flag,ok in flags.items():
                    row[flag]+=int(ok)
                    if ok:
                        lists.setdefault(tag,{}).setdefault(flag,[]).append([layer,c["rows"]])
                best=max(h["rms_upper_x1e8"] for h in methods["moment"]["heads"])
                quality[tag]=max(quality.get(tag,0),best)
            tag=f"cap_policy_effects/{k}"
            row=counts.setdefault(tag,Counter())
            row["same_mark_per_key_less_than_same_mark_batched"]+=int(s["marked_cap"]["cold_B"]<fine["cap"]["cold_B"])
            row["unmarked_per_key_less_than_marked_per_key"]+=int(s["unmarked_cap"]["cold_B"]<s["marked_cap"]["cold_B"])
            row["unmarked_per_key_less_than_marked_batched"]+=int(s["unmarked_cap"]["cold_B"]<fine["cap"]["cold_B"])
            z=older["criteria"][k]
            higher["historical_lazy_minus_global_eager_B"].append(z["lazy"]["cold_index_and_original_KV_B"]-hist["frozen_eager_4bit_B"])
        z=older["criteria"]
        f=allk["criteria"]
        higher["historical_mass_RMS_minus_value_RMS_B"].extend([
            z["RMS_mass"]["eager"]["best_global_eager_index_and_KV_B"]-z["RMS_value"]["eager"]["best_global_eager_index_and_KV_B"],
            f["RMS_mass"]["cold_raw_score_index_and_KV_B"]-f["RMS_value"]["cold_raw_score_index_and_KV_B"],
            f["RMS_mass"]["cold_whole_packed_K_plus_norm_and_V_B"]-f["RMS_value"]["cold_whole_packed_K_plus_norm_and_V_B"]])
    assert min(min(x) for x in higher.values())>0
    if panel=="alice":
        old=read(subjects/"summary.json")
        for b,kind in ((b,k) for b in ("4","16","secondary") for k in KINDS):
            label="secondary" if b=="secondary" else "primary"+b
            ref="secondary_no_mark" if b=="secondary" else "primary_"+b
            ours=counts[f"{label}/{kind}"]
            theirs=old["strict_comparison_counts_over_12"][f"{ref}/{kind}"]
            for x,y in (("matches_better_than_cap","matched_cap"),("vs_historical_plus_matched","all_historical_and_matched"),
                        ("vs_historical_plus_four_caps","all_historical_and_all_four_cap_controls"),("vs_three_historical","all_three_historical"),
                        *(("vs_"+k,k) for k in ("compressed_allK_select_V_B","raw_allK_select_V_B","frozen_eager_4bit_B"))):
                assert ours[x]==theirs[y]
            assert quality[f"{label}/{kind}"]<=old["maximum_audited_RMS_error_upper_times_1e8_for_moment"][f"{ref}/{kind}"]
        for b in ("4","16"):
            prev=old["initial_counts_over_24"][b]
            for x,y in (("dense","true_le_1_over_40"),("ordinary_cap","cap_certified"),("ordinary_moment","moment_certified")):
                assert initial[b][x]==prev[y]
            for lab,oldlab in (("mass","mass"),("norm","weighted_norm"),("norm_squared","weighted_squared_norm")):
                z=ratio[b,lab]
                assert [float(min(z)),float(max(z))]==old["initial_unknown_moment_bound_over_independent_cap_range"][f"{b}/{oldlab}"]
    if panel=="code":
        reported=read(subjects.parent/"summary.json")["strict_comparison_counts_over_12"]
        labels={"primary_4":"primary4","primary_16":"primary16","secondary_no_mark":"secondary"}
        mappings={"matches_better_than_cap":"matched_cap","vs_historical_plus_matched":"all_historical_and_matched",
                  "vs_historical_plus_four_caps":"all_historical_and_all_four_cap_policies"}
        for field in ("compressed_allK_select_V_B","raw_allK_select_V_B","frozen_eager_4bit_B"):
            mappings["vs_"+field]=field
        for label,idx in labels.items():
            for kind in KINDS:
                theirs=reported[label+"/"+kind]
                ours=counts[idx+"/"+kind]
                assert all(ours[k]==theirs[v] for k,v in mappings.items())
                if kind==KINDS[1]:
                    assert ordinary_at_rms[idx]==theirs["ordinary_mass_heads_certified_at_own_stop"]
    writers=read(HERE/f"{panel}-writer.json")
    wr={}
    for kind in KINDS:
        for method in ("fine_batched_spectrum","no_mark_per_key_spectrum"):
            x=[(w["layer"],w["methods"][kind][method]["on_demand_four_cold_and_publication_B"],
                w["methods"][kind]["raw_allK_selectV"]["on_demand_four_cold_and_publication_B"]) for w in writers["layers"]]
            wr[f"{method}/{kind}"]={"wins_vs_raw_allK":sum(a<b for _,a,b in x),"layers_cost_and_raw":x}
    return {"primary_independent_group_head_checkpoint_checks":total_groups,"initial_24_heads":initial,"ordinary_gate_passing_at_RMS_stop_out_of_24":ordinary_at_rms,
            "strict_call_counts_out_of_12":counts,"winning_layer_rows":lists,
            "independent_canonical_output_original_RMS_upper_x1e8_max":quality,
            "initial_unknown_moment_over_cap_ratio_range":{f"{b}/{k}":[float(min(v)),float(max(v))] for (b,k),v in ratio.items()},
            "other_valid_historical_alternative_extra_byte_ranges":{k:[min(v),max(v)] for k,v in higher.items()},
            "four_queries_plus_on_demand_publication":wr}


if __name__=="__main__":
    out={"alice":digest_comparisons("alice",HERE/"../../aggregate-mass",HERE/"../../local-envelope"),
         "code":digest_comparisons("code",HERE/"../../aggregate-native/results",HERE/"../../aggregate-native/results/baselines")}
    print(json.dumps(out,sort_keys=True,indent=2))
