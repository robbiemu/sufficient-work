"""Reprice the complete ten-method panel from source ledgers, published extents and cold ports."""
import argparse
import csv
from pathlib import Path

from archive_review import CAP_SHA, D, HERE, LAYERS, POSITIONS, PRIOR, RAW, ROW, SUBJECT, aligned, read, write
from reader import KINDS

FOUR = ("cap","chord","quadratic","fine_eager")
FULL = ("raw_K","append_complete_blocks","append_frozen_pool","whole_prefix_seven","whole_prefix_native")
METHODS = (*FOUR,*FULL,"cap8")
PHASES = {"early_two":POSITIONS[:2],"long_sixteen":POSITIONS[2:],"all_eighteen":POSITIONS}
COMPONENTS = ("fine_descriptor_B","fine_directory_B","fine_frames_B","external_tape_B","spectral_summary_B",
              "value_norm_metadata_B","original_K_B","original_V_B")
METRICS = ("build_B","cold_sum_B","build_plus_cold_B","with_common_ingress_and_Q_output_B")
COMMON = ("common_original_KV_ingress_B","common_query_plus_output_B")


def table(name):
    with (SUBJECT/(name+".csv")).open(newline="") as fp:
        return list(csv.DictReader(fp))


def directory_writer(count, frame_bytes):
    partial_lines = count-(count+15)//16
    return D + count*(D*ROW+3*D) + D*partial_lines + frame_bytes


def spectral_writer(count):
    partial_radius = count-(count+63)//64
    return D+count*(2*D+256+D)+D*partial_radius


class Layer:
    def __init__(self, layer, output):
        tag = f"{layer:02}"
        verified = read(output/f"native-{tag}.json")
        self.new = {(c["position"],c["criterion"]):c for c in verified["decisions"]}
        self.index8 = {int(k):v["source_bytes"]["fine_frames_B"] for k,v in verified["archive"]["saved_prefixes"].items()}
        self.build8 = verified["archive"]["one_index_build_at_each_query_pool_B"]
        old = read(PRIOR/f"streams-{tag}.json")
        assert old["capture"] == CAP_SHA
        self.index4 = {e["seq"]+1:e["end"] for e in old["events"]}
        self.ports = {(d["position"],d["criterion"],d["arm"]):d for d in read(PRIOR/f"ports-{tag}.json")["calls"]}
        self.complete = {(d["position"],d["criterion"],d["method"]):d
                         for d in read(PRIOR/f"full-issuer-{tag}.json")["calls"]}
        backing = read(HERE.parent/"decode-workload"/f"backing-{tag}.json")
        self.full_ends = {b["block"]+1:b["end_byte"] for b in backing["blocks"]}
        # Every archived complete-K frame comes from its best of seven reversible alternatives.
        for b in backing["blocks"]:
            assert min(b["candidates"],key=lambda v:(v["frame_B"],v["id"])) == b["winner"]
        self.backing = {c["position"]:c for c in backing["calls"]}
        previous = read(HERE.parent/"decode-workload"/f"decisions-{tag}.json")
        self.old_issues = {c["rows"]-1:c for c in previous["calls"]}

    def cold(self,pos,kind,method):
        n,g = pos+1,(pos+1-64)//D
        nw = 2*D*g if kind==KINDS[1] else 0
        if method == "cap8":
            r = self.new[pos,kind]
            assert (r["sources"]["original_K_B"],r["sources"]["original_V_B"]) == (ROW*r["paid_K"],ROW*r["paid_V"])
            assert r["sources"]["value_norm_metadata_B"] == nw
            assert r["sources"]["fine_frames_B"] == self.index8[g] and sum(r["sources"].values())==r["cold_B"]
            return r["sources"]
        if method in FOUR:
            r = self.ports[pos,kind,method]
            b = r["bill"]
            index = {"descriptor_B":D,"directory_B":aligned(8*g),"frames_B":self.index4[g]}
            spectral = D+256*g+aligned(2*g) if method in ("chord","quadratic") else 0
            assert all(b[k] == v for k,v in index.items())
            assert (b["spectral_B"],b["norm_B"],b["tape_B"]) == (spectral,nw,0)
            assert sum(b.values()) == r["total_B"]
            return {"fine_descriptor_B":D,"fine_directory_B":aligned(8*g),"fine_frames_B":self.index4[g],
                "external_tape_B":0,"spectral_summary_B":spectral,"value_norm_metadata_B":nw,
                "original_K_B":b["original_K_B"],"original_V_B":b["original_V_B"]}
        assert method in FULL
        raw = self.backing[pos]
        ref = self.old_issues[pos]["controls"][kind]["full"]
        port = self.complete[pos,kind,method]
        assert ref["K_rows"]==n and ref["K_B"]==n*ROW and ref["norm_B"]==nw
        assert ref["V_rows"]*ROW==ref["V_B"] and ref["V_IDs"]==port["paid_V"]
        assert port["paid_K_words"] == raw["native_prefix"]["decoded_sha256"]
        if method == "raw_K":
            k = {"raw_K_B":ROW*n}
        elif method.startswith("append_"):
            groups = n//D if method=="append_complete_blocks" else g
            k = {"descriptor_B":D,"directory_B":aligned(8*groups),"all_immutable_frames_B":self.full_ends[groups],
                 "unsealed_original_K_B":ROW*(n-D*groups)}
            assert k == raw[method]["sources"]
        elif method == "whole_prefix_seven":
            choice = min(raw[method]["candidates"],key=lambda r:(r["frame_B"],r["id"]))
            assert choice == raw[method]["winner"]
            k = {"selected_K_frame_B":choice["frame_B"]}
        else:
            k = {"selected_K_native_B":raw["native_prefix"]["selected_B"]}
        complete = {**k,"norm_B":nw,"selected_original_V_B":ROW*ref["V_rows"]}
        assert complete == port["bill"]
        return complete

    def construction(self,positions,kind,method):
        n = positions[-1]+1
        g = (n-64)//D
        norm = D*(ROW+2)*g if kind==KINDS[1] else 0
        if method == "cap8":
            base = directory_writer(g,self.index8[g])
            assert self.build8[str(g)] == base
        elif method in FOUR:
            base = directory_writer(g,self.index4[g])
            if method in ("chord","quadratic"):
                base += spectral_writer(g)
        elif method == "raw_K":
            base = 0
        elif method.startswith("append_"):
            count = n//D if method=="append_complete_blocks" else g
            base = directory_writer(count,self.full_ends[count])
        else:
            def publication(p):
                src = self.backing[p]
                return (src["native_prefix"]["selected_B"] if method=="whole_prefix_native"
                        else src["whole_prefix_seven"]["winner"]["frame_B"])
            base = sum(ROW*(p+1)+publication(p) for p in positions)
        return base+norm


def run(output):
    src = {l:Layer(l,output) for l in LAYERS}
    cold = {(l,p,k,m):src[l].cold(p,k,m) for l in LAYERS for p in POSITIONS for k in KINDS for m in METHODS}
    per_call = table("calls")
    assert len(per_call)==len(LAYERS)*len(POSITIONS)*len(KINDS)
    assert len({(r["layer"],r["position"],r["criterion"]) for r in per_call}) == len(per_call)
    for r in per_call:
        l,p,k=int(r["layer"]),int(r["position"]),r["criterion"]
        assert int(r["rows"]) == p+1
        for m in METHODS:
            assert int(r[m]) == sum(cold[l,p,k,m].values())

    def costs(layers,positions,k,m):
        build = sum(src[l].construction(positions,k,m) for l in layers)
        queries = sum(sum(cold[l,p,k,m].values()) for l in layers for p in positions)
        ingress = 2*ROW*(positions[-1]+1)*len(layers)
        q_out = (2*ROW+2*4*D)*len(positions)*len(layers)
        return dict(zip(METRICS+COMMON,(build,queries,build+queries,build+queries+ingress+q_out,ingress,q_out),strict=True))

    groups = {str(l):(l,) for l in LAYERS}
    groups["all_three_layers"] = LAYERS
    life = {(lab,phase,k,m):costs(layers,positions,k,m) for lab,layers in groups.items()
            for phase,positions in PHASES.items() for k in KINDS for m in METHODS}
    published = table("lifecycle")
    assert len(published) == len(life)
    for r in published:
        v = life[r["layer"],r["phase"],r["criterion"],r["method"]]
        assert all(int(r[f]) == a for f,a in v.items())
    assert len({(r["layer"],r["phase"],r["criterion"],r["method"]) for r in published}) == len(life)

    summary = read(SUBJECT/"summary.json")
    assert summary["failures"] == [] and summary["issued_two_head_decisions"] == summary["attempted_two_head_decisions"]==108
    assert tuple(summary["reported_methods"]) == METHODS
    assert len(summary["aggregate_fixed_comparisons"])==6
    for entry in summary["aggregate_fixed_comparisons"]:
        by_method = {m:life["all_three_layers",entry["phase"],entry["criterion"],m] for m in METHODS}
        for name in ("cold_sum_B","build_plus_cold_B"):
            smallest = min(v[name] for v in by_method.values())
            assert entry[name]["lowest_fixed_methods"]==[m for m in METHODS if by_method[m][name]==smallest]
            assert entry[name]["cap8_minus_each_prior_method_B"] == {
                m:by_method["cap8"][name]-by_method[m][name] for m in METHODS if m!="cap8"}

    curves,checkpoints = {}, {}
    series = table("cumulative")
    assert len(series)==len(groups)*len(KINDS)*16
    for row in series:
        lab,k,j = row["layer"],row["criterion"],int(row["count"])
        assert 1 <= j <= 16 and (lab,k,j) not in curves
        vals = {m:costs(groups[lab],POSITIONS[2:2+j],k,m)["build_plus_cold_B"] for m in METHODS}
        assert all(vals[m]==int(row[m]) for m in METHODS)
        curves[lab,k,j] = vals
        if lab=="all_three_layers":
            best = min(vals.values())
            checkpoints[k,j] = [m for m,t in vals.items() if t==best]
    mixed = table("heterogeneous")
    assert len(mixed)==len(PHASES)*len(KINDS)*3
    mixed_choices = {}
    for r in mixed:
        phase,k,label = r["phase"],r["criterion"],r["descriptive_choice"]
        if label=="prior_append_0_13_cap4_27":
            ms = (FULL[1],FULL[1],"cap")
        elif label=="append_0_13_cap8_27":
            ms = (FULL[1],FULL[1],"cap8")
        else:
            assert label=="observed_minimum_by_layer"
            ms = tuple(min(METHODS,key=lambda m:life[str(l),phase,k,m]["build_plus_cold_B"]) for l in LAYERS)
        assert tuple(r[f"layer_{l}"] for l in LAYERS)==ms
        result = {f:sum(life[str(l),phase,k,m][f] for l,m in zip(LAYERS,ms,strict=True)) for f in METRICS}
        assert all(int(r[f])==v for f,v in result.items())
        assert (phase,k,label) not in mixed_choices
        mixed_choices[phase,k,label] = {**result,"choices":list(ms)}
    trade = table("tradeoffs")
    assert len(trade)==len(groups)*len(PHASES)*len(KINDS)*2
    decomposed = {}
    for r in trade:
        lab,ph,k,prior=r["layer"],r["phase"],r["criterion"],r["cap8_minus"]
        x = {f:sum(cold[l,p,k,"cap8"][f]-cold[l,p,k,prior][f]
                   for l in groups[lab] for p in PHASES[ph]) for f in COMPONENTS}
        n = life[lab,ph,k,"cap8"]
        b = life[lab,ph,k,prior]
        x["build_delta_B"]=n["build_B"]-b["build_B"]
        x["lifecycle_delta_B"]=sum(x.values())
        assert x["lifecycle_delta_B"]==n["build_plus_cold_B"]-b["build_plus_cold_B"]
        assert all(int(r[f])==v for f,v in x.items())
        assert (lab,ph,k,prior) not in decomposed
        decomposed[lab,ph,k,prior] = x
    prior_comparison = read(PRIOR/"accounting.json")
    assert prior_comparison["capture"]==CAP_SHA
    for row in prior_comparison["phases"]:
        if row["format"]!="append_fine":
            continue
        label = "all_three_layers" if row["layer"]=="all" else str(row["layer"])
        for m,v in row["methods"].items():
            check = life[label,row["phase"],row["criterion"],m]
            assert (v["build_B"],v["cold_B"],v["life_B"],v["inclusive_B"])==tuple(check[f] for f in METRICS)
    return {"table_rows":dict(calls=len(per_call),lifecycle=len(published),cumulative=len(series),
            heterogeneous=len(mixed),tradeoffs=len(trade)),
        "method_costs_checked":len(cold),"all_cumulative_method_costs_checked":len(curves)*len(METHODS),
        "aggregate_all_phases":{ph:{k:{m:life["all_three_layers",ph,k,m] for m in METHODS} for k in KINDS}
                                for ph in PHASES},
        "long_layer_costs":{str(l):{k:{m:life[str(l),"long_sixteen",k,m]["build_plus_cold_B"] for m in METHODS}
                                  for k in KINDS} for l in LAYERS},
        "long_cumulative_winners":{k:{str(j):checkpoints[k,j] for j in range(1,17)} for k in KINDS},
        "long_individual_cold_wins_over_quadratic":{k:sum(sum(cold[l,p,k,"cap8"].values())<
            sum(cold[l,p,k,"quadratic"].values()) for l in LAYERS for p in POSITIONS[2:]) for k in KINDS},
        "mixed_all_phases":{ph:{k:{t:mixed_choices[ph,k,t] for t in
            ("prior_append_0_13_cap4_27","append_0_13_cap8_27","observed_minimum_by_layer")} for k in KINDS} for ph in PHASES},
        "long_component_differences":{k:{m:decomposed["all_three_layers","long_sixteen",k,m]
                                        for m in ("cap","quadratic")} for k in KINDS}}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--receipts",type=Path,required=True)
    ap.add_argument("--output",type=Path,required=True)
    args = ap.parse_args()
    write(args.output,run(args.receipts))
