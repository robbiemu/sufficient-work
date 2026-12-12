"""Join actual cold calls and append writes with both sealed legacy schedules and five unchanged K controls."""
import argparse
import csv
from collections import Counter
from pathlib import Path

from fine_archive import RAW
from frozen import (ARMS, HERE, KINDS, LAYERS, LEAF, LINE, MANIFEST, OLD, POSITIONS, ROW, account,
                    file_sha, load_json, save)

APPEND = "append_fine_frames"
FINE = (*ARMS, account.EAGER)
METHODS = account.METHODS
FIELDS = ("build_B","cold_sum_B","build_plus_cold_B","with_common_ingress_and_Q_output_B")
SCOPES = (*LAYERS,"all_three_layers")


def total(items):
    items = list(items)
    return None if any(v is None for v in items) else sum(items)


def append_build(writer, count, method, kind):
    assert method in FINE
    charges = Counter(initial_fine_descriptor_B=writer["initial_fine_descriptor_B"])
    if method in ("chord","quadratic"):
        charges["initial_spectral_descriptor_B"] = writer["initial_spectral_descriptor_B"]
    events = writer["events"][:count]
    for e in events:
        charges.update(e["writer"])
        if kind == "RMS_value":
            charges.update(e["norm"])
        if method in ("chord","quadratic"):
            charges.update(e["spectral"])
    extent = events[-1]["end_B"] if count else 0
    pages = (count+15)//16
    formula = count*LEAF*ROW + extent + (1+4*count-pages)*LINE
    fine_total = writer["initial_fine_descriptor_B"] + sum(sum(e["writer"].values()) for e in events)
    assert fine_total == formula
    assert charges.get("original_sealed_K_B",0) == count*32768
    assert charges.get("frame_write_B",0) == extent
    assert charges.get("directory_prior_line_read_B",0) == (count-pages)*LINE
    if kind == "RMS_value":
        assert charges["original_V_read_for_sealed_norms_B"] + charges["immutable_norm_writes_B"] == count*(32768+256)
    return dict(charges)


def write_csv(path, rows):
    with path.open("w",newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def compute(receipts, output):
    output.mkdir(parents=True, exist_ok=True)
    old = account.compute(OLD/"results")
    assert old == load_json(OLD/"summary.json")
    hist_life = {(r["layer"],r["phase"],r["criterion"],r["fine_publication"]):r for r in old["lifecycle"]}
    old_cold = {(r["layer"],r["position"],r["criterion"]):r["cold_source_index_B"] for r in old["per_call"]}
    old_curves = {(r["layer"],r["criterion"],v["count"]):v["build_plus_observed_cold_B"]
                  for r in old["long_prefix_trajectory"] for v in r["cumulative"]}
    calls, liferows, curves, histories, failures, fits = [], [], [], {}, [], []
    schedules = (*account.SCHEDULES,APPEND)
    for layer in LAYERS:
        writer = load_json(receipts/f"writer-{layer:02}.json")
        data = load_json(receipts/f"receipt-{layer:02}.json")
        old_data = load_json(OLD/"results"/f"receipt-{layer:02}.json")
        assert data["capture_manifest_sha256"] == MANIFEST
        assert data["writer_sha256"] == file_sha(receipts/f"writer-{layer:02}.json")
        assert data["historical_decisions_sha256"] == file_sha(OLD/"results"/f"receipt-{layer:02}.json")
        assert [c["position"] for c in data["calls"]] == list(POSITIONS)
        assert writer["all_seal_prefixes_checked"] == len(writer["events"]) == 127
        assert writer["sealed_original_K_B"] == 127*32768
        histories[layer] = {}
        for count in (31,127):
            e = writer["events"][count-1]
            view = writer["queried_views"][str(count)]
            assert view["cold_fine_B"] == LINE + LINE*((count+15)//16) + e["end_B"]
            assert view["legacy_decoded_payload_B"] == LINE + count*RAW
            assert view["legacy_words_equal_historical_index"]
            choices = Counter((x["selected"]["layout"],x["selected"]["encoding"]) for x in writer["events"][:count])
            histories[layer][count] = {"cold_fine_B":view["cold_fine_B"],"global_fine_B":view["historical_archive_B"],
                "decoded_legacy_payload_B":view["legacy_decoded_payload_B"],"largest_frame_B":view["largest_frame_B"],
                "min_frame_B":min(x["selected"]["frame_B"] for x in writer["events"][:count]),
                "codec_counts":{"plane_literal":choices[0,0],"plane_zlib9":choices[0,1],
                                "nibble_literal":choices[1,0],"nibble_zlib9":choices[1,1]},
                "append_cap_fine_build_B":sum(append_build(writer,count,"cap",KINDS[0]).values()),
                "two_DEFLATE_input_B":2*RAW*count,"four_inverse_output_B":4*RAW*count}
        for kind in KINDS:
            costs = {}
            for c in data["calls"]:
                pos = c["position"]
                history = old_cold[layer,pos,kind]
                current = {m:history[m] for m in METHODS if m not in FINE}
                for r in (r for r in c["decisions"] if r["criterion"]==kind):
                    method = r["method"]
                    if r["status"]!="issued":
                        failures.append([layer,pos,kind,method,r.get("exception"),r.get("detail")])
                        current[method] = None
                        continue
                    assert r["cold_B"] == sum(r["sources"].values())
                    assert r["all_paid_IDs_orders_integer_gates_dense_audits_and_output_words_match"]
                    assert len(r["heads"])==2
                    v = histories[layer][c["eligible_count"]]
                    assert r["cold_B"] - history[method] == v["cold_fine_B"]-v["global_fine_B"]
                    current[method] = r["cold_B"]
                assert set(current)==set(METHODS)
                costs[pos] = current
                for publication,which in (("old_global_both_schedules",history),(APPEND,current)):
                    calls.append({"layer":layer,"position":pos,"rows":pos+1,"criterion":kind,
                                  "fine_publication":publication,**{m:which[m] for m in METHODS}})
            for phase, indices in account.PHASES.items():
                positions = [POSITIONS[i] for i in indices]
                count = (positions[-1]+1-64)//LEAF
                for schedule in schedules:
                    previous = hist_life[layer,phase,kind,schedule if schedule!=APPEND else account.SCHEDULES[0]]
                    for method in METHODS:
                        row = previous["methods"][method]
                        common = previous["common_original_KV_ingress_B"]+previous["common_query_plus_output_B"]
                        if schedule == APPEND and method in FINE:
                            bill = append_build(writer,count,method,kind)
                            expected_side = {k:v for k,v in row["build_ledger"].items()
                                             if k.startswith("spectral_") or k in ("immutable_norm_writes_B","original_V_read_for_sealed_norms_B")}
                            observed_side = {k:v for k,v in bill.items() if k in expected_side}
                            if method in ("chord","quadratic"):
                                observed_side["spectral_descriptor_writes_including_initial_B"] = (
                                    bill["initial_spectral_descriptor_B"]+bill["spectral_descriptor_writes_B"])
                            assert observed_side==expected_side
                            build, reads = sum(bill.values()), total(costs[pos][method] for pos in positions)
                            charged = total((build,reads))
                            row = {"build_B":build,"cold_sum_B":reads,"build_plus_cold_B":charged,
                                   "with_common_ingress_and_Q_output_B":total((charged,common)),"build_ledger":bill}
                        liferows.append({"layer":layer,"phase":phase,"criterion":kind,"fine_publication":schedule,
                            "method":method,**{k:row[k] for k in FIELDS},
                            "common_original_KV_ingress_B":previous["common_original_KV_ingress_B"],
                            "common_query_plus_output_B":previous["common_query_plus_output_B"],"build_ledger":row["build_ledger"]})
            for j in range(1,17):
                positions = POSITIONS[2:2+j]
                ref = old_curves[layer,kind,j]
                for schedule in schedules:
                    methods = {}
                    for m in METHODS:
                        if m not in FINE or schedule == "requested_pools":
                            methods[m]=ref[m]
                        elif schedule == "every_fine_seal":
                            a = hist_life[layer,"long_sixteen",kind,schedule]["methods"][m]["build_B"]
                            b = hist_life[layer,"long_sixteen",kind,"requested_pools"]["methods"][m]["build_B"]
                            methods[m]=total((ref[m],a-b))
                        else:
                            bill = append_build(writer,127,m,kind)
                            methods[m]=total((sum(bill.values()),total(costs[pos][m] for pos in positions)))
                    curves.append({"layer":layer,"criterion":kind,"fine_publication":schedule,"count":j,**methods})
    layer_rows = list(liferows)
    for phase in account.PHASES:
        for kind in KINDS:
            for schedule in schedules:
                for m in METHODS:
                    same = [r for r in layer_rows if (r["phase"],r["criterion"],r["fine_publication"],r["method"])
                            == (phase,kind,schedule,m)]
                    assert [r["layer"] for r in same] == list(LAYERS)
                    liferows.append({"layer":"all_three_layers","phase":phase,"criterion":kind,
                        "fine_publication":schedule,"method":m,**{k:total(r[k] for r in same) for k in
                        (*FIELDS,"common_original_KV_ingress_B","common_query_plus_output_B")}})
    layer_curves = list(curves)
    for kind in KINDS:
        for schedule in schedules:
            for j in range(1,17):
                rows = [r for r in layer_curves if (r["criterion"],r["fine_publication"],r["count"])==(kind,schedule,j)]
                curves.append({"layer":"all_three_layers","criterion":kind,"fine_publication":schedule,"count":j,
                               **{m:total(r[m] for r in rows) for m in METHODS}})
    for phase in account.PHASES:
        for kind in KINDS:
            for schedule in schedules:
                rows = [r for r in liferows if (r["phase"],r["criterion"],r["fine_publication"]) == (phase,kind,schedule)]
                hybrid = [r for r in rows if (r["layer"],r["method"]) in
                          ((0,account.BLOCK),(13,account.BLOCK),(27,"cap"))]
                assert len(hybrid)==3
                hybrid_totals = {k:total(r[k] for r in hybrid) for k in FIELDS}
                fixed = next(r for r in rows if r["layer"]=="all_three_layers" and r["method"]=="quadratic")
                fits.append({"phase":phase,"criterion":kind,"fine_publication":schedule,**hybrid_totals,
                             "hybrid_minus_fixed_quadratic_lifecycle_B":None if fixed["build_plus_cold_B"] is None
                               else hybrid_totals["build_plus_cold_B"]-fixed["build_plus_cold_B"]})
    index = {(r["layer"],r["phase"],r["criterion"],r["fine_publication"],r["method"]):r for r in liferows}
    for row in curves:
        if row["count"]==16:
            for m in METHODS:
                assert row[m]==index[row["layer"],"long_sixteen",row["criterion"],row["fine_publication"],m]["build_plus_cold_B"]
    comparisons = []
    for scope in SCOPES:
        for phase in account.PHASES:
            for kind in KINDS:
                for schedule in schedules:
                    for field in ("cold_sum_B","build_plus_cold_B"):
                        table = {m:index[scope,phase,kind,schedule,m][field] for m in METHODS}
                        nonmissing = all(v is not None for v in table.values())
                        best = [m for m in account.CONTROLS if table[m] == min(table[c] for c in account.CONTROLS)] if nonmissing else []
                        comparisons.append({"layer":scope,"phase":phase,"criterion":kind,"fine_publication":schedule,
                            "metric":field,"lowest_fixed_controls":best,"quadratic_margin_vs_lowest_control_B":
                            table[best[0]]-table["quadratic"] if best else None,
                            "same_fine_cap_minus_quadratic_B":table["cap"]-table["quadratic"] if nonmissing else None,
                            "same_fine_chord_minus_quadratic_B":table["chord"]-table["quadratic"] if nonmissing else None})
    counts = {"attempted_decisions":len(LAYERS)*len(POSITIONS)*len(KINDS)*len(FINE),"failed_decisions":len(failures)}
    counts["verified_heads"] = 2*(counts["attempted_decisions"]-len(failures))
    save(output/"summary.json",{"capture_manifest_sha256":MANIFEST,"old_summary_sha256":file_sha(OLD/"summary.json"),
        "outcomes":counts,"failures":failures,"fine_archives":histories,"lifecycles":liferows,
        "comparisons":comparisons,"descriptive_append_K_0_13_and_cap_27":fits})
    write_csv(output/"calls.csv",calls)
    write_csv(output/"lifecycle.csv",[{k:v for k,v in r.items() if k!="build_ledger"} for r in liferows])
    write_csv(output/"cumulative.csv",curves)
    write_csv(output/"heterogeneous.csv",fits)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipts",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    compute(args.receipts,args.output)
