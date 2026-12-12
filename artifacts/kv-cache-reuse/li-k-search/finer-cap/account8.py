"""Join newly measured uint8 calls with sealed four-bit and independently reproduced full-K controls."""
import argparse
import csv
from collections import Counter
from pathlib import Path

from upstream8 import (HERE, KINDS, LAYERS, LEAF, LINE, MANIFEST, POSITIONS, PREVIOUS,
                       ROW, account, file_sha, load_json, save)

FULL = (account.RAW,account.BLOCK,account.MATCH,account.WHOLE,account.NATIVE)
FOUR = ("cap","chord","quadratic",account.EAGER)
METHODS = (*FOUR,*FULL,"cap8")
METRICS = ("build_B","cold_sum_B","build_plus_cold_B","with_common_ingress_and_Q_output_B")
COMMON = ("common_original_KV_ingress_B","common_query_plus_output_B")
REVIEW = HERE.parent/"review"/"decode-workload"


def total(values):
    data = list(values)
    return None if any(x is None for x in data) else sum(data)


def write_table(path, rows):
    with path.open("w",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def table(path):
    with path.open() as source:
        return list(csv.DictReader(source))


def build8(writer,count,kind):
    charges = Counter(initial_descriptor_B=writer["initial_descriptor_B"])
    for event in writer["events"][:count]:
        charges.update(event["writer"])
        if kind == "RMS_value":
            charges.update(event["norm"])
    pages = (count+15)//16
    extent = writer["events"][count-1]["end_B"] if count else 0
    assert charges["frame_write_B"] == extent
    assert charges["directory_prior_line_read_B"] == LINE*(count-pages)
    assert charges["original_sealed_K_B"] == count*LEAF*ROW
    expected = count*LEAF*ROW + extent + LINE*(1+4*count-pages)
    if kind == "RMS_value":
        expected += count*LEAF*(ROW+2)
    assert sum(charges.values()) == expected
    return dict(charges)


def full_cold(backed,decision,kind):
    full = decision["controls"][kind]["full"]
    side = full["V_B"]+full["norm_B"]
    assert full["K_B"] == backed["rows"]*ROW
    assert full["norm_B"] == (2*decision["pool"] if kind == "RMS_value" else 0)
    return {account.RAW:full["K_B"]+side,account.BLOCK:backed[account.BLOCK]["cold_K_B"]+side,
            account.MATCH:backed[account.MATCH]["cold_K_B"]+side,
            account.WHOLE:backed[account.WHOLE]["winner"]["frame_B"]+side,
            account.NATIVE:backed["native_prefix"]["selected_B"]+side}


def compute(receipts,out):
    out.mkdir(parents=True,exist_ok=True)
    prior = load_json(PREVIOUS/"summary.json")
    indep = load_json(REVIEW/"accounting.json")
    assert prior["capture_manifest_sha256"] == MANIFEST and not prior["failures"]
    historical = {(str(r["layer"]),r["phase"],r["criterion"],r["method"]):r for r in prior["lifecycles"]
                  if r["fine_publication"] == "append_fine_frames"}
    reviewed = {}
    for period in indep["periods"]:
        if period["schedule"] == "requested_pools":
            for entry in [*period["layers"],period["all_three"]]:
                for method in FULL:
                    reviewed[str(entry.get("layer","all_three_layers")),period["phase"],period["criterion"],method] = entry["methods"][method]
    history_calls = {(int(r["layer"]),int(r["position"]),r["criterion"]):r for r in table(PREVIOUS/"calls.csv")
                     if r["fine_publication"] == "append_fine_frames"}
    history_curve = {(str(r["layer"]),r["criterion"],int(r["count"])):r for r in table(PREVIOUS/"cumulative.csv")
                     if r["fine_publication"] == "append_fine_frames"}
    calls,lifecycle,curves,mixed,trade,failures,archive_meta = [],[],[],[],[],[],{}
    builds = {}
    source_bills = {}
    actual = {}
    for layer in LAYERS:
        tag = f"{layer:02}"
        writer = load_json(receipts/f"writer-{tag}.json")
        native = load_json(receipts/f"receipt-{tag}.json")
        four = load_json(PREVIOUS/"results"/f"receipt-{tag}.json")
        backing = load_json(REVIEW/f"backing-{tag}.json")
        dec = load_json(REVIEW/f"decisions-{tag}.json")
        assert native["capture_manifest_sha256"] == four["capture_manifest_sha256"] == backing["capture_manifest_sha256"] == MANIFEST
        assert native["writer_sha256"] == file_sha(receipts/f"writer-{tag}.json")
        assert native["capture_layer_sha256"] == writer["capture_layer_sha256"] == dec["layer_sha256"]
        assert [c["position"] for c in native["calls"]] == list(POSITIONS)
        assert len(writer["events"]) == 127
        for old,new in zip(backing["fine_snapshots"],writer["events"],strict=True):
            assert (new["seal"],new["block_grid"],new["prefix_grid"],new["immutable_norm_sha256"]) == (
                old["seal"],old["key_grid"],old["cumulative_key_grid"],old["immutable_norm_packet_sha256"])
        archive_meta[layer] = {}
        for count in (31,127):
            events = writer["events"][:count]
            opts = Counter((e["selected"]["layout"],e["selected"]["encoding"]) for e in events)
            archive_meta[layer][count] = {**writer["queried_views"][str(count)],
                "selected_counts":{"row_literal":opts[0,0],"row_zlib9":opts[0,1],"coord_literal":opts[1,0],"coord_zlib9":opts[1,1]},
                "min_frame_B":min(e["selected"]["frame_B"] for e in events),
                "writer_two_deflate_inputs_B":sum(e["two_deflate_input_B"] for e in events),
                "writer_four_inverse_outputs_B":sum(e["four_inverse_output_B"] for e in events)}
            for kind in KINDS:
                builds[layer,count,kind] = build8(writer,count,kind)
        for c,old,back,gold in zip(native["calls"],four["calls"],backing["calls"],dec["calls"],strict=True):
            pos = c["position"]
            assert pos == old["position"] == back["position"] == gold["rows"]-1
            assert c["norm_wire_sha256"] == gold["norm_wire_sha256"]
            assert c["tail_rows"] == c["rows"]-c["eligible_blocks"]*LEAF
            for kind in KINDS:
                bounds = full_cold(back,gold,kind)
                for r in (v for v in old["decisions"] if v["criterion"] == kind):
                    assert r["method"] in FOUR and r["status"] == "issued"
                    bounds[r["method"]] = r["cold_B"]
                    source_bills[layer,pos,kind,r["method"]] = r["sources"]
                assert all(b == int(history_calls[layer,pos,kind][m]) for m,b in bounds.items())
                rec, = [v for v in c["decisions"] if v["criterion"] == kind]
                if rec["status"] == "issued":
                    bounds["cap8"] = rec["cold_B"]
                    assert rec["postdecision_gate_and_word_checks"] and sum(rec["sources"].values()) == rec["cold_B"]
                    assert rec["dense_support_check"]["checked_original_dots"] == c["eligible_blocks"]*LEAF*2
                    source_bills[layer,pos,kind,"cap8"] = rec["sources"]
                else:
                    failures.append({"layer":layer,"position":pos,"criterion":kind,"detail":rec.get("detail")})
                    bounds["cap8"] = None
                assert bounds.keys() == set(METHODS)
                actual[layer,pos,kind] = bounds
                calls.append({"layer":layer,"position":pos,"rows":pos+1,"criterion":kind,
                              **{k:bounds[k] for k in METHODS}})
        for phase, indices in account.PHASES.items():
            positions = [POSITIONS[i] for i in indices]
            n = positions[-1]+1
            count = (n-64)//LEAF
            for kind in KINDS:
                for method in METHODS:
                    reads = total(actual[layer,pos,kind][method] for pos in positions)
                    if method == "cap8":
                        build = sum(builds[layer,count,kind].values())
                    else:
                        prior_row = historical[str(layer),phase,kind,method]
                        assert prior_row["cold_sum_B"] == reads
                        build = prior_row["build_B"]
                        if method in FULL:
                            baseline = reviewed[str(layer),phase,kind,method]
                            assert all(prior_row[k] == baseline[k] for k in METRICS)
                    bill = total((build,reads))
                    ingress,qout = 2*ROW*n,1536*len(positions)
                    lifecycle.append({"layer":str(layer),"phase":phase,"criterion":kind,"method":method,
                        "build_B":build,"cold_sum_B":reads,"build_plus_cold_B":bill,
                        "with_common_ingress_and_Q_output_B":total((bill,ingress,qout)),
                        "common_original_KV_ingress_B":ingress,"common_query_plus_output_B":qout})
                for other in ("cap","quadratic"):
                    pairs = [(source_bills.get((layer,pos,kind,"cap8")),source_bills[layer,pos,kind,other]) for pos in positions]
                    if any(a is None for a,_ in pairs):
                        continue
                    sums = Counter()
                    for new,old in pairs:
                        for field in new:
                            sums[field] += new[field]-old[field]
                    build_delta = sum(builds[layer,count,kind].values())-historical[str(layer),phase,kind,other]["build_B"]
                    trade.append({"layer":str(layer),"phase":phase,"criterion":kind,"cap8_minus":other,
                        "build_delta_B":build_delta,**dict(sums),"lifecycle_delta_B":build_delta+sum(sums.values())})
        for kind in KINDS:
            for j in range(1,17):
                others = history_curve[str(layer),kind,j]
                new = total([sum(builds[layer,127,kind].values()),
                             *(actual[layer,pos,kind]["cap8"] for pos in POSITIONS[2:2+j])])
                curves.append({"layer":str(layer),"criterion":kind,"count":j,
                               **{m:int(others[m]) for m in METHODS if m!="cap8"},"cap8":new})
    layer_life = list(lifecycle)
    for phase in account.PHASES:
        for kind in KINDS:
            for method in METHODS:
                rows = [v for v in layer_life if (v["phase"],v["criterion"],v["method"]) == (phase,kind,method)]
                assert len(rows) == 3
                vals = {k:total(r[k] for r in rows) for k in (*METRICS,*COMMON)}
                if method != "cap8":
                    hist = historical["all_three_layers",phase,kind,method]
                    assert all(vals[k] == hist[k] for k in (*METRICS,*COMMON))
                lifecycle.append({"layer":"all_three_layers","phase":phase,"criterion":kind,"method":method,**vals})
            combos = [("prior_append_0_13_cap4_27",[account.BLOCK,account.BLOCK,"cap"]),
                      ("append_0_13_cap8_27",[account.BLOCK,account.BLOCK,"cap8"])]
            relevant = [r for r in layer_life if (r["phase"],r["criterion"]) == (phase,kind)]
            if all(r["build_plus_cold_B"] is not None for r in relevant):
                oracle = [min((r for r in relevant if r["layer"] == str(layer)),
                              key=lambda r:(r["build_plus_cold_B"],METHODS.index(r["method"])))["method"] for layer in LAYERS]
                combos.append(("observed_minimum_by_layer",oracle))
            for label,choices in combos:
                rows = [r for r in relevant if r["method"] == choices[LAYERS.index(int(r["layer"]))]]
                assert len(rows) == 3
                mixed.append({"phase":phase,"criterion":kind,"descriptive_choice":label,
                              **{f"layer_{l}":m for l,m in zip(LAYERS,choices,strict=True)},
                              **{k:total(r[k] for r in rows) for k in METRICS}})
    initial_trade = list(trade)
    for phase in account.PHASES:
        for kind in KINDS:
            for method in ("cap","quadratic"):
                rows = [r for r in initial_trade if (r["phase"],r["criterion"],r["cap8_minus"]) == (phase,kind,method)]
                if len(rows) == 3:
                    trade.append({"layer":"all_three_layers","phase":phase,"criterion":kind,"cap8_minus":method,
                                  **{k:sum(r[k] for r in rows) for k in rows[0] if k.endswith("_B")}})
    layer_curves = list(curves)
    for kind in KINDS:
        for j in range(1,17):
            rows = [r for r in layer_curves if (r["criterion"],r["count"]) == (kind,j)]
            curves.append({"layer":"all_three_layers","criterion":kind,"count":j,
                           **{m:total(r[m] for r in rows) for m in METHODS}})
    for r in (r for r in curves if r["count"] == 16):
        for method in METHODS:
            full, = [l for l in lifecycle if (l["layer"],l["phase"],l["criterion"],l["method"])
                     == (r["layer"],"long_sixteen",r["criterion"],method)]
            assert r[method] == full["build_plus_cold_B"]
    conditions = []
    for phase in account.PHASES:
        for kind in KINDS:
            rows = [r for r in lifecycle if (r["layer"],r["phase"],r["criterion"]) == ("all_three_layers",phase,kind)]
            lookup = {r["method"]:r for r in rows}
            if any(r["build_plus_cold_B"] is None for r in rows):
                continue
            entry = {"phase":phase,"criterion":kind}
            for metric in ("cold_sum_B","build_plus_cold_B"):
                entry[metric] = {"lowest_fixed_methods":[m for m in METHODS if lookup[m][metric]==min(r[metric] for r in rows)],
                    "cap8_minus_each_prior_method_B":{m:lookup["cap8"][metric]-lookup[m][metric] for m in METHODS if m!="cap8"}}
            conditions.append(entry)
    write_table(out/"calls.csv",calls)
    write_table(out/"lifecycle.csv",lifecycle)
    write_table(out/"cumulative.csv",curves)
    write_table(out/"heterogeneous.csv",mixed)
    if trade:
        write_table(out/"tradeoffs.csv",trade)
    save(out/"summary.json",{"capture_manifest_sha256":MANIFEST,"prior_append_fine_manifest_sha256":file_sha(PREVIOUS/"SHA256SUMS"),
        "full_K_independent_accounting_sha256":file_sha(REVIEW/"accounting.json"),
        "attempted_two_head_decisions":len(calls),"issued_two_head_decisions":len(calls)-len(failures),
        "failures":failures,"archive_sizes":archive_meta,"build_ledgers":{
            str(l):{str(c):{k:builds[l,c,k] for k in KINDS} for c in (31,127)} for l in LAYERS},
        "aggregate_fixed_comparisons":conditions,"reported_methods":list(METHODS)})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipts",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    compute(args.receipts,args.output)
