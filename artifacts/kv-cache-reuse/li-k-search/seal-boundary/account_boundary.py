"""Price from-empty and cold traffic on the registered sparse chronological query schedules."""
import argparse
from collections import Counter
import csv
from pathlib import Path

from schedule import (BLOCK, BURSTS, CAP, HERE, KINDS, LAYERS, METHODS, NEW, OLD_LONG, OLD_MANIFEST,
                      QUAD, RAW, ROUTE, SEARCH, WHOLE, file_sha, load, save)

MIX = "preselected_layer_route"
COSTS = ("build_B", "cold_sum_B", "build_plus_cold_B", "common_original_KV_ingress_B",
         "common_Q_and_FP32_output_B", "including_common_B")
PHASES = {"new_32": NEW, "burst_1": BURSTS[0], "burst_2": BURSTS[1],
          "burst_1_pre": BURSTS[0][:8], "burst_1_post": BURSTS[0][8:],
          "burst_2_pre": BURSTS[1][:8], "burst_2_post": BURSTS[1][8:],
          "old_16_reference": OLD_LONG, "combined_48": OLD_LONG+NEW}


def total(values):
    values = list(values)
    return None if any(x is None for x in values) else sum(values)


def csvrows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def write_table(path, rows):
    with path.open("w", newline="") as dest:
        writer = csv.DictWriter(dest, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def old_calls(layer):
    four = load(SEARCH/"append-fine"/"results"/f"receipt-{layer:02}.json")
    cap = load(SEARCH/"finer-cap"/"results"/f"receipt-{layer:02}.json")
    independent = load(SEARCH/"review"/"append-fine"/f"full-issuer-{layer:02}.json")
    assert four["capture_manifest_sha256"] == cap["capture_manifest_sha256"] == independent["capture"] == OLD_MANIFEST
    independent = {(r["position"],r["criterion"],r["method"]):r for r in independent["calls"]}
    historical = {(int(r["position"]),r["criterion"]):r for r in csvrows(SEARCH/"finer-cap"/"calls.csv")
                  if int(r["layer"]) == layer}
    result = {}
    for before, wider in zip(four["calls"][2:],cap["calls"][2:],strict=True):
        pos = before["position"]
        assert pos == wider["position"] and pos in OLD_LONG
        for kind in KINDS:
            q, = [v for v in before["decisions"] if (v["method"],v["criterion"]) == (QUAD,kind)]
            c, = [v for v in wider["decisions"] if (v["method"],v["criterion"]) == (CAP,kind)]
            assert q["status"] == c["status"] == "issued"
            result[pos,kind] = {QUAD:q["cold_B"], CAP:c["cold_B"],
                               **{m:sum(independent[pos,kind,m]["bill"].values()) for m in (BLOCK,WHOLE,RAW)}}
            assert all(int(historical[pos,kind][m]) == cost for m,cost in result[pos,kind].items())
    b = load(SEARCH/"review"/"decode-workload"/f"backing-{layer:02}.json")
    assert b["capture_manifest_sha256"] == OLD_MANIFEST
    whole = {r["position"]: {"whole_prefix_original_K_reads_B":r["rows"]*256,
             "whole_prefix_selected_frame_writes_B":r[WHOLE]["winner"]["frame_B"]} for r in b["calls"][2:]}
    return result, whole, b["blocks"]


def append_bill(events, count, initial, key_name):
    chosen = events[:count]
    assert len(chosen) == count and chosen[-1]["seal"] == count
    ledger = Counter(initial_descriptor_B=initial)
    for event in chosen:
        ledger.update(event["writer"])
    pages = (count+15)//16
    assert ledger["frame_write_B"] == chosen[-1]["end_B"]
    assert ledger[key_name] == count*32768 and ledger["directory_prior_line_read_B"] == (count-pages)*128
    assert sum(ledger.values()) == count*32768+chosen[-1]["end_B"]+128*(1+4*count-pages)
    return ledger


def build(layer, method, kind, positions, book):
    fine, full, whole = book[layer]
    n = positions[-1]+1
    g, b = (n-64)//128, n//128
    if method in (QUAD,CAP):
        events = fine["events"][method]
        ledger = append_bill(events,g,fine["initial"][method]["initial_descriptor_B"],"original_sealed_K_B")
        if method == QUAD:
            spectrum = Counter(initial_spectral_descriptor_B=fine["initial"][method]["initial_spectral_descriptor_B"])
            for e in events[:g]:
                spectrum.update(e["spectral"])
            assert spectrum["spectral_immutable_mean_writes_B"] == 256*g
            assert spectrum["spectral_prior_radius_line_reads_B"] == 128*(g-(g+63)//64)
            ledger.update(spectrum)
        norm = [r["norm"] for r in events[:g]]
    else:
        ledger = Counter()
        if method == BLOCK:
            ledger = append_bill(full["append_blocks"],b,full["initial_append_descriptor_B"],"original_K_refetch_B")
        if method == WHOLE:
            for pos in positions:
                ledger.update(whole[pos])
        norm = [r["writer"] for r in full["norm_events"][method][:g]]
    if kind == KINDS[1]:
        for cost in norm:
            ledger.update(cost)
        assert ledger["original_V_read_for_sealed_norms_B"] == 32768*g
        assert ledger["immutable_norm_writes_B"] == 256*g
    assert all(k.endswith("_B") and v%128 == 0 for k,v in ledger.items())
    return dict(ledger)


def resources(rec,layer,pos):
    kind,m = rec["criterion"],rec["method"]
    base = {"layer":layer,"position":pos,"criterion":kind,"method":m,"status":rec["status"]}
    metrics = {"cold_backing_B":None,"decoded_index_or_full_K_B":None,"source_row_cache_payload_B":None,
               "largest_V_gather_B":None,"largest_original_K_gather_B":None,"named_common_capacity_B":None,
               "compact_private_peak_bound_B":None,"compact_private_logical_accesses_B":None,
               "full_issuer_integer_K_materialization_B":None,"full_issuer_dot_and_tick_tables_B":None,
               "support_coordinate_terms":None,"max_dense_RMS_error_upper_x1e8":None,
               "max_dense_omitted_fraction_upper":None}
    if rec["status"] == "issued":
        metrics["cold_backing_B"] = rec["cold_B"]
        values = rec["heads"]
        metrics["max_dense_RMS_error_upper_x1e8"] = max(h["dense_original_RMS_error_upper_times_1e8"] for h in values)
        def mass(h):
            a = h["retained_lower_ticks"] if m in (CAP,QUAD) else h["retained_floor"]
            u = h["dense_omitted_upper_ticks"]
            return u/(a+u)
        metrics["max_dense_omitted_fraction_upper"] = max(map(mass,values))
        if m in (CAP,QUAD):
            view = rec["cold_archive"]
            metrics["source_row_cache_payload_B"] = rec.get("source_port_cache_payload_B",rec.get("source_port_caches_B"))
            metrics["largest_V_gather_B"] = rec["max_V_gather_payload_B"]
            metrics["largest_original_K_gather_B"] = rec["max_K_gather_payload_B"]
            metrics["named_common_capacity_B"] = rec["common_scratch"]["sum_named_common_buffers_B"]
            metrics["decoded_index_or_full_K_B"] = view.get("retained_decoded_block_payload_B",view.get("legacy_decoded_payload_B"))
            metrics["compact_private_peak_bound_B"] = metrics["compact_private_logical_accesses_B"] = 0
            if m == QUAD:
                priv = rec["compact_private_scratch"]
                metrics["compact_private_peak_bound_B"] = priv["private_buffer_peak_including_fused_tile_upper_B"]
                metrics["compact_private_logical_accesses_B"] = priv["private_accesses"]["logical_total_B"]
            else:
                metrics["support_coordinate_terms"] = rec["opening"]["support_code_by_head_coordinate_terms"]
        else:
            mat = rec["named_materializations_B"]
            metrics["source_row_cache_payload_B"] = rec["source_V_cache_payload_B"]
            metrics["largest_V_gather_B"] = rec["max_V_gather_B"]
            metrics["decoded_index_or_full_K_B"] = mat["materialized_decoded_K_B"]
            metrics["full_issuer_integer_K_materialization_B"] = mat["int64_decoded_K_B"]
            metrics["full_issuer_dot_and_tick_tables_B"] = mat["native_two_head_dot_table_B"]+mat["two_head_lower_upper_ticks_B"]
    return {**base,**metrics}


def collect(receipts,capture,overlap):
    assert overlap["identical"] and overlap["verified_prefix_rows"] == 16400
    manifest = file_sha(capture/"manifest.json")
    assert overlap["new_manifest_sha256"] == manifest and overlap["old_manifest_sha256"] == OLD_MANIFEST
    actual, book, resource, failed, boundaries = {}, {}, [], [], {}
    for layer in LAYERS:
        home = receipts/f"layer-{layer:02}"
        f, k = load(home/"fine"/"writer.json"),load(home/"full"/"writer.json")
        fr, kr = load(home/"fine"/"receipt.json"), load(home/"full"/"receipt.json")
        assert fr["writer_sha256"] == file_sha(home/"fine"/"writer.json")
        assert kr["writer_sha256"] == file_sha(home/"full"/"writer.json")
        assert all(r["capture_manifest_sha256"] == manifest for r in (f,k,fr,kr))
        assert len(k["append_blocks"]) == len(f["events"][CAP]) == len(f["events"][QUAD]) == 129
        previous, oldw, oldblocks = old_calls(layer)
        for o,n in zip(oldblocks,k["append_blocks"][:128],strict=True):
            assert o["winner"] == n["winner"] and o["candidates"] == n["candidates"]
            assert (o["writer"],o["end_byte"],o["original_words_sha256"]) == (n["writer"],n["end_B"],n["original_words_sha256"])
        for m,name in ((QUAD,"append-fine"),(CAP,"finer-cap")):
            ref = load(SEARCH/name/"results"/f"writer-{layer:02}.json")
            for o,n in zip(ref["events"],f["events"][m][:127],strict=True):
                assert o["writer"] == n["writer"] and o["frame_stream_sha256"] == n["frame_stream_sha256"]
                assert (o["selected"],o["candidates"],o["norm"]) == (n["selected"],n["candidates"],n["norm"])
                if m == QUAD:
                    assert o["spectral"] == n["spectral"]
        assert all(file_sha(home/p/"norms.bin") == file_sha(home/"fine"/"norms.bin") for p in ("full","fine"))
        cuts = []
        for g in (127,128,129):
            e4,e8,eb = f["events"][QUAD][g-1],f["events"][CAP][g-1],k["append_blocks"][g-1]
            for e in (e4,e8,eb):
                assert e["writer"]["directory_prior_line_read_B"] == (128 if (g-1)%16 else 0)
            view = f["snapshots"][str(g)]
            assert view[CAP]["source_bytes"]["fine_directory_B"] == view[QUAD]["sources"]["fine_directory_B"] == 128*((g+15)//16)
            assert e4["norm"] == e8["norm"] == k["norm_events"][RAW][g-1]["writer"]
            cuts.append({"count":g,"fine_eligible_at_rows":g*128+64,"full_eligible_at_rows":g*128,
                "occupied_directory_B":128*((g+15)//16),"prior_directory_line_read_B":e4["writer"]["directory_prior_line_read_B"],
                "prior_spectral_radius_line_read_B":e4["spectral"]["spectral_prior_radius_line_reads_B"],
                "cap8_frame_B":e8["writer"]["frame_write_B"],"quadratic_frame_B":e4["writer"]["frame_write_B"],
                "append_K_frame_B":eb["writer"]["frame_write_B"],"cap8_cold_index_B":view[CAP]["cold_fine_B"],
                "quadratic_cold_index_B":view[QUAD]["cold_fine_B"],"norm_prefix_B":view["norm_B"]})
        boundaries[layer] = cuts
        actual.update({(layer,pos,kind):cost for (pos,kind),cost in previous.items()})
        newwhole = {r["position"]: r["writer"] for r in k["whole_prefixes"]}
        assert tuple(newwhole) == NEW
        book[layer] = (f,k,{**oldw,**newwhole})
        assert len(fr["calls"]) == len(kr["calls"]) == 32
        for pos,fc,kc in zip(NEW,fr["calls"],kr["calls"],strict=True):
            assert pos == fc["position"] == kc["position"] and fc["rows"] == kc["rows"] == pos+1
            assert fc["fine_blocks"] == kc["fine_blocks"] == (pos+1-64)//128 and kc["full_blocks"] == (pos+1)//128
            for kind in KINDS:
                costs = {}
                for r in [*fc["decisions"],*kc["decisions"]]:
                    if r["criterion"] != kind:
                        continue
                    m = r["method"]
                    assert m not in costs
                    resource.append(resources(r,layer,pos))
                    if r["status"] == "issued":
                        costs[m] = r["cold_B"]
                        assert r["postdecision_gate_and_word_checks"] and sum(r["sources"].values()) == costs[m]
                        assert all(v >= 0 and v%128 == 0 for v in r["sources"].values())
                    else:
                        costs[m] = None
                        failed.append({"layer":layer,"position":pos,"method":m,"criterion":kind,
                                       "exception":r["exception"],"detail":r["detail"]})
                assert set(costs) == set(METHODS)
                actual[layer,pos,kind] = costs
    return actual,book,resource,failed,boundaries


def compute(receipts,capture,overlap_path,out):
    out.mkdir(parents=True,exist_ok=True)
    overlap = load(overlap_path)
    actual,book,resource,failures,boundaries = collect(receipts,capture,overlap)
    calls = [{"layer":l,"position":pos,"rows":pos+1,"fine_blocks":(pos+1-64)//128,"full_blocks":(pos+1)//128,
              "criterion":k, **{m:actual[l,pos,k][m] for m in METHODS}} for l in LAYERS for pos in NEW for k in KINDS]
    write_table(out/"calls.csv",calls)
    write_table(out/"resources.csv",resource)
    save(out/"boundaries.json",boundaries)
    old_life = {(r["layer"],r["criterion"],r["method"]):r for r in csvrows(SEARCH/"finer-cap"/"lifecycle.csv")
                if r["phase"] == "long_sixteen"}
    life,curves,builds = [],[],[]
    for phase,positions in PHASES.items():
        for kind in KINDS:
            for count in range(1,len(positions)+1):
                subset = positions[:count]
                pos = subset[-1]
                scores = {}
                for l in LAYERS:
                    for method in METHODS:
                        led = build(l,method,kind,subset,book)
                        price = sum(led.values())
                        cold = total(actual[l,p,kind][method] for p in subset)
                        work = total((price,cold))
                        ingress, qout = 512*(pos+1),1536*len(subset)
                        costs = dict(zip(COSTS,(price,cold,work,ingress,qout,total((work,ingress,qout))),strict=True))
                        scores[l,method] = costs
                        if count == len(positions):
                            builds.append({"phase":phase,"layer":l,"method":method,"criterion":kind,"build_ledger":led})
                for l in (*LAYERS,"all"):
                    methods = METHODS if l != "all" else (*METHODS,MIX)
                    prefix = {"phase":phase,"layer":l,"criterion":kind,"count":count,"last_position":pos}
                    curve = dict(prefix)
                    for m in methods:
                        if l == "all":
                            rows = [scores[i,ROUTE[i] if m == MIX else m] for i in LAYERS]
                            costs = {k:total(r[k] for r in rows) for k in COSTS}
                        else:
                            costs = scores[l,m]
                        curve[m] = costs["build_plus_cold_B"]
                        if count == len(positions):
                            life.append({**prefix,"method":m,**costs})
                            if phase == "old_16_reference" and m != MIX:
                                old = old_life["all_three_layers" if l == "all" else str(l),kind,m]
                                for k in ("build_B","cold_sum_B","build_plus_cold_B"):
                                    assert costs[k] == int(old[k]), (l,kind,m,k)
                    if l != "all":
                        curve[MIX] = None
                    curves.append(curve)
    write_table(out/"lifecycle.csv",life)
    write_table(out/"cumulative.csv",curves)
    save(out/"build-ledgers.json",builds)
    save(out/"summary.json",{"capture_manifest_sha256":overlap["new_manifest_sha256"],
        "required_new_two_head_decisions":len(resource), "failed_new_decisions":failures,
        "routing_by_layer":ROUTE, "lifecycle":life,
        "old_16_cold_source":"Per-call cap8, quad and three independently reissued full-K receipts; exact word and construction overlap rechecked.",
        "raw_rows_per_stream":16583,"fine_seals_per_layer":129,"immediate_full_seals_per_layer":129})


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("receipts",type=Path)
    ap.add_argument("capture",type=Path)
    ap.add_argument("overlap",type=Path)
    ap.add_argument("output",type=Path)
    a=ap.parse_args()
    compute(a.receipts,a.capture,a.overlap,a.output)
