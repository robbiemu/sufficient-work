"""Independent component-level costs on the sealed workload. No new author receipt or new summary is read."""
import argparse
from collections import Counter
from pathlib import Path

import streams
from streams import HERE, LAYERS, POSITIONS, PREVIOUS, read, write

KINDS = ("mass_1_over_40", "RMS_value")
NEW = "append_fine"
REQUESTED = "old_requested"
EVERY = "old_every_seal"
FORMATS = (NEW, REQUESTED, EVERY)
FINE = ("cap", "chord", "quadratic", "fine_eager")
FULL = ("raw_K", "append_complete_blocks", "append_frozen_pool", "whole_prefix_seven", "whole_prefix_native")
METHODS = FINE+FULL
PERIODS = {"early_two":(0, 2), "long_sixteen":(2, 18), "all_eighteen":(0, 18)}


def control_cold(back, prior, j, kind):
    raw = back["calls"][j]
    dec = prior["calls"][j]
    issuer = dec["controls"][kind]["full"]
    n = POSITIONS[j]+1
    assert n == raw["rows"] == dec["rows"]
    pool = ((n-64)//128)*128
    assert pool == dec["pool"]
    tail_V_B = 256*(n-pool)
    assert issuer["V_B"] == 256*issuer["V_rows"] >= tail_V_B
    extra = {"selected_original_V_B":issuer["V_B"], "norm_B":2*pool if kind==KINDS[1] else 0}
    assert issuer["norm_B"] == extra["norm_B"]
    result = {"raw_K":{"raw_K_B":n*256, **extra}}
    for name in ("append_complete_blocks","append_frozen_pool"):
        g = n//128 if name=="append_complete_blocks" else pool//128
        item = raw[name]
        chosen = back["blocks"][:g]
        frame_B = sum(b["winner"]["frame_B"] for b in chosen)
        assert frame_B == chosen[-1]["end_byte"]
        key_bill = {"descriptor_B":128, "directory_B":128*((g+15)//16), "all_immutable_frames_B":frame_B,
                    "unsealed_original_K_B":256*(n-128*g)}
        assert item["sources"] == key_bill and item["cold_K_B"] == sum(key_bill.values())
        assert item["decoded_K_B"] == 256*n
        assert item["decoded_K_sha256"] == raw["whole_prefix_seven"]["original_words_sha256"] == raw["native_prefix"]["decoded_sha256"]
        result[name] = {**key_bill, **extra}
    picks = raw["whole_prefix_seven"]["candidates"]
    selected = min(picks, key=lambda x: (x["frame_B"],x["id"]))
    assert len(picks) == 7 and selected == raw["whole_prefix_seven"]["winner"]
    result["whole_prefix_seven"] = {"selected_K_frame_B":selected["frame_B"], **extra}
    result["whole_prefix_native"] = {"selected_K_native_B":raw["native_prefix"]["selected_B"], **extra}
    return result


def collect_cold(ports, local, back, dec):
    out = {}
    rows = {(r["position"],r["criterion"],r["arm"]):r for r in ports["calls"]}
    assert len(rows) == len(ports["calls"]) == 18*2*4
    for j,pos in enumerate(POSITIONS):
        g = (pos+1-64)//128
        old_size = back["fine_snapshots"][g-1]["global_snapshot_write_B"]
        assert local["views"][str(g)]["legacy"]["global_frame_B"] == old_size
        for kind in KINDS:
            full = control_cold(back, dec, j, kind)
            for fmt in FORMATS:
                method_bills = dict(full)
                for arm in FINE:
                    measured = rows[pos,kind,arm]
                    b = measured["bill"]
                    paid_frame = {name:b[name] for name in ("descriptor_B","directory_B","frames_B")}
                    assert paid_frame == local["views"][str(g)]["index"]["sources"]
                    independent = dec["calls"][j]
                    assert b["spectral_B"] == (independent["spectral_B"] if arm in ("chord","quadratic") else 0)
                    assert b["norm_B"] == (2*g*128 if kind==KINDS[1] else 0) and b["tape_B"] == 0
                    side = {name:b[name] for name in ("original_K_B","original_V_B","spectral_B","norm_B","tape_B")}
                    interface = paid_frame if fmt == NEW else {"global_fine_B":old_size}
                    method_bills[arm] = {**side, **interface}
                    if fmt == NEW:
                        assert sum(method_bills[arm].values()) == measured["total_B"]
                out[j,kind,fmt] = method_bills
    return out


def build_bill(local, back, js, kind, method, fmt):
    ns = [POSITIONS[j]+1 for j in js]
    g = (ns[-1]-64)//128
    events = local["events"][:g]
    assert len(events)==g and events[-1]["seal_at_rows"] <= ns[-1] < events[-1]["seal_at_rows"]+128
    initial = local["initial_writes_B"]
    bill = Counter()
    if kind == KINDS[1]:
        initial_norm = initial["norm"]
        assert initial_norm==0
        for ev in events:
            bill.update({"norm_"+k:v for k,v in ev["writes"]["norm"].items()})
    if method in FINE:
        if method in ("chord","quadratic"):
            bill["spectral_initial_B"] = initial["spectral"]
            for ev in events:
                bill.update({"spectral_"+k:v for k,v in ev["writes"]["spectral"].items()})
        if fmt == NEW:
            bill["fine_initial_B"] = initial["fine"]
            for ev in events:
                bill.update({"fine_"+k:v for k,v in ev["writes"]["fine"].items()})
        else:
            bill["fine_initial_B"] = 128
            for ev in events:
                # The previous format persists raw cells first, then publishes its complete snapshot separately.
                bill["fine_original_K_B"] += ev["writes"]["fine"]["original_K_B"]
                bill["raw_fine_block_write_B"] += 8704
                bill["fine_descriptor_read_B"] += 128
                bill["fine_descriptor_write_B"] += 128
            publish = sorted({(n-64)//128 for n in ns}) if fmt == REQUESTED else list(range(1,g+1))
            for count in publish:
                old = back["fine_snapshots"][count-1]
                assert old["raw_snapshot_read_B"] == 128+8704*count
                bill["raw_complete_index_read_B"] += old["raw_snapshot_read_B"]
                bill["global_complete_index_write_B"] += old["global_snapshot_write_B"]
    elif method in ("append_complete_blocks","append_frozen_pool"):
        blocks = ns[-1]//128 if method == "append_complete_blocks" else g
        bill["full_K_initial_B"] = 128
        for i,b in enumerate(back["blocks"][:blocks]):
            expected = {"original_K_refetch_B":32768, "frame_write_B":b["winner"]["frame_B"],
                        "descriptor_prior_read_B":128, "descriptor_write_B":128,
                        "directory_prior_line_read_B":128*int(i%16!=0), "directory_line_write_B":128}
            assert b["writer"] == expected
            bill.update({"full_K_"+k:v for k,v in expected.items()})
    elif method in ("whole_prefix_seven","whole_prefix_native"):
        for j,n in zip(js,ns,strict=True):
            cold = back["calls"][j]
            stream = cold["whole_prefix_seven"]["winner"]["frame_B"] if method == "whole_prefix_seven" else cold["native_prefix"]["selected_B"]
            bill["original_K_entire_prefix_B"] += n*256
            bill["publication_entire_prefix_B"] += stream
    else:
        assert method=="raw_K"
    return dict(bill)


def phase(local, back, calls, js, kind, fmt):
    n = POSITIONS[js[-1]]+1
    common = {"common_KV_ingress_B":512*n, "common_Q_and_FP32_output_B":1536*len(js)}
    result = {}
    for method in METHODS:
        built = build_bill(local,back,js,kind,method,fmt)
        cold = sum(sum(calls[j,kind,fmt][method].values()) for j in js)
        total = cold+sum(built.values())
        result[method] = {"build_B":sum(built.values()),"build_components":built,"cold_B":cold,"life_B":total,
                          "inclusive_B":total+sum(common.values())}
    return result, common


def sum_method(cells):
    return {k:sum(r[k] for r in cells) for k in ("build_B","cold_B","life_B","inclusive_B")}


def run(path):
    cases, phases, series = [],[],[]
    for layer in LAYERS:
        local = read(path/f"streams-{layer:02}.json")
        ports = read(path/f"ports-{layer:02}.json")
        prior = read(PREVIOUS/f"decisions-{layer:02}.json")
        back = read(PREVIOUS/f"backing-{layer:02}.json")
        assert {local["capture"],ports["capture"],prior["capture_manifest_sha256"],back["capture_manifest_sha256"]} == {streams.CAP_DIGEST}
        calls = collect_cold(ports,local,back,prior)
        for (j,kind,fmt),supplied in calls.items():
            if fmt != EVERY:
                cases.append({"layer":layer,"position":POSITIONS[j],"criterion":kind,"format":fmt,"bills":supplied})
        for label,(start,stop) in PERIODS.items():
            for kind in KINDS:
                for fmt in FORMATS:
                    part, common = phase(local,back,calls,list(range(start,stop)),kind,fmt)
                    phases.append({"layer":layer,"phase":label,"criterion":kind,"format":fmt,"methods":part,"common":common})
        for k in range(1,17):
            for kind in KINDS:
                part, _ = phase(local,back,calls,list(range(2,k+2)),kind,NEW)
                series.append({"layer":layer,"completed":k,"criterion":kind,
                               "methods":{m:r["life_B"] for m,r in part.items()}})
    for label in PERIODS:
        for kind in KINDS:
            for fmt in FORMATS:
                part = [r for r in phases if (r["phase"],r["criterion"],r["format"]) == (label,kind,fmt)]
                assert len(part)==3
                summed = {m:sum_method([r["methods"][m] for r in part]) for m in METHODS}
                order = sorted(summed,key=lambda m:summed[m]["life_B"])
                phases.append({"layer":"all","phase":label,"criterion":kind,"format":fmt,"methods":summed,
                               "fixed_lifecycle_order":order,
                               "common":{n:sum(r["common"][n] for r in part) for n in part[0]["common"]}})
    for k in range(1,17):
        for kind in KINDS:
            prefix = [r for r in series if r["completed"]==k and r["criterion"]==kind]
            assert len(prefix)==3
            series.append({"layer":"all","criterion":kind,"completed":k,
                           "methods":{m:sum(r["methods"][m] for r in prefix) for m in METHODS}})
    choices = {0:"append_complete_blocks",13:"append_complete_blocks",27:"cap"}
    mixed = []
    for label in PERIODS:
        for kind in KINDS:
            selected = [r for r in phases if (r["phase"],r["criterion"],r["format"]) == (label,kind,NEW)]
            by_layer = {r["layer"]:r for r in selected}
            got = sum_method([by_layer[l]["methods"][m] for l,m in choices.items()])
            fixed = by_layer["all"]["methods"]["quadratic"]
            mixed.append({"phase":label,"criterion":kind,"sum":got,"fixed_quadratic_minus_mixed_B":
                          {k:fixed[k]-got[k] for k in got}})
    return {"capture":streams.CAP_DIGEST,"method_order":list(METHODS),"per_call_costs":cases,"phases":phases,
            "long_running_totals":series,"mixed_0_13_append_27_cap":mixed}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--receipts", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    write(a.output,run(a.receipts))
