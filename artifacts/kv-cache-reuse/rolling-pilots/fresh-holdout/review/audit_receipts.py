#!/usr/bin/env python3
"""Check the frozen later-window receipts using independent integer byte accounting."""
import hashlib
import json
import math
from pathlib import Path
import sys

TOP = Path(sys.argv[1])
OFFSETS = (0, 1, 16, 48, 80, 112, 126, 127, 128, 144, 176, 208, 240, 254, 255, 256,
           272, 304, 336, 368, 382, 383)
GROUPS = {17: (0, 3), 0: (0, 3), 35: (0, 3)}
POOL_PHASES = {65024: 0, 65152: 127, 65280: 255, 65408: 383}
LINE, KROW, PAGE = 128, 256, 128


def read(path):
    return json.loads(path.read_bytes())


def fhash(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def ceil_line(value):
    return -(-value // LINE) * LINE


def prove_bill(row):
    p = row["progressive"]
    s = row["shorter_prefix"]
    off = row["offset"]
    n = 65089 + off
    m = (n - 64) // PAGE * PAGE
    assert (p["offset"], p["pool"], p["tail"]) == (off, m, n - m)
    assert all(0 <= j < 161 for j in p["stops"]) and not p["fallback"]
    assert p["paid_K_B"] == sum(p[k] for k in ("base_B", "fine_B", "rank_B", "directory_B")) + (n - m) * KROW
    assert p["base_B"] == (m // PAGE) * 512 + 48 * m
    assert p["directory_B"] == ceil_line(8 * (m//PAGE + 1))
    assert p["common_V_B"] == (p["sampled_rows"] + n - m) * KROW
    assert s["paid_K_B"] == sum(s[k] for k in ("base_B", "fourth_B", "rank_B", "tail_B", "row_directory_B", "page_directory_B")) + sum(s["addressed_plane_B"].values())
    assert s["base_B"] == (m // PAGE) * 512 + 32*m
    assert p["rank_row_mask_sha256"] == s["reveal_mask_sha256"]
    assert s["published_B"] == p["published_backing_B"] + ceil_line((m//8)*2)
    assert s["page_directory_B"] == p["directory_B"] and s["rank_B"] == p["rank_B"] and s["fourth_B"] == p["fine_B"]
    assert s["margin_B"] == p["signed_K_B"] - s["paid_K_B"]
    assert p["K_margin_B"] == p["signed_K_B"] - p["paid_K_B"]
    assert s["saving_vs_progressive_B"] == p["paid_K_B"] - s["paid_K_B"]


def read_records():
    manifest = read(TOP / "capture" / "capture-manifest.json")
    groups = {}
    for layer in range(36):
        for group in GROUPS.get(layer, (0,)):
            name = f"L{layer:02d}-G{group}.json"
            d = read(TOP / "fresh-transfer" / name)
            schedule = OFFSETS if layer in GROUPS else (0, 383)
            assert d["offsets"] == list(schedule)
            assert (d["layer"], d["group"], d["fresh_capture"]) == (layer, group, manifest["id"])
            assert d["archive_sha256"] == manifest["layer_file_sha256"][f"layer_{layer:02d}.npz"]
            assert d["analytic"]
            assert set(map(int, d["phase"])) == set(POOL_PHASES)
            assert [x["offset"] for x in d["rows"]] == list(schedule)
            for r in d["rows"]:
                prove_bill(r)
            groups[(layer, group)] = d
    return groups


def target(groups, group):
    reference = groups[17,group]
    matched = read(TOP / "fresh-rolling" / f"L17-G{group}.json")
    assert {k:v for k,v in matched.items() if k != "rows"} == {k:v for k,v in reference.items() if k != "rows"}
    fp = read(TOP / f"fresh-fp32-g{group}.json")
    assert fp["archive_sha256"] == matched["archive_sha256"]
    reads = {k:[] for k in ("signed_key", "signed_total", "3+1_key", "3+1_total", "2+1+1_key", "2+1+1_total",
                             "rolling_key", "rolling_total", "raw_key")}
    margins = {k:[] for k in ("signed-3+1", "signed-2+1+1", "rolling_key-3+1", "rolling_key-2+1+1",
                               "rolling_total-3+1", "rolling_total-2+1+1", "3+1-2+1+1")}
    work_keys = ("score_cert_and_event_arrays_B", "mark_states", "cap_checks", "peak_frontier")
    work = {k:[] for k in work_keys}
    rolling_seals = {}
    split_capacity = []
    signed_capacity = []
    prog_capacity = []
    rolling_capacity = []
    upper, errors = [], []
    for base, row, a in zip(reference["rows"], matched["rows"], fp["checks"], strict=True):
        assert {k:v for k,v in base.items() if k != "rolling"} == {k:v for k,v in row.items() if k != "rolling"}
        off = row["offset"]
        p, s, r, b = row["progressive"], row["shorter_prefix"], row["rolling"], a["actual_read_bill"]
        assert (a["group"], a["offset"], a["stops"]) == (group, off, p["stops"]) and a["issue"]
        assert len(a["upper_RMS"]) == len(a["posthoc"]["empirical_only_error_RMS"]) == 4
        assert all(0 <= y <= z <= 0.05 for y, z in zip(a["posthoc"]["empirical_only_error_RMS"],a["upper_RMS"],strict=True))
        assert a["posthoc"]["empirical_only_error_RMS"] == row["observed_FP32_RMS"]
        assert a["posthoc"]["all_executed_head_levels"] == sum(p["stops"]) + 4
        assert a["posthoc"]["covered_materialized_node_minima"] == b["mark_states"]
        assert a["posthoc"]["all_pool_rows"] == p["pool"] and a["posthoc"]["certified_true_hits_and_heavies"]
        assert {k:v for k,v in a["posthoc"].items() if k.startswith("equals_")} == dict(
            equals_nominal_K_B=True,equals_nominal_V_B=True,equals_nominal_stops=True,
            equals_nominal_transcript=True,equals_nominal_rank_lines=True,equals_nominal_fine_lines=True)
        for k in ("base_B", "fine_B", "rank_B", "directory_B", "paid_K_B", "fine_line_ids_sha256", "rank_line_ids_sha256"):
            assert b[k] == p[k]
        for x,y in (("V_union_rows","sampled_rows"), ("V_B","common_V_B"), ("pool_rows_with_rank","rank_pool_rows"),
                    ("pivot_pool_rows","funded_pivot_rows"), ("proposals","sample_proposals")):
            assert b[x] == p[y]
        assert b["K_tail_B"] == p["tail"] * KROW and b["norm_read_B"] == LINE
        assert not r["fallback"] and not r["exact_score_retry"] and r["terminal_uncertified"] is None
        assert all(0 <= y <= z <= 0.05 for y, z in zip(r["observed"], r["bound"], strict=True))
        rb = r["bill"]
        assert sum(rb.values()) == r["bytes"]
        traffic = sum(rb[k] for k in ("key_read", "value_read", "certificate_read", "fallback_read"))
        assert rb["fallback_read"] == 0
        writer = {k:v for k,v in rb.items() if k not in ("key_read","value_read","certificate_read","fallback_read")}
        assert writer.pop("append_raw_pair_write", 0) == (512 if off else 0)
        if off in set(POOL_PHASES.values()):
            rolling_seals[off] = writer
        else:
            assert not writer
        values = (p["signed_K_B"], p["signed_K_B"]+b["V_B"]+LINE,
                  p["paid_K_B"],p["paid_K_B"]+b["V_B"]+LINE,
                  s["paid_K_B"],s["paid_K_B"]+b["V_B"]+LINE,
                  rb["key_read"],traffic,(p["pool"]+p["tail"])*KROW)
        for k,v in zip(reads,values,strict=True):
            reads[k].append(v)
        ds = (values[0]-values[2], values[0]-values[4], values[6]-values[2], values[6]-values[4], values[7]-values[3],
              values[7]-values[5], values[2]-values[4])
        for k,v in zip(margins,ds,strict=True):
            margins[k].append(v)
        for k in work_keys:
            work[k].append(b[k])
        raw_v_and_k_tail = (p["pool"] + 2 * p["tail"]) * KROW
        split_capacity.append(s["published_B"] + raw_v_and_k_tail + LINE)
        prog_capacity.append(p["published_backing_B"] + raw_v_and_k_tail + LINE)
        signed_capacity.append(reference["phase"][str(p["pool"])]["signed"] + raw_v_and_k_tail + LINE)
        rolling_capacity.append(r["capacity_B"])
        upper.extend(a["upper_RMS"])
        errors.extend(a["posthoc"]["empirical_only_error_RMS"])
    assert set(rolling_seals) == set(POOL_PHASES.values())
    assert list(rolling_seals) == [0, 127, 255, 383]
    assert all(rolling_seals[o]["seal_raw_pair_read"] == (65024 if o == 0 else 128) * 512 for o in rolling_seals)
    pctl = lambda x: sorted(x)[math.ceil(.95*len(x))-1]
    return dict(reads=reads, sum={k:sum(x) for k,x in reads.items()}, p95_nearest_rank={k:pctl(x) for k,x in reads.items()},
                margins={k:{"wins":sum(y>0 for y in x),"min":min(x),"sum":sum(x)} for k,x in margins.items()},
                rolling_life=dict(seals=rolling_seals,full_append_B=383*512,
                    measured_append_B=(len(OFFSETS)-1)*512,intervening_append_B=(384-len(OFFSETS))*512,
                    lifecycle_B=sum(sum(w.values()) for w in rolling_seals.values())+383*512),
                simultaneous_persistent_KV_capacity_with_norm_B=dict(
                    progressive=max(prog_capacity),split=max(split_capacity),signed=max(signed_capacity),rolling=max(rolling_capacity)),
                paid_work={k:[min(vals),max(vals)] for k,vals in work.items()},
                max_upper=max(upper),max_empirical=max(errors), vectors=len(upper))


def broad(groups):
    endpoints = [[g for g in d["rows"] if g["offset"] in (0, 383)] for (l, group), d in groups.items() if group == 0]
    rows = [g for layer in endpoints for g in layer]
    scores = {k:[] for k in ("signed", "3+1", "2+1+1", "raw3")}
    for g in rows:
        for k,v in zip(scores, (g["progressive"]["signed_K_B"],g["progressive"]["paid_K_B"],
                               g["shorter_prefix"]["paid_K_B"],g["three_bit_K_B"]),strict=True):
            scores[k].append(v)
    return dict(groups=len(groups),calls=sum(len(g["rows"]) for g in groups.values()), broad=[
      dict(layout=k, endpoint_wins=sum(y<x for y,x in zip(scores[k],scores["signed"],strict=True)),
           both_wins=sum(all(scores[k][i+j]<scores["signed"][i+j] for j in (0,1)) for i in range(0,len(rows),2)),
           sum_B=sum(scores[k]), signed_sum_B=sum(scores["signed"]),
           extra_B=sum(scores[k])-sum(scores["signed"]),
           saving_percent=100*(1-sum(scores[k])/sum(scores["signed"]))) for k in ("2+1+1","3+1","raw3")])


groups = read_records()
out = {"target": {g:target(groups,g) for g in (0,3)}, "endpoint_survey": broad(groups)}
print(json.dumps(out,indent=2,sort_keys=True))
