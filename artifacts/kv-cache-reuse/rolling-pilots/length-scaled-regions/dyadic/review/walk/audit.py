"""Independent persistent-line accounting for the seven deposited walks.

The native reconstruction receipt supplies padded page lengths measured from
the archived BF16 operands and a digest of each independently checked walk.
This script uses only the standard library.
"""
import argparse
from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parent
SIZES = (16384, 32768, 65536)
CASES = [f"{group}-{n}" for group in ("pg19", "ruler") for n in SIZES]
OFFSETS = [0, 127, 255, 383]
DETAIL = {"ruler-32768": [354], "ruler-65536": [65]}
BASIS = 2*128*128 + 2*128
TEMPLATE = (4*128 + 128 + 4*4)*4 + 64


def sha(raw):
    return sha256(raw).hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def same(expected, observed):
    for key, value in expected.items():
        assert observed[key] == value, (key, observed[key], value)


def extent(size):
    return -(-size//128)*128


def width(pages):
    return 4 if pages < 128 else 8


def directory(pages):
    return extent((pages+1)*8) + extent(pages*32)


def index(pages, phases):
    # For the published dyadic prefixes, each plane and rail is already aligned.
    return BASIS + TEMPLATE*phases + 128 + pages*(128*64+512) + extent(4*pages) + (
        pages*128//width(pages))*16*phases


def split(pages, rank):
    return pages*(128*68)+sum(rank[:pages])+directory(pages)


def line_overlap(position):
    return 128 if position%128 else 0


def transaction(initial, final, phases, rank):
    """Endpoint accounting. Sum only rewrites, prior-line reads and discards."""
    cold = initial-65
    pool = final-64
    assert cold%128 == pool%128 == 0
    p, q = cold//128, pool//128
    assert len(rank) == q and all(x > 0 and x%128 == 0 for x in rank)
    seals = q-p+1
    asset = BASIS + TEMPLATE*phases
    # The old stream is overwritten exactly once when the nested reader
    # coarsens its frontier from four rows to eight at page 128.
    merged = p < 128 <= q
    discarded = phases*127*512 if merged else 0
    old_ball = sum(line_overlap(i*4) for i in range(p, q))
    old_dir = sum(line_overlap(i*32)+line_overlap((i+1)*8) for i in range(p, q))
    norm = (seals*2-1)*128
    raw = 512*final
    live_index = index(q, phases)
    reserved = asset + 128 + final*64 + q*512 + extent(4*q)+extent((final//4)*16)*phases
    # One cold publication, subsequent descriptor overwrites, one dirty
    # boundary rewrite per old partial line, and one discarded node stream.
    written = live_index + (seals-1)*128 + discarded + old_ball
    scanned = seals*asset + (seals-1)*128 + discarded + old_ball
    fused = raw + written + scanned + norm
    cold_fused = initial*512 + index(p, phases) + asset + 128
    compressed = split(q, rank)
    split_fused = raw - cold*256 + compressed + 2*old_dir + norm
    cold_split = initial*512 - cold*256 + split(p, rank) + 128
    common = dict(raw_V_append_B=final*256, common_norm_B=norm, seals=seals)
    dyadic = dict(**common, raw_K_append_B=final*256, index_read_B=scanned, index_write_B=written,
                  fused_B=fused, unfused_B=fused+pool*512, merged_at=[16384] if merged else [],
                  reindexed_at=[], old_node_merge_B=discarded)
    control = dict(**common, raw_K_append_B=(final-cold)*256, sealed_resident_B=compressed,
                   directory_read_B=old_dir, codec_write_B=compressed+old_dir,
                   fused_B=split_fused, unfused_B=split_fused+pool*512)
    shared = dict(cold_visible=initial, final_visible=final, cold_sealed=cold, final_sealed=pool,
                  appended_after_cold=final-initial, seals=seals, phases=phases,
                  dyadic_resident_B=raw+live_index+128, dyadic_reserve_B=raw+reserved+128,
                  split_resident_B=compressed+raw-pool*256+128, raw_dense_resident_B=raw,
                  writer_fused_B=fused, split_writer_fused_B=split_fused,
                  writer_unfused_B=fused+pool*512, split_writer_unfused_B=split_fused+pool*512)
    extras = dict(cold_writer_fused_B=cold_fused, split_cold_writer_fused_B=cold_split,
                  later_appends_B=(final-initial)*512,
                  later_seals_fused_B=fused-cold_fused-(final-initial)*512,
                  split_later_seals_fused_B=split_fused-cold_split-(final-initial)*512,
                  extra_unfused_B=pool*512, retained_index_B=live_index, discarded_nodes_B=discarded,
                  old_ball_B=old_ball, old_directory_B=old_dir, rank_B=sum(rank), phase_bank_B=asset,
                  sealed_rows_encoded=pool, phase_row_updates=pool*phases,
                  split_resident_sealed_B=compressed)
    return dyadic, control, shared, extras


def check_detail(folder, case, receipt, row):
    path = folder / f"{case}-{row['offset']}.json"
    assert sha(path.read_bytes()) == receipt["receipt_sha256"]
    data = load(path)
    a, b, obs = data["reader"], data["split"], data["population"]
    assert receipt["output"] == row["output_sha256"] == a["output_sha256"]
    assert receipt["complete_mark_sha256"] == row["mark_sha256"] == obs["complete_mark_sha256"]
    assert receipt["paid_bits"] == row["random_bits"] and receipt["checked"] == row["reached"]
    assert receipt["skipped_regions"] == row["skipped"]
    assert receipt["joint_B"] == row["joint_B"] and receipt["split_B"] == row["split_joint_B"]
    for key in ("K_B", "V_B", "joint_B", "norm_B"):
        assert a["traffic"][key] == row[key] and b[key] == row["split_"+key]
    assert obs["mpfr_bits"] == 192
    assert row["guard"] == max(a["rms_upper"]) and row["error"] == max(obs["realized_rms_upper"])
    assert row["missed_mass_bound"] == max(a["k3"]["upper"])
    assert row["missed_mass_observed"] == max(obs["unread_key_mass"])
    seq = [[level["level"], head["head"], head["hit_sha256"], head["heavy_sha256"]]
           for level in a["attempts"] for head in level["checks"]]
    transcript = [seq, a["traffic"]["address_sha256"], b["sparse"]["line_ids_sha256"]]
    assert row["transcript_sha256"] == sha(json.dumps(transcript, sort_keys=True).encode())
    assert all(note["passed"] == (note["rms_upper"] <= .05)
               for level in a["attempts"] for note in level["checks"])
    assert a["call_risk"] == "1/20" and a["head_level_risk"] == "1/400"
    assert a["grid"]["divisors"] == [512, 896, 1280, 1792, 2560]


def row_charge(row, length, t, rank):
    n = length-447+t
    m = length-512+128*((t+1)//128)
    p = m//128
    w = width(p)
    start = length-448
    phase = start + min(OFFSETS, key=lambda k: abs(k-t))
    core = (1+n-m)*256
    full = n*256
    coarse = 128 + BASIS + TEMPLATE + 512*p + extent(p*4) + extent((m//w)*16)
    first, second, raw, value = (row[k] for k in ("prefix_1_B", "prefix_2_B", "raw_K_B", "V_B"))
    k = coarse+first+second+raw
    assert core <= value <= raw <= full and raw%256 == value%256 == 0
    assert row["split_K_B"]%128 == first%128 == second%128 == 0
    assert 0 <= second <= first <= 32*m
    assert 0 <= row["proposals"] <= min(m-1, first//32)
    touched = m//w-row["skipped"]
    assert 0 <= touched <= m//w and touched <= first//128 <= min(touched*w//4, row["proposals"])
    assert row["random_bits"]%64 == 0 and row["random_bits"] >= 64*row["proposals"]
    stops = row["levels"].split("/")
    assert len(stops) == 4 and set(stops) <= set("01234-")
    dense = "-" in stops
    assert 0 <= row["missed_mass_observed"] <= row["missed_mass_bound"] <= 1
    passed = Fraction(row["missed_mass_bound"]) <= Fraction(1, 40)
    assert 0 <= row["guard"] <= .05 and 0 <= row["error"] <= .05
    base_split = 36*m + extent(8*(p+1)) + full - m*256
    bound_split = split(p, rank)+(n-m)*256
    assert base_split <= row["split_K_B"] <= bound_split
    if dense:
        assert raw == value == full and passed and row["guard"] < .005411
        # The fourth plane is sunk, leaving at most that plane unread.
        assert bound_split-16*m <= row["split_K_B"]
    else:
        assert raw <= core+8*second
    same(dict(nominal=length, offset=t, visible=n, phase=phase, pool=m, regions=m//w,
              issued=int(not dense), reason="grid exhaustion" if dense else "",
              reached=sum(5 if x=="-" else int(x)+1 for x in stops), coarse_B=coarse,
              norm_B=128, split_norm_B=128, K_B=k, joint_B=k+value,
              split_V_B=value, split_joint_B=row["split_K_B"]+value,
              dense_K_B=full, k3_passed=int(passed),
              K3_completion_K_B=k if passed else full+k-raw,
              with_source_B=k+value+extent(row["random_bits"]//8)), row)


def compare(rows, key):
    savings = [r["split_joint_B"]-r[key] for r in rows]
    return dict(wins=sum(x > 0 for x in savings), ties=savings.count(0),
                total_saving_B=sum(savings), smallest_saving_B=min(savings))


def distribution(rows, report, sink_exceptions=()):
    # The k-th nearest rank equals floor((100-k)*n/100) in descending
    # zero-based order. A ratio of two p95s need not equal p95 of the ratios.
    for rank, div in (("p95", 20), ("p50", 2)):
        for key, value in report[rank].items():
            assert value == sorted((r[key] for r in rows), reverse=True)[len(rows)//div], (key, rank)
    for key, value in report["query_totals"].items():
        assert value == sum(r[key] for r in rows), key
    sparse = [r for r in rows if r["issued"]]
    dense = [r for r in rows if not r["issued"]]
    checked = sum(r["reached"] for r in rows)
    same(dict(calls=len(rows), sparse=len(sparse), dense=len(dense),
              reasons=dict(Counter(r["reason"] for r in dense)),
              checked_head_levels=checked, candidate_words=128*checked, output_words=512*len(rows),
              against_split=compare(rows, "joint_B"),
              with_source_against_split=compare(rows, "with_source_B"),
              calls_below_raw_dense_K=sum(r["K_B"]<r["dense_K_B"] for r in rows),
              sparse_skipping=sum(bool(r["skipped"]) for r in sparse),
              sparse_skipped_regions=sum(r["skipped"] for r in sparse),
              sparse_regions=sum(r["regions"] for r in sparse),
              sparse_k3_passes=sum(r["k3_passed"] for r in sparse),
              sparse_observed_at_most_2p5pct=sum(r["missed_mass_observed"]<=.025 for r in sparse),
              all_k3_passes=sum(r["k3_passed"] for r in rows),
              largest_guard=max(r["guard"] for r in rows), largest_error=max(r["error"] for r in rows),
              max_missed_mass_observed=max(r["missed_mass_observed"] for r in rows)), report)
    # Fixed-decision sensitivity. Charge every first line, keep the
    # live decisions, second stage, raw addresses and both writers fixed.
    extra = [r["pool"]*32-r["prefix_1_B"] for r in rows]
    prefix_only = sum((r["pool"]//r["regions"])*32*r["skipped"] for r in sparse)
    # Row zero is an up-front raw purchase. When the whole first region
    # lacks prefix requests, only the no-prefix statistic includes it.
    exceptional = [e for e in sink_exceptions if e["issued"]]
    whole = report["sparse_skipped_regions"] - len(exceptional)
    whole_any = report["sparse_skipping"] - sum(e["whole"] == 0 for e in exceptional)
    whole_B = prefix_only - sum(32*e["width"] for e in exceptional)
    assert len(rows) == len(extra)
    p95_forced = sorted((r["joint_B"]+b for r, b in zip(rows, extra)),
                        reverse=True)[len(rows)//20]
    assert 0 <= whole_B <= prefix_only <= sum(extra)
    ordered = ("K_B", "split_K_B", "dense_K_B", "K3_completion_K_B", "joint_B",
               "split_joint_B", "with_source_B", "proposals", "random_bits")
    return dict(calls=len(rows), checked=checked, dense=len(dense),
                wins=report["against_split"]["wins"], one_sided_wins=report["with_source_against_split"]["wins"],
                sparse_skipping=report["sparse_skipping"], sparse_regions=report["sparse_regions"],
                sparse_skipped_regions=report["sparse_skipped_regions"], sparse_k3=report["sparse_k3_passes"],
                sparse_observed_k3=report["sparse_observed_at_most_2p5pct"],
                max_guard=report["largest_guard"], max_error=report["largest_error"],
                max_observed_mass=report["max_missed_mass_observed"],
                p95={key: report["p95"][key] for key in ordered},
                sparsest_prefix_coverage=min(r["prefix_1_B"]/(32*r["pool"]) for r in sparse),
                all_first_lines=sum(r["prefix_1_B"] == 32*r["pool"] for r in sparse),
                all_first_extra_B=sum(extra), sparse_no_prefix_region_B=prefix_only,
                sparse_whole_skips=whole, sparse_whole_skipping=whole_any, sparse_whole_region_B=whole_B,
                all_first_joint_p95_B=p95_forced,
                max_local_proposal_arrays_B=max(176*r["proposals"] for r in rows),
                max_retained_line_payload_B=max(r["prefix_1_B"]+r["prefix_2_B"]+r["raw_K_B"]+r["V_B"]
                                                for r in rows),
                full_scan_after_k3=sum(r["K3_completion_K_B"] >= r["dense_K_B"] for r in rows),
                sum_joint_saving_B=report["against_split"]["total_saving_B"],
                sum_one_sided_saving_B=report["with_source_against_split"]["total_saving_B"])


def life(rows, state):
    n = state["final_visible"]
    q = sum(r["K_B"] + r["V_B"] + 128 for r in rows)
    split_q = sum(r["split_K_B"] + r["split_V_B"] + 128 for r in rows)
    dense_q = sum(r["visible"]*512 for r in rows)
    source = sum(128*(-(-r["random_bits"]//1024)) for r in rows)
    exits = [r for r in rows if not r["issued"]]
    return dict(**state, query_incl_norm_B=q, split_query_incl_norm_B=split_q, source_lines_B=source,
                raw_dense_query_B=dense_q, fallback_query_B=sum(r["joint_B"]+128 for r in exits),
                split_fallback_query_B=sum(r["split_joint_B"]+128 for r in exits),
                fused_B=q+state["writer_fused_B"], split_fused_B=split_q+state["split_writer_fused_B"],
                unfused_B=q+state["writer_unfused_B"], split_unfused_B=split_q+state["split_writer_unfused_B"],
                fused_with_source_B=q+state["writer_fused_B"]+source,
                raw_dense_lifetime_B=dense_q+n*512)


def case_receipt(packet, walk, case, raw, report, bank):
    sizes = SIZES if case=="nested" else (int(case.split("-")[1]),)
    count = 384*len(sizes)
    stem = f"{case}-0-{count}"
    meta_file = walk / (stem+".json")
    meta = load(meta_file)
    file = walk / (stem+".jsonl")
    records = file.read_bytes() if file.is_file() else gzip.decompress(file.with_suffix(".jsonl.gz").read_bytes())
    assert raw["jsonl_sha256"] == sha(records) == report["jsonl_sha256"][case]
    rows = [json.loads(line) for line in records.splitlines()]
    assert len(rows) == count
    same(dict(case=case, scheduled=False, start=0, end=count, bank=bank, source=raw["source"]), meta)
    detailed = {d["offset"]: d for d in raw["calls"]}
    if case != "nested":
        assert set(detailed) == set(OFFSETS+DETAIL.get(case, []))
    for j, row in enumerate(rows):
        row_charge(row, sizes[j//384], j%384, raw["rank_page_B"])
        if j in detailed:
            check_detail(packet/"evidence", case, detailed[j], row)
    dyadic, split_cost, state, publication = transaction(sizes[0]-447, sizes[-1]-64,
                                                        4*len(sizes), raw["rank_page_B"])
    assert dyadic == meta["dyadic"] and split_cost == meta["split"], case
    totals = life(rows, state)
    assert totals == report["lifecycle"][case], case
    replay = raw["reconstruction"]
    events = raw.get("retained_sink_exceptions", [])
    assert len({e["cursor"] for e in events}) == len(events) == replay["zero_without_prefix"]
    for e in events:
        assert 0 <= e["cursor"] < len(rows)
        r = rows[e["cursor"]]
        assert r["skipped"] > 0
        same(dict(nominal=r["nominal"], visible=r["visible"], offset=r["offset"], issued=bool(r["issued"]),
                  width=r["pool"]//r["regions"], no_prefix=r["skipped"], whole=r["skipped"]-1), e)
    stats = distribution(rows, report["histories"][case], events)
    same(dict(calls=count, checked=stats["checked"], dense=stats["dense"],
              joint_B=totals["query_incl_norm_B"]-128*count,
              split_B=totals["split_query_incl_norm_B"]-128*count,
              paid_bits=sum(r["random_bits"] for r in rows)), replay)
    assert stats["sparse_whole_skips"] == replay["sparse_whole_skips"]
    if case != "nested":
        last = load(packet / "evidence" / f"{case}-383.json")
        writer = last["writer"]
        assert sum(seal["ball_read_B"] for seal in writer["seals"]) == publication["old_ball_B"]
        assert all(writer[name] == dyadic[name] for name in writer if name != "seals")
        phases = last["split"]["publication"]
        assert sum(s["directory_old_read_B"] for s in phases) == publication["old_directory_B"]
        assert sum(s["fused_K_write_B"] for s in phases) == split_cost["codec_write_B"]
    return rows, dict(metadata_sha256=sha(meta_file.read_bytes()), publication=publication,
                      fused_saving_B=totals["split_fused_B"]-totals["fused_B"],
                      all_first_fused_saving_B=(totals["split_fused_B"]-totals["fused_B"]
                                                -stats["all_first_extra_B"]),
                      one_sided_fused_saving_B=totals["split_fused_B"]-totals["fused_with_source_B"],
                      query=stats, lifecycle=totals, sparse_whole_skips=replay["sparse_whole_skips"],
                      zero_without_prefix=replay["zero_without_prefix"], retained_sink_exceptions=events)


def check(packet, operands, folder):
    raw = load(operands)
    summary = folder / "summary.json"
    report = load(summary)
    bank = (packet / "prefill-bank.bin").read_bytes()
    assert len(bank) == BASIS+12*TEMPLATE and sha(bank) == report["bank_sha256"]
    assert set(raw) == set(CASES+["nested"])
    result = dict(native_sha256=sha(operands.read_bytes()), summary_sha256=sha(summary.read_bytes()),
                  bank_sha256=sha(bank), cases={}, nested_windows={})
    separate, exceptions = [], []
    exits = []
    for case in (*CASES, "nested"):
        rows, item = case_receipt(packet, folder, case, raw[case], report, sha(bank))
        result["cases"][case] = item
        if case == "nested":
            for i, n in enumerate(SIZES):
                events = [e for e in item["retained_sink_exceptions"] if e["nominal"] == n]
                result["nested_windows"][str(n)] = distribution(rows[i*384:(i+1)*384],
                                                                report["nested_windows"][str(n)], events)
        else:
            separate.extend(rows)
            exceptions.extend(item["retained_sink_exceptions"])
        for row in rows:
            if not row["issued"]:
                exits.append(dict(case=case, **{k: row[k] for k in (
                    "nominal", "offset", "reason", "joint_B", "split_joint_B")}))
    assert exits == report["fallbacks"]
    result["dense_exits"] = len(exits)
    scheduled = [r for r in separate if r["offset"] in OFFSETS]
    assert len(scheduled) == 24 and len(separate) == 2304
    result["scheduled"] = distribution(scheduled, report["scheduled"],
                                       [e for e in exceptions if e["offset"] in OFFSETS])
    budgets = [result["cases"][case]["lifecycle"] for case in CASES]
    totals = {k: sum(b[k] for b in budgets) for k in budgets[0] if k.endswith("_B") or k=="seals"}
    assert totals == report["lifecycle"]["six_separate"]
    result["six_separate"] = dict(query=distribution(separate, report["six_separate"], exceptions), lifecycle=totals)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reader", type=Path, default=ROOT.parent.parent)
    parser.add_argument("--native", type=Path, default=ROOT/"native.json")
    parser.add_argument("--walk", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    verified = check(args.reader, args.native, args.walk or args.reader/"evidence/walk")
    if args.out:
        args.out.write_text(json.dumps(verified, indent=2, sort_keys=True, allow_nan=False)+"\n")
    else:
        assert verified == load(ROOT/"receipt.json")
    for name, row in [*verified["cases"].items(), ("six_separate", verified["six_separate"])]:
        b = row["lifecycle"]
        print(name, row["query"]["calls"], row["query"]["dense"], b["split_fused_B"]-b["fused_B"],
              b["split_fused_B"]-b["fused_with_source_B"])
