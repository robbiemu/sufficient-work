"""Join physical signed controls, break-even budgets, and transferred head-specific band costs."""
import argparse
import gzip
import json
from pathlib import Path

from replay_index import MODELS, digest_file, write
from summarize_index import stats


def get(p):
    with gzip.open(p,"rt") as f:
        return json.load(f)


def main():
    a=argparse.ArgumentParser(description=__doc__); a.add_argument("directory",type=Path)
    a.add_argument("output",type=Path); a.add_argument("--require-complete",action="store_true")
    ns=a.parse_args()
    records=[]
    for pp in sorted((ns.directory/"paid_signed").glob("*.json.gz")):
        mp,bp=ns.directory/"margin"/pp.name,ns.directory/"bands"/pp.name
        sp=ns.directory/"seed_check"/pp.name
        if not mp.exists() or not bp.exists() or not sp.exists():
            continue
        p,m,b,s=get(pp),get(mp),get(bp),get(sp)
        assert p["source_receipt_sha256"] == m["receipt_sha256"] == b["source_receipt_sha256"]
        assert p["input_sha256"] == m["input_sha256"] == b["input_sha256"]
        assert m["paid_sha256"] == digest_file(pp)
        assert p["source_sha256"] == digest_file(Path(__file__).with_name("paid_signed_control.py"))
        assert m["source_sha256"] == digest_file(Path(__file__).with_name("run_paid_controls.py"))
        assert b["source_sha256"] == digest_file(Path(__file__).with_name("transferred_bands.py"))
        assert s["source_sha256"] == digest_file(Path(__file__).with_name("run_seed_check.py"))
        assert s["source_receipt_sha256"] == m["receipt_sha256"]
        assert s["identity"] == m["identity"] and len(s["replicas"]) == s["tapes"] == 64
        assert b["identity"]==m["identity"]
        hs=p["paid_signed_K_B"]; full=p["actual_full_packed_B"]; n=m["pool"]
        arms=b["arms"]; bbox=arms["cold_box"]; care=m["cases"]["paid/actual_chronological_headers"]
        d=dict(identity=m["identity"],pool=n,sampled=m["sampled"],paid_signed_B=hs,full_B=full,
            paid_over_full=hs/full,linear_fixed_fraction=p["constant_directory_prefix_raw_tail_B"]/hs,
            paid_signed_headroom_B_per_pool=p["ideal_raw_headroom_to_paid_B_per_pool_row"],
            after_box_headers_extra_rows=care["extra_candidate_rows_available"],
            after_box_headers_extra_fraction=care["extra_candidate_rows_available"]/n,
            after_box_headers_row_logit=care["first_unaffordable_additive_logit"],
            free_index_row_logit=m["cases"]["paid/free"]["first_unaffordable_additive_logit"],
            live_current_raw_candidates=arms["live_true"]["realized_raw_rows"]/n,
            cold_true_raw_candidates=arms["cold_true"]["realized_raw_rows"]/n,
            cold_box_raw_candidates=bbox["realized_raw_rows"]/n,
            cold_box_smooth_raw_candidates=bbox["realized_smooth_rows"]/n,
            cold_box_raw_only_over_paid=bbox["realized_raw_plus_tail_B"]/hs,
            cold_box_expected_raw_plus_index_over_full=bbox["expected_with_index_B"]/full,
            cold_box_expected_raw_plus_index_over_paid=bbox["expected_with_index_B"]/hs,
            cold_true_expected_raw_plus_index_over_paid=arms["cold_true"]["expected_with_index_B"]/hs,
            live_true_expected_raw_plus_index_over_paid=arms["live_true"]["expected_with_index_B"]/hs,
            paid_bf16_box_storage_B=bbox["space_B"],
            band_startup_K_scan_B=b["charged_startup_signed_scan_for_initial_keys_B"],
            per_tape_adaptive_entry_mean=s["stats"]["entry"]["mean_rows"]/n,
            per_tape_adaptive_li_mean=s["stats"]["li"]["mean_rows"]/n,
            per_tape_entry_se=s["stats"]["entry"]["sample_se_mean_rows"]/n,
            per_tape_constant_redraw_entry_mean=s["stats"]["entry"]["fixed_redraw_mean_rows"]/n,
            li_fallbacks=s["stats"]["li"]["fallbacks"], entry_fallbacks=s["stats"]["entry"]["fallbacks"],
            physical_checks=len(p["literal_reads"]))
        records.append(d)
    if ns.require_complete:
        assert {(r["identity"][0],r["identity"][1],r["identity"][2]) for r in records}=={
            (m,h,n) for m in MODELS for h in ("pg19","ruler") for n in (16384,32768,65536)}
    if not records:
        raise ValueError("no complete paired supplemental controls")
    fields={k:stats([r[k] for r in records if r[k] is not None]) for k in records[0] if k!="identity"}
    counts=dict(calls=len(records),literal_checks=sum(r["physical_checks"] for r in records),
                independent_pcg_tapes=64*len(records),li_fallbacks=sum(r["li_fallbacks"] for r in records),
                entry_fallbacks=sum(r["entry_fallbacks"] for r in records),
                live_oracle_under_paid=sum(r["live_true_expected_raw_plus_index_over_paid"]<1 for r in records),
                cold_oracle_under_paid=sum(r["cold_true_expected_raw_plus_index_over_paid"]<1 for r in records),
                cold_box_under_paid=sum(r["cold_box_expected_raw_plus_index_over_paid"]<1 for r in records),
                cold_box_raw_only_under_paid=sum(r["cold_box_raw_only_over_paid"]<1 for r in records))
    write(ns.output,dict(source_sha256=digest_file(Path(__file__)),counts=counts,fields=fields,rows=records))
    print(counts)
    for k in ("paid_over_full","paid_signed_headroom_B_per_pool","after_box_headers_extra_fraction",
              "after_box_headers_row_logit","cold_box_raw_candidates","cold_box_expected_raw_plus_index_over_paid"):
        print(k,fields[k])


if __name__=="__main__":
    main()
