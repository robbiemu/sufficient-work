"""Summarize the panel without treating rows or RNG replications as independent histories."""
import argparse
from collections import defaultdict
import gzip
import json
from pathlib import Path
import math
import statistics

from replay_index import MODELS, CURVE, ROW, digest_file, write


def stats(xs):
    ys=sorted(float(x) for x in xs)
    def rank(q):
        return ys[math.ceil(q*len(ys))-1]
    return dict(min=ys[0],p05=rank(.05),median=statistics.median(ys),p95=rank(.95),max=ys[-1])


def metrics(r):
    m, full = r["m"],r["compressed_exact_K"]["signed_lines_B"]
    s=r["replicas"][0]["stops"]
    box=r["tree"]["box_paid_pivot"]
    free=r["tree"]["box_free_pivot"]
    oracle=r["tree"]["live_leaf_max_free_pivot"]
    perfect=r["ideal_row_reveals"]
    b=r["bands_granted"]
    rd = s["entry"]["fixed_level_redraw_expected_before_fallback"]
    return dict(entry_pool=s["entry"]["rows"], entry_fraction=s["entry"]["rows"]/m,
                li_pool=s["li"]["rows"], li_fraction=s["li"]["rows"]/m,
                entry_to_li=s["entry"]["rows"]/max(1,s["li"]["rows"]),
                separate_draw_fixed_at_entry=rd/m,
                adaptive_replicate_min=min(x["stops"]["entry"]["rows"] for x in r["replicas"])/m,
                adaptive_replicate_max=max(x["stops"]["entry"]["rows"] for x in r["replicas"])/m,
                adaptive_replicate_mean=statistics.mean(x["stops"]["entry"]["rows"] for x in r["replicas"])/m,
                paid_pivot_rows=box["pivot_rows"]/m, paid_sample_proposals=box["proposed"]/m,
                paid_unique_keys=box["payload"]["rows"]/m, box_header_B_per_row=box["header_B"]/m,
                box_space_B_per_row=r["index"]["resident_box_B"]/m,
                box_signed_K_over_full=box["signed_lines_with_headers_B"]/full,
                box_raw_K_over_full=box["raw_row_with_headers_B"]/full,
                box_grant_pivot_over_full=free["signed_lines_with_headers_B"]/full,
                box_grant_pivot_header_raw_over_full=free["raw_only_grant_headers_B"]/full,
                box_grant_pivot_header_signed_over_full=free["payload"]["signed_lines_B"]/full,
                perfect_row_raw_K_over_full=perfect["raw_rows_B"]/full,
                perfect_row_signed_K_over_full=perfect["signed_lines_B"]/full,
                perfect_row_whole_page_K_over_full=perfect["signed_pages_B"]/full,
                perfect_row_raw_budget_B_per_row=(full-perfect["raw_rows_B"])/m,
                perfect_row_signed_budget_B_per_row=(full-perfect["signed_lines_B"])/m,
                oracle_leaf_candidate_rows=oracle["proposed"]/m,
                oracle_leaf_free_header_raw_K_over_full=oracle["raw_only_grant_headers_B"]/full,
                oracle_leaf_free_header_signed_K_over_full=oracle["payload"]["signed_lines_B"]/full,
                live_band_grant_K_over_full=b["current"]["total_B"]/full,
                cold_band_grant_K_over_full=b["first_query"]["total_B"]/full,
                signed_full_B_per_visible_row=full/r["n"],
                box_cells_used=box["unique_headers"]/(r["index"]["leaf_records"]+r["index"]["internal_records"]),
                candidate_false_after_free_pivot=(free["proposed"]-s["entry"]["hits_before_fallback"])/m,
                max_observed_rms_error=max(x["stops"][k]["max_rms_error"] for x in r["replicas"] for k in ("li","entry")))


def summarize(rows):
    keys=set(metrics(rows[0]))
    data=[metrics(r) for r in rows]
    late=[(r,d) for r,d in zip(rows,data) if r["offset"]]
    return dict(calls=len(rows), unique_histories=len({(r["model"],r["workload"],r["nominal"]) for r in rows}),
                li_fallbacks=sum(x["stops"]["li"]["fallback"] for r in rows for x in r["replicas"]),
                entry_fallbacks=sum(x["stops"]["entry"]["fallback"] for r in rows for x in r["replicas"]),
                primary_entry_strictly_fewer_than_li=sum(d["entry_pool"]<d["li_pool"] for d in data),
                exact_full_beats_box=sum(d["box_signed_K_over_full"]>1 for d in data),
                full_tie_box_free_pivot_header=sum(abs(d["box_grant_pivot_header_signed_over_full"]-1)<1e-15 for d in data),
                oracle_current_band_wins=sum(d["live_band_grant_K_over_full"]<1 for d in data),
                late_cold_band_wins=sum(d["cold_band_grant_K_over_full"]<1 for _,d in late),
                late_count=len(late), fields={k:stats(d[k] for d in data) for k in sorted(keys)},
                fixed_level_fraction={str(j):stats(r["fixed_level_expectation"][str(j)]/r["m"] for r in rows)
                                      for j in CURVE})


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("rows",type=Path)
    a.add_argument("output",type=Path)
    a.add_argument("--require-complete",action="store_true")
    ns=a.parse_args()
    buckets=defaultdict(list); src=set(); policies=set(); keys=set(); pins={}
    for fn in sorted(ns.rows.glob("*/*/layer_*.json.gz")):
        with gzip.open(fn,"rt") as f:
            body=json.load(f)
        src.add(body["source_sha256"]); policies.add(body["protocol_sha256"])
        pins[str(fn.relative_to(ns.rows))]=digest_file(fn)
        for r in body["rows"]:
            k=(r["model"],r["workload"],r["nominal"],r["layer"],r["group"],r["offset"])
            assert k not in keys
            keys.add(k)
            m,h,n,L,_,offset=k
            for label in ("all",m,f"{m}/{n}",f"{m}/{h}/{n}",f"{m}/layer{L}"):
                buckets[label].append(r)
    assert len(src)==len(policies)==1
    assert src=={digest_file(Path(__file__).with_name("replay_index.py"))}
    if ns.require_complete:
        expected={(m,h,n,l,0,k) for m,(L,_,_) in MODELS.items() for h in ("pg19","ruler")
                  for n in (16384,32768,65536) for l in (0,(L-1)//2,L-1) for k in (0,383)}
        assert expected==keys, (len(expected),len(keys),sorted(expected-keys))
    out = {k:summarize(v) for k,v in buckets.items()}
    write(ns.output,dict(source_sha256=next(iter(src)),
                         protocol_sha256=next(iter(policies)), summary_source_sha256=digest_file(Path(__file__)),
                         receipt_sha256=pins,cells=out))
    for k in ["all",*(f"{m}/{n}" for m in MODELS for n in (16384,32768,65536))]:
        if not k in out:
            continue
        c=out[k]; f=c["fields"]
        print(k,c["calls"],*[round(f[p]["median"],4) for p in
                ("entry_fraction","li_fraction","perfect_row_raw_K_over_full","paid_pivot_rows",
                 "paid_sample_proposals","box_signed_K_over_full","live_band_grant_K_over_full")],
              c["late_cold_band_wins"],c["late_count"])


if __name__=="__main__":
    main()
