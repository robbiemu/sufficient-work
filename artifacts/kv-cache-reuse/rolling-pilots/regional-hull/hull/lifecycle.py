#!/usr/bin/env python3
"""Match finite paired-hull query and fused publication charges."""

import argparse
import json
from pathlib import Path


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("hull","before","out"):
        ap.add_argument(name,type=Path)
    a=ap.parse_args()
    case=json.loads(a.hull.read_bytes())["cases"][0]
    reference=json.loads(a.before.read_bytes())["ends"]
    chosen=[row for row in case["rows"] if row["mode"]=="frontier"]
    seen=0
    seen_signed=0
    rows=[]
    for row,previous in zip(chosen,reference,strict=True):
        off=row["offset"]
        seal=next(i for i,x in enumerate(case["publication"]) if x["pool"]==row["pool"])
        pub=case["publication"][:seal+1]
        assert pub[0]["fine"]["input_raw_K_B"]==previous["raw_initial_sealed_write_B"]
        extra=sum(x[field] for x in pub for field in
                  ("joint_write_B","shared_phase_bank_write_B","directory_write_B","old_joint_raw_reads_if_fused_B"))
        candidate=previous["cumulative_candidate_publication_B"]+extra
        split=previous["comparators"]["split"]["cumulative_K_publication_B"]
        signed=previous["comparators"]["signed"]["cumulative_K_publication_B"]
        layout=row["paid_K_B"]
        baseline=row["matched_split_K_B"]
        signed_baseline=row["matched_signed_K_B"]
        seen+=baseline-layout
        seen_signed+=signed_baseline-layout
        rows.append(dict(offset=off,hull_query_K_B=layout,split_query_K_B=baseline,extra_hull_publication_B=extra,
                         cumulative_hull_publication_K_B=candidate,cumulative_split_publication_K_B=split,
                         cumulative_query_savings_measured_K_B=seen,
                         cumulative_hull_excess_K_including_measured_queries=candidate-split-seen,
                         signed_query_K_B=signed_baseline,cumulative_signed_publication_K_B=signed,
                         cumulative_query_savings_vs_signed_K_B=seen_signed,
                         cumulative_hull_excess_K_including_measured_queries_vs_signed=candidate-signed-seen_signed))
    a.out.write_text(json.dumps(dict(results=rows,scope="Fused publication with fresh raw sealed backing. Two measured queries, no extrapolation."),
                                indent=2,sort_keys=True)+"\n")
    print(rows)


if __name__=="__main__":
    main()
