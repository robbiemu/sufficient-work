#!/usr/bin/env python3
"""Reconcile paid endpoint reads and the first four publication boundaries."""

import argparse
import json
from pathlib import Path


SIDECAR = ("basis_width_write_B", "code_payload_write_B", "page_line_write_B",
           "page_reread_B", "global_raw_rails_write_B")


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("physical","ledger","output"):
        ap.add_argument(name,type=Path)
    args=ap.parse_args()
    measure=json.loads(args.physical.read_bytes())
    case=next(x for x in json.loads(args.ledger.read_bytes())["cases"] if x["nominal"]==65536)
    first=case["publication"][0]["pool"]
    entries=[]
    for end,ref in zip(measure["ends"],case["rows"],strict=True):
        off=end["offset"]
        assert off==ref["offset"] and end["pool"]==ref["pool"]
        assert end["query_ledger_B"]["common_V"]==ref["common"]["V_B"]
        seals=case["publication"][:len(end["construction"])]
        raw_initial=first*256
        common=case["common_write_B"]["cold_raw_K_tail_B"]+off*256
        # The native reader maintains one raw append stream. The visible
        # tail already paid for its original line, also used after sealing.
        pub=sum(sum(e[k] for k in SIDECAR) for e in end["construction"])
        paid=common+raw_initial+pub
        row=dict(offset=off,common_raw_K_publication_B=common,raw_initial_sealed_write_B=raw_initial,
                 physical_sidecar_transfers_B=pub,cumulative_candidate_publication_B=paid,
                 input_rereads_if_unfused_B=sum(e["input_raw_K_B"] for e in end["construction"]),
                 endpoint_query_K_B=end["bought_K_B"]["raw"],comparators={})
        for label in ("split","signed"):
            old=common+sum(p["layouts"][label]["fused_K_write_B"]+
                           p["layouts"][label]["directory_old_read_B"] for p in seals)
            query=ref[label]["query_K_B"]
            extra=paid-old
            margin=query-end["bought_K_B"]["raw"]
            row["comparators"][label]=dict(cumulative_K_publication_B=old,query_K_B=query,
                  extra_fused_publication_B=extra,endpoint_query_saving_B=margin,
                  same_endpoint_query_count_for_strict_repayment=extra//margin+1 if margin>0 else None)
        if entries:
            previous=entries[-1]
            row["new_publication_since_cold_candidate_B"]=paid-previous["cumulative_candidate_publication_B"]
            for tag,r in row["comparators"].items():
                r["new_publication_since_cold_comparator_B"]=r["cumulative_K_publication_B"]-previous["comparators"][tag]["cumulative_K_publication_B"]
        entries.append(row)
    with args.output.open("x") as file:
        json.dump(dict(ends=entries,scope="key publication and matched queried endpoints. Fused input and fresh raw backing; no extrapolation to the intervening queries."),
                  file,indent=2,sort_keys=True)
        file.write("\n")


if __name__=="__main__":
    main()
