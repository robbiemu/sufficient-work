#!/usr/bin/env python3
"""Match the two sealed writer bills and the two query schedules."""
import argparse
import json
from pathlib import Path

import numpy as np

import progressive_rows as reader

prior = reader.prior
LINE, PAGE, ROW = reader.LINE, reader.PAGE, reader.ROW
PACKET = Path("artifacts/kv-cache-reuse/rolling-generalization")


def signed_state(words):
    plan = prior.SignedPlan.encode(words)
    exponents = ((words >> 7) & 255).astype("u1")
    layout = prior.LAYOUT
    widths = prior.exact_widths(exponents,layout,"row")
    return prior.SignedCache.encode(words,widths,plan,layout,"row")


def date_boundaries(archive, candidate):
    with np.load(archive,allow_pickle=False) as z:
        words = z["k"][:,0].copy()
    snapshots=[]
    previous_signed=None
    previous_counter=0
    for phase in candidate["writer"]:
        m=phase["pool"]
        signed=signed_state(words[:m])
        signed_payload=len(signed.stream)
        if previous_signed is None:
            prior_payload=0
            signed_dir_writes=len(signed.metadata)
            signed_directory_reads=0
            candidate_dir_writes=reader.ceil_line(8*(m//PAGE+1))
            candidate_directory_reads=0
        else:
            assert signed.stream.startswith(previous_signed.stream)
            prior_payload=len(previous_signed.stream)
            old=previous_signed.metadata.ljust(len(signed.metadata),b"\0")
            lines=[i for i in range(0,len(signed.metadata),LINE)
                   if signed.metadata[i:i+LINE]!=old[i:i+LINE]]
            signed_dir_writes=len(lines)*LINE
            signed_directory_reads=sum(i<len(previous_signed.metadata) for i in lines)*LINE
            i=(m//PAGE)*8//LINE
            candidate_dir_writes=LINE
            candidate_directory_reads=LINE*int(i*LINE<reader.ceil_line(8*(previous_counter//PAGE+1)))
        cand=phase["base_write_B"]+phase["fine_write_B"]+phase["rank_write_B"]+candidate_dir_writes
        baseline=signed_payload-prior_payload+signed_dir_writes
        snapshots.append(dict(pool=m,candidate_fused_write_B=cand,signed_fused_write_B=baseline,
            candidate_unbuffered_directory_read_B=candidate_directory_reads,
            signed_unbuffered_directory_read_B=signed_directory_reads,
            candidate_sealed_K_B=phase["index_and_backing_B"],
            signed_sealed_K_B=signed_payload+len(signed.metadata),
            candidate_only_standalone_key_reread_B=phase["writer_extra_read_if_unfused_B"]))
        previous_signed=signed
        previous_counter=m
    return snapshots


def schedule(rows, offsets, writer):
    select=[r for r in rows if r["offset"] in offsets]
    assert len(select)==len(offsets)
    k=np.asarray([r["paid_K_B"] for r in select])
    signed=np.asarray([r["signed_K_B"] for r in select])
    cold=sum(w["candidate_fused_write_B"] for w in writer)
    ref_cold=sum(w["signed_fused_write_B"] for w in writer)
    unbuffered=sum(w["candidate_unbuffered_directory_read_B"]-w["signed_unbuffered_directory_read_B"]
                   for w in writer)
    reread=sum(w["candidate_only_standalone_key_reread_B"] for w in writer)
    gross=int((signed-k).sum())
    return dict(calls=len(select),wins=int((k<signed).sum()),candidate_query_B=int(k.sum()),
        signed_query_B=int(signed.sum()),gross_query_saving_B=gross,
        candidate_query_p95_B=float(np.quantile(k,.95)),
        signed_query_p95_B=float(np.quantile(signed,.95)),
        minimum_query_margin_B=int((signed-k).min()),
        fused_write_saving_B=ref_cold-cold,
        fused_net_saving_B=gross+ref_cold-cold,
        unbuffered_fused_net_saving_B=gross+ref_cold-cold-unbuffered,
        net_with_candidate_only_input_reread_B=gross+ref_cold-cold-unbuffered-reread)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for x in ("archive","endpoint_receipt","cadence","output"):
        parser.add_argument(x,type=Path)
    args=parser.parse_args()
    assert prior.digest(args.archive)==prior.TEST_SHA
    candidate=json.loads(args.endpoint_receipt.read_bytes())
    rows=[json.loads(line) for line in args.cadence.read_text().splitlines()]
    assert {r["offset"] for r in rows}==set(range(384)) and len(rows)==384
    freeze=json.loads((PACKET/"freeze.json").read_text())
    offsets=next(c["offsets"] for c in freeze["cells"] if c["id"]=="smollm3-pg19-65536")
    writer=date_boundaries(args.archive,candidate)
    result=dict(writer=writer,all_calls=schedule(rows,range(384),writer),
        sampled_calls=schedule(rows,offsets,writer),
        endpoint_sha256=prior.digest(args.endpoint_receipt),cadence_sha256=prior.digest(args.cadence))
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(json.dumps(result,indent=2,sort_keys=True),flush=True)


if __name__=="__main__":
    main()
