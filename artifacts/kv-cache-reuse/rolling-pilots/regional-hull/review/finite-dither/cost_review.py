"""Line and multiplication arithmetic for the two queries and their common publication horizon."""
import argparse
import json
from pathlib import Path


def main():
    ap = argparse.ArgumentParser()
    for name in ("repo", "packet", "out"):
        ap.add_argument(name, type=Path)
    args = ap.parse_args()
    p = json.loads((args.packet/"paid.json").read_bytes())
    missing_recent = json.loads((args.packet/"recent-boundary.json").read_bytes())
    screen = args.repo/"artifacts/kv-cache-reuse/rolling-pilots/projected-bounds/screen/lifecycle.json"
    reference = json.loads(screen.read_bytes())["ends"]
    publication = p["publisher_runs"]
    metadata_transfers = 0
    writers = []
    for i, run in enumerate(publication):
        count, claim = run["count"], run["claimed_per_phase"]
        lines = lambda length: 128*((length+127)//128)
        code_B = 2*lines((count-claim)*20)
        rank_B = 2*lines(claim*2)
        rails_B = (count//128)*512
        static_B = (32768+128+8192) if i == 0 else 0
        peg_B = 128 if i == 0 else 0
        assert [code_B,rank_B,rails_B,128,512,static_B,peg_B] == [
            run[n] for n in ("codes_B","rank_B","rails_B","descriptor_B","native_rails_write_B",
                             "static_basis_width_anchor_B","persisted_row_zero_pegs_write_B")]
        meta = code_B+rank_B+rails_B+128+512+static_B+peg_B
        old = (512+128) if i else 0
        assert old == run["global_rails_read_B"]+run["row_zero_pegs_read_B"]
        assert run["generated_digits_per_row"] == 128 and run["new_raw_backing_B"] == count*256
        metadata_transfers += meta+old
        writers.append(dict(start=run["start"],meta_write_B=meta,prior_meta_read_B=old,
                            cumulative_meta_transfers_B=metadata_transfers,
                            generated_digits=count*128,field_multiplications=count*128*11))
    rows = []
    cumulative_gain = 0
    for i, (e, baseline) in enumerate(zip(p["endpoints"],reference,strict=True)):
        assert e["offset"] == baseline["offset"]
        assert e["split_K_B"] == baseline["comparators"]["split"]["query_K_B"]
        n, m = e["n"], e["pool"]
        assert baseline["common_raw_K_publication_B"] == 256*(n-publication[0]["count"])
        measured = (e["split_K_B"]+e["split_V_B"])-(e["query_K_B"]+e["issuer"]["values"])
        assert measured == e["split_joint_margin_B"]
        cumulative_gain += measured
        runs = writers[:1 if i==0 else 4]
        # The initial tail and appended raw slots become the sealed backing by
        # address reuse. Every extant K row has been written once in this lower bill.
        candidate = n*256 + runs[-1]["cumulative_meta_transfers_B"]
        split = baseline["comparators"]["split"]["cumulative_K_publication_B"]
        residual = candidate-split-cumulative_gain
        extra_cold = publication[0]["count"]*256
        fallback = e["double_bound_control"] if not i else missing_recent["endpoints"][1]["fallback"]
        assert fallback["earlier_raw_K_B"]+fallback["remaining_raw_K_B"] == n*256
        assert fallback["earlier_raw_V_B"]+fallback["remaining_raw_V_B"] == n*256
        assert fallback["K_B"] == n*256+fallback["sunk_index_B"]
        assert fallback["V_B"] == n*256 and fallback["norm_B"] == 128
        rows.append(dict(offset=e["offset"],query_joint_saving_B=measured,
                         query_K_B=e["query_K_B"],query_V_B=e["issuer"]["values"],
                         query_norm_B_common=128,split_K_B=e["split_K_B"],split_V_B=e["split_V_B"],
                         query_field_multiplications=e["components"]["generated_query_digits"]*11,
                         cumulative_raw_backing_including_native_tail_B=n*256,
                         cumulative_metadata_transfers_B=runs[-1]["cumulative_meta_transfers_B"],
                         cumulative_candidate_publication_optimistic_B=candidate,
                         cumulative_split_publication_B=split,cumulative_measured_query_gain_B=cumulative_gain,
                         cumulative_extra_after_measured_queries_optimistic_B=residual,
                         cumulative_extra_if_one_cold_input_pass_reread_B=residual+extra_cold,
                         fallback_K_B=fallback["K_B"],fallback_V_B=fallback["V_B"]))
    result = dict(writers=writers,endpoints=rows,
                  comparison="Fused shared input with fresh raw backing, active tail row slots reused at seal, writer statics resident, common norm cancels. The second bill charges the second standalone cold raw K pass. Only the two measured endpoint queries enter.")
    with args.out.open("x") as f:
        json.dump(result,f,indent=2)
        f.write("\n")
    print(json.dumps(rows))


if __name__ == "__main__":
    main()
