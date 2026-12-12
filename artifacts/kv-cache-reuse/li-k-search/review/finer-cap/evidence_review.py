"""Pin review inputs and compare a clean execution with immutable author evidence."""
import argparse
from pathlib import Path

from archive_review import CAP_SHA, CAPTURE, EVIDENCE_SHA, HERE, LAYERS, PRIOR, SEARCH, SUBJECT, SUBJECT_SHA, file_hash, read, write

REPO=HERE.parents[4]
POLICY_SHA="d2f7f631de8e11fb40aa5cff03393696386ec8d4cc350d4214ec0ac2715befab"
REGISTRATION_SHA="d2b55b3e55ef02373c3f2e9bdb7545b24da84dcc590b62da78ee1f473f0dde64"
FULL_REVIEW_SHA="b103f46c8876c851bc31abf84799de34c48e49ae88c202b3e370b963c6cd2931"


def inputs():
    assert file_hash(SUBJECT/"SHA256SUMS")==SUBJECT_SHA and file_hash(SUBJECT/"evidence.sha256")==EVIDENCE_SHA
    assert file_hash(SUBJECT/"policy.sha256")==POLICY_SHA and file_hash(SUBJECT/"registration.json")==REGISTRATION_SHA
    assert file_hash(CAPTURE/"manifest.json")==CAP_SHA and file_hash(PRIOR/"accounting.json")==FULL_REVIEW_SHA
    pinned=set()
    def add_list(path,base):
        pinned.add(path.resolve())
        for line in path.read_text().splitlines():
            want,name=line.split("  ",1)
            p=(base/name).resolve()
            assert p.is_relative_to(REPO) and file_hash(p)==want, name
            pinned.add(p)
    for name in ("policy.sha256","dependencies.sha256","audit-dependencies.sha256","evidence.sha256","SHA256SUMS"):
        add_list(SUBJECT/name,SUBJECT)
    older=HERE.parent/"decode-workload"
    for path in (PRIOR/"SHA256SUMS",PRIOR/"inputs.sha256",older/"SHA256SUMS"):
        add_list(path,REPO)
    add_list(PRIOR/"design.sha256",PRIOR)
    for name in ("capture.sha256","policy.sha256","dependencies.sha256"):
        add_list(SEARCH/"decode-workload"/name,SEARCH/"decode-workload")
    for entity in ("AGENTS.md","CONTRIBUTING.md","records/6ff60e91-f7a4-4257-ba96-5232ea94e392.md"):
        pinned.add(REPO/entity)
    return "".join(file_hash(p)+"  "+p.relative_to(REPO).as_posix()+"\n" for p in sorted(pinned))


def implementation(results,tables):
    matches={}
    def identical(original,fresh):
        got=file_hash(fresh)
        assert got==file_hash(original),original
        matches[original.relative_to(SUBJECT).as_posix()]=got
    for layer in LAYERS:
        tag=f"{layer:02}"
        for name in (f"writer-{tag}.json",f"receipt-{tag}.json",f"author-check-{tag}.json"):
            identical(SUBJECT/"results"/name,results/name)
        original=SUBJECT/"results"/("layer-"+tag)
        repeated=results/("layer-"+tag)
        assert sorted(f.name for f in original.iterdir())==sorted(f.name for f in repeated.iterdir())
        for p in sorted(original.iterdir()):
            identical(p,repeated/p.name)
    identical(SUBJECT/"fixtures.json",results/"fixtures.json")
    for name in ("summary.json","calls.csv","lifecycle.csv","cumulative.csv","heterogeneous.csv","tradeoffs.csv"):
        identical(SUBJECT/name,tables/name)
    assert len(matches)==37

    peaks,lives,differences=0,0,[]
    peak_ranges={"seal":[],"decode_31":[],"decode_127":[],"first_long_cold":[]}
    for layer in LAYERS:
        tag=f"{layer:02}"
        name=f"allocations-{tag}.json"
        recorded=read(SUBJECT/"results"/name)
        observed=read(results/name)
        assert set(recorded)==set(observed)=={"decode_pool_31","decode_pool_127","full_cold_mass_1_over_40",
            "full_cold_RMS_value",*(f"seal_and_encode_{i}" for i in (1,16,17,127))}
        for op,sample in observed.items():
            before=recorded[op]
            assert set(sample)==set(before)=={"traced_live_B","traced_peak_B"}
            assert sample["traced_peak_B"]>=sample["traced_live_B"]>0
            assert before["traced_peak_B"]>=before["traced_live_B"]>0
            peaks+=sample["traced_peak_B"]==before["traced_peak_B"]
            lives+=sample["traced_live_B"]==before["traced_live_B"]
            if before!=sample:
                differences.append({"layer":layer,"operation":op,"deposited":before,"replayed":sample})
            group=("seal" if op.startswith("seal") else "first_long_cold" if op.startswith("full") else
                   "decode_31" if op.endswith("31") else "decode_127")
            peak_ranges[group].append(sample["traced_peak_B"])
    return {"exact_files":matches,"deterministic_matches":len(matches),
            "sampled_allocations":24,"matched_live_samples":lives,"matched_peak_samples":peaks,
            "replay_allocation_differences":differences,
            "replayed_peak_ranges_B":{k:[min(v),max(v)] for k,v in peak_ranges.items()}}


def receipt(folder):
    layers=[read(folder/f"native-{l:02}.json") for l in LAYERS]
    prices=read(folder/"accounting.json")
    edges=read(folder/"boundaries.json")
    implementation=read(folder/"implementation.json")
    execution=read(SUBJECT/"execution.json")
    counts={"native_blocks_and_first_extrema_checked":sum(v["archive"]["seals"] for v in layers),
        "codec_candidates_rebuilt":sum(v["archive"]["native_candidate_roundtrips"] for v in layers),
        "row_head_supports_compared_once_per_query":sum(v["support_pairs_once_per_query"] for v in layers),
        "head_certificates_reissued":sum(2*len(v["decisions"]) for v in layers),
        "seed_or_all_known_checkpoints_checked":sum(v["checkpoints"] for v in layers)}
    assert counts==execution["postdecision_check"]
    assert implementation["deterministic_matches"]==37
    from fractions import Fraction
    ratios={}
    for k in ("mass_1_over_40","RMS_value"):
        fraction=max(Fraction(*v["dense_maxima"][k]["omitted_fraction_upper"]) for v in layers)
        ratios[k]={"largest_dense_omitted_fraction_upper":[fraction.numerator,fraction.denominator],
            "largest_dense_RMS_error_upper_x1e8":max(v["dense_maxima"][k]["rms_error_upper_x1e8"] for v in layers)}
    primary={k:{m:costs[m] for m in ("cap8","quadratic","append_complete_blocks","raw_K")}
             for k,costs in prices["aggregate_all_phases"]["long_sixteen"].items()}
    return {"subject_index_sha256":SUBJECT_SHA,"subject_core_sha256":EVIDENCE_SHA,
        "registered_policy_sha256":POLICY_SHA,"capture_manifest_sha256":CAP_SHA,
        "input_manifest_sha256":file_hash(folder/"inputs.sha256"),"prior_complete_panel_sha256":FULL_REVIEW_SHA,
        "native_checks":counts,"FP32_words":sum(v["FP32_words"] for v in layers),
        "all_streams_exhausted_B":sum(v["u32_address_stream_bytes_exhausted"] for v in layers),
        "strictly_tighter_raw_eight_bit_scores":sum(v["support_pairs_once_per_query"]-
            v["eight_bit_upper_equals_four_bit"] for v in layers),
        "original_four_bit_blocks_matched":sum(v["archive"]["historical_four_bit_blocks_matched"] for v in layers),
        "historical_capture_prefix_pairs_matched":sum(v["historical_recap_prefix_pairs"] for v in layers),
        "per_criterion_bounds":ratios,"primary":primary,"table_rows_verified":prices["table_rows"],
        "cold_method_prices_verified":prices["method_costs_checked"],
        "cumulative_method_prices_verified":prices["all_cumulative_method_costs_checked"],
        "synthetic_calls":len(edges["directory_and_issuer"]["causal_calls"]),
        "malformed_inputs_rejected_by_both_readers":(len(edges["frame"]["strict_rejections_by_both"])+
            len(edges["directory_and_issuer"]["root_rejections_by_both"])+
            len(edges["directory_and_issuer"]["directory_rejections_by_both"])),
        "deterministic_author_files_matched":implementation["deterministic_matches"]}


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs",type=Path)
    ap.add_argument("--receipts",type=Path)
    ap.add_argument("--results",type=Path)
    ap.add_argument("--tables",type=Path)
    ap.add_argument("--output",type=Path)
    args=ap.parse_args()
    if args.inputs:
        args.inputs.write_text(inputs())
    if args.receipts:
        assert args.output
        write(args.output,receipt(args.receipts))
    if args.results:
        assert args.tables and args.output
        write(args.output,implementation(args.results,args.tables))
