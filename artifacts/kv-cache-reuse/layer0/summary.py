"""Report rank-p95 joint cache read ratios by panel, workload, and context."""
from collections import defaultdict
import argparse
import json
from math import ceil
from pathlib import Path

MODES = ("cold_joint_exact_bytes", "bounded_joint_exact_bytes")


def rank95(values):
    values = sorted(values)
    return values[ceil(0.95 * len(values))-1]


def summarize(calls):
    result = dict(calls=len(calls), prompts=len({(call["panel"],call["prompt"]) for call in calls}))
    result["raw_tail_rows_range"] = [min(call["tail"] for call in calls),max(call["tail"] for call in calls)]
    for mode in MODES:
        field = mode.removesuffix("_joint_exact_bytes")
        result[field] = dict(
            p95_bytes=rank95(call[mode] for call in calls),
            dense_bf16_p95_fraction=rank95(call[mode]/call["dense_bf16_bytes"] for call in calls),
            deflate_key_raw_value_p95_fraction=rank95(call[mode]/call["full_packed_key_raw_values_bytes"]["deflate"] for call in calls),
            deflate_key_coded_value_p95_fraction=rank95(call[mode]/call["full_packed_key_coded_values_bytes"]["deflate"] for call in calls))
    return result


def main(args):
    cohorts = defaultdict(list)
    receipts = []
    for panel, receipt, manifest in args.panel:
        traces = json.loads(Path(receipt).read_bytes())["traces"]
        pin = json.loads(Path(manifest).read_bytes())
        for row in pin["prompts"]:
            prompt = row["id"]
            trace = traces[prompt]
            receipts.append((panel, trace))
            workload = trace["workload"]
            context = row.get("nominal_context", pin.get("nominal_context"))
            kind = "greedy" if panel == "greedy" else "teacher-forced"
            for call in trace["calls"]:
                tagged = dict(call, panel=panel, prompt=prompt, tail=call["n"]-trace["pool"])
                for key in [("all",), ("all",workload), ("all",context,workload),
                            (kind,), (kind,workload), (kind,context,workload)]:
                    cohorts[key].append(tagged)
    summary = {"/".join(map(str,key)):summarize(value) for key,value in cohorts.items()}
    payload = dict(calls=summary, prompt_receipts=len(receipts),
                   exact_bf16_words=2*sum(trace["exact_word_pairs"] for _,trace in receipts),
                   cold_max_table_payload_bytes=max(trace["cold_read_full"]["resident_prototype_payload_bytes"] for _,trace in receipts),
                   bounded_max_table_payload_bytes=max(trace["bounded_read_full"]["resident_prototype_payload_bytes"] for _,trace in receipts),
                   nocompression_full_output_spool_bytes=0,
                   lru_checked_outputs=2*len(receipts),
                   p95_rule="nearest rank, ceil(0.95*N), descriptive per-query")
    args.output.write_text(json.dumps(payload, indent=2, sort_keys=True)+"\n")
    print("subset n cold/dense cold/coded bounded/dense bounded/coded [percent]")
    for key,value in sorted(summary.items()):
        cold,bounded=value["cold"],value["bounded"]
        numbers=[cold["dense_bf16_p95_fraction"],cold["deflate_key_coded_value_p95_fraction"],
                 bounded["dense_bf16_p95_fraction"],bounded["deflate_key_coded_value_p95_fraction"]]
        print(key,value["calls"],*(f"{100*x:.2f}" for x in numbers))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--panel", action="append", nargs=3, required=True)
    main(parser.parse_args())
