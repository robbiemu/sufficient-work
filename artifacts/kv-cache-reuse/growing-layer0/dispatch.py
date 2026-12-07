"""Join repeated-seal layer 0 with the published matched layer-13 and 27 readers."""

import argparse
from collections import defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path


PACKET = Path("artifacts/kv-cache-reuse")
SELECTIVE = PACKET / "coded-projection-deflate.json.gz"
COMPLETE = PACKET / "projection/coded-value-stream.json.gz"
ORIGINAL = PACKET / "layer0/greedy-joint.json"


def read(path):
    return json.loads(gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_bytes())


def key(row):
    return row["prompt"], row["offset"], row["layer"], row["group"]


def p95(values):
    values = sorted(values)
    return values[(95 * len(values) - 1) // 100]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replay", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--table", choices=("large", "capped"), default="large")
    args = parser.parse_args()
    complete = {key(row): row["key_bytes"] + row["value_bytes"] for row in read(COMPLETE)["rows"]}
    selective = {}
    for row in read(SELECTIVE)["rows"]:
        item = key(row)
        assert complete[item] == row["full_coded"]
        selective[row["mode"], item] = row

    new = read(args.replay)["results"]
    ledgers = defaultdict(list)
    policies = {}
    for prompt, trace in read(ORIGINAL)["traces"].items():
        replay = new[f"archive:{prompt}"]
        exact = replay["best_fixed_exact"]
        table = replay["totals"][args.table]
        eligible = table["ratio_of_optimistic_exact_lifetime_floor"]["bounded"] < 1
        calls = {call["position"]: call for call in replay["calls"]}
        construction = sum(table["total_writer"].values())
        exact_build = replay["exact_totals"][exact]["lifetime_bytes"] - replay["exact_totals"][exact]["decode_reads"]
        amortized = construction / replay["decode_calls"]
        exact_amortized = exact_build / replay["decode_calls"]
        policies[prompt] = dict(layer0_reader="bounded_deduplication" if eligible else exact, exact=exact,
                                bounded_lifetime_over_free_encoder_floor=table["ratio_of_optimistic_exact_lifetime_floor"]["bounded"],
                                layer0_writer_amortized_bytes=amortized if eligible else exact_amortized,
                                comparator_layer0_writer_amortized_bytes=exact_amortized)
        for old in trace["calls"]:
            position = old["position"]
            offset = old["offset"]
            if not offset:
                continue
            call = calls[position]
            assert call["dense_bytes"] == old["dense_bf16_bytes"]
            assert position - replay["prefill_rows"] == offset
            refs = [(prompt, offset, layer, group) for layer in (0, 13, 27) for group in (0, 1)]
            coded_bytes = {layer: sum(complete[item] for item in refs if item[2] == layer) for layer in (0, 13, 27)}
            layer0_exact = call["exact_bytes"][exact]
            layer0_chosen = call["dictionary"][args.table]["external_scan_bytes"]["bounded"] if eligible else layer0_exact
            full_coded = sum(coded_bytes.values())
            full_middle_last = coded_bytes[13] + coded_bytes[27]
            row = dict(prompt=prompt, position=position, offset=offset, dense=3 * call["dense_bytes"],
                       full_coded_all=full_coded,
                       exact_baseline0_full_coded13_27=layer0_exact + full_middle_last,
                       repeated_seal0_full_coded13_27=layer0_chosen + full_middle_last)
            for mode in ("shared", "static"):
                chosen = [selective[mode, item] for item in refs if item[2] == 13]
                assert all(item["position"] == position and item["n"] * 1024 == call["dense_bytes"] for item in chosen)
                row[mode] = layer0_chosen + sum(item["total"] for item in chosen) + coded_bytes[27]
                row[f"{mode}_plus_layer0_amortized_writer"] = row[mode] + policies[prompt]["layer0_writer_amortized_bytes"]
            ledgers[prompt.split("-")[0]].append(row)
    summary = {}
    layouts = ("full_coded_all", "exact_baseline0_full_coded13_27", "repeated_seal0_full_coded13_27",
               "static", "shared", "static_plus_layer0_amortized_writer", "shared_plus_layer0_amortized_writer")
    for workload, rows in ledgers.items():
        assert len(rows) == 30
        summary[workload] = {
            mode: dict(p95_fraction_dense=p95(row[mode]/row["dense"] for row in rows),
                       paired_p95_delta_vs_full_coded_as_fraction_dense=p95(
                           (row[mode]-row["full_coded_all"])/row["dense"] for row in rows),
                       wins_vs_full_coded=sum(row[mode]<row["full_coded_all"] for row in rows))
            for mode in layouts}
    hashes = {str(p.relative_to(PACKET)): sha256(p.read_bytes()).hexdigest() for p in (SELECTIVE, COMPLETE, ORIGINAL)}
    hashes["repeated_seal_layer0_evidence"] = sha256(args.replay.read_bytes()).hexdigest()
    receipt = dict(input_sha256=hashes,
                   scope="matched native development operands, selected query offsets; construction charged only for layer 0",
                   layer0_writer_table=args.table,
                   layer0_gate="bounded reader only when its full charged layer-0 lifetime beats the optimistic exact floor",
                   policies=policies, rows=ledgers, summary=summary)
    args.output.write_text(json.dumps(receipt, sort_keys=True, indent=2) + "\n")


if __name__ == "__main__":
    main()
