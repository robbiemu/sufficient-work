"""Compute warm transfer headroom and persistent cache capacity from paired receipts."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path

LINE = 128
WIDTH = 128
MAX_TAIL = 191


def p05(values):
    return sorted(values)[(5 * len(values) + 99) // 100 - 1]


def staged_payload(heads):
    # Staged slots for serially decoding K or V into the same buffer.
    # Codec state, reduction scratch and implementation internals are separate.
    fields = {
        "raw_suffix_KV_B": MAX_TAIL * WIDTH * 2 * 2,
        "decode_buffer_B": MAX_TAIL * WIDTH * 8,
        "query_numerator_and_output_B": 3 * heads * WIDTH * 8,
        "weight_endpoints_B": 2 * heads * MAX_TAIL * 8,
        "certificate_line_window_B": 8 * LINE,
    }
    return {"fields": fields, "payload_B": sum(fields.values())}


def margin(receipts, arm):
    layers = defaultdict(dict)
    capacity = defaultdict(lambda: [0, 0])
    for file in sorted(receipts.glob("*.json.gz")):
        with gzip.open(file, "rt", encoding="utf-8") as stream:
            case = json.load(stream)
        name = case["case"]
        groups = case["groups"]
        info = (case["model"], case["nominal_context"], case["sharing_heads"], case["workload"])
        rows = defaultdict(lambda: [0, 0, 0, None, 0])
        for row in case["rows"]:
            full = row["arms"]["complete"]
            candidate = row["arms"][arm]
            assert full["terminal_uncertified"] is None and candidate["terminal_uncertified"] is None
            stack = rows[row["offset"]]
            stack[0] += full["bytes"] - candidate["bytes"]
            stack[1] += full["bytes"]
            stack[2] += row["pages"]
            assert stack[3] in (None, row["phase"])
            stack[3] = row["phase"]
            stack[4] += 1
        assert all(values[4] == groups for values in rows.values())
        assert case["layer"] not in layers[name]
        layers[name][case["layer"]] = (info, rows)
        for group in case["wire"]:
            for state in group["capacity_states"]:
                pair = capacity[name, state["last"]]
                pair[0] += state["capacity_at_last"][arm]
                pair[1] += state["capacity_at_last"]["complete"]

    observations = defaultdict(list)
    cases = {}
    for name, entries in sorted(layers.items()):
        records = list(entries.values())
        (model, context, heads, workload), first = records[0]
        key = f"{model}/{context}"
        for info, rows in records:
            assert info == (model, context, heads, workload) and rows.keys() == first.keys()
        for offset, row in first.items():
            same_call = [values[offset] for _, values in records]
            assert all(p[3] == row[3] for p in same_call)
            saved, full, tiles = (sum(p[i] for p in same_call) for i in range(3))
            observations[key].append(dict(case=name, offset=offset, phase=row[3],
                                          saved_B=saved, complete_B=full, group_tiles=tiles))
        peaks = [v for (case_id, _), v in capacity.items() if case_id == name]
        cases[name] = dict(layer_count=len(records), sharing_heads=heads, workload=workload,
                           candidate_peak_persistent_B=max(v[0] for v in peaks),
                           complete_peak_persistent_B=max(v[1] for v in peaks),
                           peak_matched_additional_B=max(v[0]-v[1] for v in peaks))

    panels = {}
    for name, rows in sorted(observations.items()):
        warm = [row for row in rows if row["phase"] == "warm"]
        values = [row["saved_B"] for row in warm]
        per_tile = p05([Fraction(row["saved_B"], row["group_tiles"]) for row in warm])
        tail_bytes = p05(values)
        panels[name] = dict(
            sampled_stack_calls=len(rows),
            warm_stack_calls=len(warm),
            warm_p05_savings_B=tail_bytes,
            warm_mean_savings_B=sum(values)/len(warm),
            warm_p05_savings_B_per_group_tile=float(per_tile),
            warm_p05_savings_lines_per_group_tile=float(per_tile/LINE),
            ideal_margin_us_at_200_GBps=tail_bytes/2e5,
            ideal_margin_us_at_400_GBps=tail_bytes/4e5,
            staged_group_payload=staged_payload(cases[rows[0]["case"]]["sharing_heads"]),
            sampled_deltas=rows,
        )
    return {"arm": arm, "panels": panels, "cases": cases}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("receipts", type=Path)
    parser.add_argument("arm")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(margin(args.receipts, args.arm), indent=2) + "\n")


if __name__ == "__main__":
    main()
