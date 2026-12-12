"""Check frozen code-panel ledgers and tabulate compact-reader comparisons.

This uses only the standard library. It verifies recorded predicates and costs,
not the geometric proof or an independent replay of the original words.
"""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
REPO = HERE.parents[3]
RESULTS_SHA = "e8f696c112a61d979695c2a4ca1f40f296a27609a06e02be0a3a9199b4940c3f"
STRONG_SHA = "06e534cc6b677a2fced3fa4d3a968445cf9bc850a4a6ffcb2ff815e146435cb3"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(path.read_text())


def gates(head, criterion):
    a, u = head["retained_lower_ticks"], head["unopened_upper_ticks"]
    assert a > 0 and u >= 0
    ordinary = 39 * u <= a
    if criterion == "mass_1_over_40":
        assert ordinary
    else:
        e = u + head["retained_rounding_allowance_ticks"]
        b = head["unopened_upper_weight_times_norm"] + head["retained_rounding_times_norm"]
        s = head["retained_lower_weight_times_norm"]
        s2 = head["retained_lower_weight_times_squared_norm"]
        value = e <= a and s2 > 0 and (500 * 129 * (a * b + e * s)) ** 2 <= (23 * 128) ** 2 * a ** 3 * s2
        full = u == 0 and 512 * e <= a
        assert value or full
        assert head["dense_original_RMS_error_upper_times_1e8"] <= 5_000_000
    words = bytes.fromhex(head["FP32_words_little_endian_hex"])
    assert len(words) == 512 and sha256(words).hexdigest() == head["FP32_sha256"]
    return int(ordinary)


def main():
    manifest = HERE / "RESULTS-SHA256SUMS"
    assert digest(manifest) == RESULTS_SHA
    for line in manifest.read_text().splitlines():
        expected, name = line.split(None, 1)
        assert digest(REPO / name) == expected
    strong_path = STUDY / "review/root-aggregate-controls/full-key-codecs.json"
    assert digest(strong_path) == STRONG_SHA
    strong = {(c["layer"], c["rows"], k): v["new_full_K_plus_selected_V_B"]
              for c in load(strong_path)["calls"] if c["panel"] == "cpython"
              for k, v in c["comparisons"].items()}
    previous = {(c["layer"], c["rows"]): c for c in load(STUDY / "aggregate-native/summary.json")["calls"]}
    rows, lifecycle, totals = [], [], {}
    for layer in (0, 13, 27):
        data = load(HERE / f"results/receipt-{layer:02}.json")
        assert [c["rows"] for c in data["calls"]] == [4097, 4098, 16385, 16386]
        writer = load(STUDY / f"aggregate-native/results/writer-{layer:02}.json")["query_and_publication"]
        sums = Counter()
        for call in data["calls"]:
            n = call["rows"]
            for node in call["results"]:
                arm, kind = node["arm"], node["criterion"]
                cost = node["cold_source_index_B"]
                assert cost == sum(node["charged_sources"].values())
                assert node["charged_sources"]["original_K_B"] == 256 * node["bought_original_K_rows"]
                assert node["charged_sources"]["original_V_B"] == 256 * node["bought_original_V_rows"]
                assert len(node["head_results"]) == 2
                ordinary = sum(gates(h, kind) for h in node["head_results"])
                controls = dict(node["controls"])
                old = previous[layer, n]["criteria"][kind]
                controls["best_prior_four_cap_policies_B"] = old["best_of_four_cap_only_policies_B"]
                controls["previous_32_bin_no_mark_B"] = old["methods"]["secondary_no_mark"]["cold_B"]
                controls["strong_full_K_selected_V_B"] = strong[layer, n, kind]
                wins = {k: cost < v for k, v in controls.items()}
                wins["all_listed_controls"] = all(wins.values())
                scratch = node["compact_private_scratch"]
                private = scratch["private_accesses"]["logical_total_B"] if scratch else 0
                if scratch:
                    access = scratch["private_accesses"]
                    assert private == sum(access["reads_B"].values()) + sum(access["writes_B"].values())
                key = f"{arm}/{kind}"
                t = totals.setdefault(key, {"strict_wins_out_of_12": Counter(), "sum_cold_B": 0,
                                           "savings_vs_controls_B": Counter(), "ordinary_heads_out_of_24": 0,
                                           "wins_vs_matched_if_private_arrays_spill": 0})
                t["strict_wins_out_of_12"].update({k: int(v) for k, v in wins.items()})
                t["sum_cold_B"] += cost
                t["savings_vs_controls_B"].update({k: v - cost for k, v in controls.items()})
                t["ordinary_heads_out_of_24"] += ordinary
                t["wins_vs_matched_if_private_arrays_spill"] += cost + private < controls["matched_no_mark_per_key_caps_B"]
                sums[arm, kind] += cost
                rows.append({"layer": layer, "rows": n, "arm": arm, "criterion": kind, "cold_B": cost,
                             "controls_B": controls, "wins": wins, "private_logical_accesses_B": private,
                             "additional_private_capacity_upper_B": scratch["private_buffer_peak_including_fused_tile_upper_B"] if scratch else 0,
                             "K_rows": node["bought_original_K_rows"], "V_rows": node["bought_original_V_rows"],
                             "maximum_observed_original_RMS_error_upper_times_1e8": max(h["dense_original_RMS_error_upper_times_1e8"] for h in node["head_results"])})
        for (arm, kind), query in sorted(sums.items()):
            name = "no_mark_per_key_caps" if arm == "cap" else "no_mark_per_key_spectrum"
            for schedule in ("two_requested_pool_prefixes", "every_seal"):
                publication = writer[kind][name]["schedules"][schedule]["index_build_reads_writes_B"]
                raw = writer[kind]["raw_allK_selectV"]["schedules"][schedule]["four_queries_plus_index_build_B"]
                lifecycle.append({"layer": layer, "arm": arm, "criterion": kind, "schedule": schedule,
                                  "four_query_B": query, "index_publication_B": publication,
                                  "total_B": query + publication, "raw_full_K_total_B": raw,
                                  "wins_raw_full_K": query + publication < raw})
    print(json.dumps({"results_manifest_sha256": RESULTS_SHA, "strong_full_K_receipt_sha256": STRONG_SHA,
                      "calls": rows, "totals": totals, "four_call_publication": lifecycle,
                      "scope": "Recorded predicates, cold backing bytes and explicit private logical accesses; no latency or physical memory-traffic measurement."}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
