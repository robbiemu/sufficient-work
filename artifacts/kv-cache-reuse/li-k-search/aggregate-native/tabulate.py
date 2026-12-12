"""Tabulate every frozen code-panel call and recheck its serialized predicates.

This independent root tabulator imports no reader or author summary module.
It checks deposited integer ledgers, not the hidden-weight soundness proof.
"""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
KINDS = ("mass_1_over_40", "RMS_value")
RESULTS_SHA = "95efcaea6bb0cd8e10d13c1404baf9679e06623beb4bfb6ea14d07afb32156d1"
CAPTURE_SHA = "41ed59bfd7f053c6d0ffc51f4ab325721513b55bb18fa70a7c66a42a6ec60bb0"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(name):
    return json.loads((HERE / "results" / name).read_text())


def predicates(head, kind):
    a = head["retained_lower_ticks"]
    u = head["unopened_upper_ticks"]
    assert a > 0 and u >= 0
    ordinary = 39 * u <= a
    if kind == "mass_1_over_40":
        assert ordinary
    else:
        e = u + head["retained_rounding_allowance_ticks"]
        b = head["unopened_upper_weight_times_norm"] + head["retained_rounding_times_norm"]
        s = head["retained_lower_weight_times_norm"]
        s2 = head["retained_lower_weight_times_squared_norm"]
        value_gate = e <= a and s2 > 0 and (500 * 129 * (a * b + e * s)) ** 2 <= (23 * 128) ** 2 * a ** 3 * s2
        exhausted_mass_gate = u == 0 and 512 * e <= a
        assert value_gate or exhausted_mass_gate
        assert head["dense_original_RMS_error_upper_times_1e8"] <= 5_000_000
    return ordinary


def checked_node(node, kind, primary):
    fields = node["charged_source_index"] if primary else node["charged"]
    total = node["cold_including_external_tape_B"]
    wire = sum(fields.values())
    if primary:
        assert wire == node["cold_source_index_B"]
        assert total >= wire
    else:
        assert total == wire
    assert fields["original_K_B"] % 256 == fields["original_V_B"] % 256 == 0
    ordinary = sum(predicates(h, kind) for h in node["heads"])
    assert len(node["heads"]) == 2
    return {
        "cold_B": total,
        "charged": fields,
        "ordinary_mass_heads_certified_at_this_stop": ordinary,
        "maximum_observed_original_RMS_error_upper_times_1e8": max(
            h["dense_original_RMS_error_upper_times_1e8"] for h in node["heads"]),
        "original_K_rows": fields["original_K_B"] // 256,
        "retained_V_rows": fields["original_V_B"] // 256,
    }


def main():
    manifest = HERE / "RESULTS-SHA256SUMS"
    assert digest(manifest) == RESULTS_SHA
    assert digest(HERE / "capture/manifest.json") == CAPTURE_SHA
    for line in manifest.read_text().splitlines():
        expected, name = line.split(None, 1)
        assert digest(REPO / name) == expected, name
    rows = []
    totals = {}
    first = {str(b): Counter() for b in (4, 16)}
    for layer in (0, 13, 27):
        primary = read(f"receipt-{layer:02}.json")
        secondary = read(f"incremental-{layer:02}.json")
        assert primary["layer"] == secondary["layer"] == layer
        assert primary["capture_manifest_sha256"] == CAPTURE_SHA
        assert [c["rows"] for c in primary["calls"]] == [4097, 4098, 16385, 16386]
        for call, later in zip(primary["calls"], secondary["calls"], strict=True):
            assert call["rows"] == later["rows"]
            arms = {arm["cells"]: arm for arm in call["arms"]}
            modes = {mode["mark_stage"]: mode for mode in later["modes"]}
            assert set(arms) == {4, 16} and set(modes) == {False, True}
            row = {"layer": layer, "rows": call["rows"], "initial": {}, "criteria": {}}
            for cells, arm in arms.items():
                observed = []
                for h in (0, 1):
                    gates = arm["initial_frozen_set_tests"]
                    observer = arm["initial_dense_observer"][h]
                    retained = observer["retained_ticks"][0]
                    omitted = observer["omitted_ticks"][1]
                    item = {"true_omitted_fraction_upper": [omitted, retained + omitted]}
                    first[str(cells)]["true_mass_at_most_1_over_40"] += int(39 * omitted <= retained)
                    for mode in ("cap", "moment"):
                        gate = gates[f"mass_1_over_40/{mode}/{h}"]
                        upper, lower = gate["unopened_upper_ticks"], gate["retained_lower_ticks"]
                        assert gate["passes"] == (39 * upper <= lower)
                        first[str(cells)][mode + "_certifies_initial_set"] += int(gate["passes"])
                        item[mode + "_omitted_fraction_upper"] = [upper, lower + upper]
                    observed.append(item)
                row["initial"][str(cells)] = observed
            for kind in KINDS:
                controls = arms[16]["closures"][kind]["moment"]["controls"]
                nodes = {
                    "primary_4": (arms[4]["closures"][kind]["moment"], arms[4]["closures"][kind]["cap"], True),
                    "primary_16": (arms[16]["closures"][kind]["moment"], arms[16]["closures"][kind]["cap"], True),
                    "secondary_no_mark": (modes[False]["results"]["moment"][kind], modes[False]["results"]["cap"][kind], False),
                }
                all_caps = [arms[b]["closures"][kind]["cap"]["cold_including_external_tape_B"] for b in (4, 16)]
                all_caps += [modes[m]["results"]["cap"][kind]["cold_including_external_tape_B"] for m in (False, True)]
                result = {"whole_reader_controls_B": controls, "best_of_four_cap_only_policies_B": min(all_caps), "methods": {}}
                for name, (node, cap, is_primary) in nodes.items():
                    assert node["controls"] == cap["controls"] == controls
                    data = checked_node(node, kind, is_primary)
                    checked_node(cap, kind, is_primary)
                    cost = data["cold_B"]
                    matched = cap["cold_including_external_tape_B"]
                    win = {
                        "matched_cap": cost < matched,
                        "all_historical_and_matched": cost < min(matched, *controls.values()),
                        "all_historical_and_all_four_cap_policies": cost < min(*all_caps, *controls.values()),
                        **{key: cost < value for key, value in controls.items()},
                    }
                    data.update(matched_cap_B=matched, wins=win)
                    result["methods"][name] = data
                    count = totals.setdefault(f"{name}/{kind}", Counter())
                    count.update({k: int(v) for k, v in win.items()})
                    count["ordinary_mass_heads_certified_at_own_stop"] += data["ordinary_mass_heads_certified_at_this_stop"]
                row["criteria"][kind] = result
            rows.append(row)
    assert len(rows) == 12
    output = {"capture_manifest_sha256": CAPTURE_SHA, "results_manifest_sha256": RESULTS_SHA,
              "call_count": 12, "head_count": 24, "initial_counts_over_24": first,
              "strict_comparison_counts_over_12": totals, "calls": rows,
              "scope": "Cold source/index/tape bills. Separate criteria and policies. Scratch, construction and latency are not included in these query totals."}
    print(json.dumps(output, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
