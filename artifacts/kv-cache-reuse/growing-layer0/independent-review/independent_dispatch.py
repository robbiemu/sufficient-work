import math
from pathlib import Path

import numpy as np

from independent_reader import GREEDY, cli, file_hash, hash_words, load


PACKET = Path("artifacts/kv-cache-reuse")
OLD_JOINT = "layer0/greedy-joint.json"
SELECTIVE = "coded-projection-deflate.json.gz"
FULL = "projection/coded-value-stream.json.gz"
LAYERS = (0, 13, 27)
GROUPS = (0, 1)
MODES = ("static", "shared")


def quantile(values):
    return sorted(values)[math.ceil(.95 * len(values)) - 1]


def full_locator(r):
    return r["prompt"], r["layer"], r["group"], r["offset"]


def check_assets(pins,archives):
    for pin in pins:
        folder = archives / pin["id"]
        token_ids = np.load(folder / "token_ids.npy")
        assert hash_words(token_ids) == pin["token_ids_sha256_le_u32"]
        for primary in pin["queries"]:
            position = primary["position"]
            assert position == pin["prefill_length"] + primary["generated_token_offset"]
            assert token_ids[position] == primary["token_id"]
            assert hash_words(token_ids[:position+1]) == primary["prefix_sha256_le_u32_through_local_token"]
        for l in LAYERS:
            p = folder / f"layer_{l:02d}.npz"
            assert file_hash(p) == pin["layer_file_sha256"][p.name]
            with np.load(p) as data:
                assert data["query_positions"].tolist() == pin["query_positions"]
                assert data["q"].shape[1:] == (12,128)
                assert data["k"].shape[1:] == data["v"].shape[1:] == (2,128)
                assert {k:hash_words(data[k]) for k in ("k","v","q")} == pin["operand_sha256_le_u16"][str(l)]


def check_dispatch(archive, first, full, select, evidence, table, path):
    actual = load(path)
    hashes = {rel:file_hash(PACKET / rel) for rel in (OLD_JOINT,FULL,SELECTIVE)}
    hashes["repeated_seal_layer0_evidence"] = file_hash(path.parent / "evidence.json.gz")
    assert actual["input_sha256"] == hashes
    assert actual["layer0_writer_table"] == table
    assert "matched native development operands" in actual["scope"]
    assert "construction charged only for layer 0" in actual["scope"]
    primary_offsets = set(archive["primary_offsets"]) - {0}
    selected = {(pin["id"],o) for pin in archive["prompts"] for o in primary_offsets}
    expected_rows = {}
    for workload, rows in actual["rows"].items():
        assert len(rows) == 30
        for row in rows:
            assert row["prompt"].split("-")[0] == workload
            k = row["prompt"],row["offset"]
            assert k not in expected_rows
            expected_rows[k] = row
    assert selected == set(expected_rows)
    assert set(actual["policies"]) == set(first["traces"])
    max_errors = {"complete":0,"static":0,"shared":0}
    gates = {}
    for pin in archive["prompts"]:
        prompt = pin["id"]
        trace = first["traces"][prompt]
        replay = evidence["results"][f"archive:{prompt}"]
        assert replay["input_file_sha256"]["layer_00.npz"] == pin["layer_file_sha256"]["layer_00.npz"]
        n_prefill = pin["prefill_length"]
        assert replay["decode_calls"] == 64
        assert replay["prefill_rows"] == n_prefill
        old = {r["offset"]:r for r in trace["calls"] if r["offset"] in primary_offsets}
        assert old.keys() == primary_offsets
        rows = {r["position"]+1:r for r in replay["calls"]}
        chosen_table = replay["totals"][table]
        chosen_exact, chosen_cost = min(replay["exact_totals"].items(), key=lambda kv:kv[1]["lifetime_bytes"])
        writer_table = sum(chosen_table["total_writer"].values())
        writer_exact = (chosen_cost["prefill_writer_bytes"] + chosen_cost["append_writer_read_bytes"]
                        + chosen_cost["append_writer_written_bytes"])
        floor = 1024 * len(rows) + sum(min(row["exact_bytes"].values()) for row in rows.values())
        charged_table = writer_table + sum(row["dictionary"][table]["external_scan_bytes"]["bounded"] for row in rows.values())
        ratio = charged_table / floor
        admitted = charged_table < floor
        amortized = (writer_table if admitted else writer_exact) / len(rows)
        assert actual["policies"][prompt] == {
            "layer0_reader":"bounded_deduplication" if admitted else chosen_exact,
            "exact":chosen_exact,
            "bounded_lifetime_over_free_encoder_floor":ratio,
            "layer0_writer_amortized_bytes":amortized,
            "comparator_layer0_writer_amortized_bytes":writer_exact/len(rows),
        }
        gates[prompt] = ratio
        for offset in primary_offsets:
            position = pin["query_positions"][offset]
            assert position == n_prefill + offset == old[offset]["position"]
            n = position+1
            spill = rows[n]
            assert spill["dense_bytes"] == old[offset]["dense_bf16_bytes"] == n*1024
            coded = {}
            for l in LAYERS:
                values = [full[prompt,l,g,offset] for g in GROUPS]
                assert {r["group"] for r in values} == set(GROUPS)
                assert all(not r["retry"] for r in values)
                for source in values:
                    max_errors["complete"] = max(max_errors["complete"], source["observed"])
                    assert source["observed"] <= source["pressure"] <= .05
                coded[l] = sum(v["key_bytes"]+v["value_bytes"] for v in values)
            exact0 = spill["exact_bytes"][chosen_exact]
            layer0 = spill["dictionary"][table]["external_scan_bytes"]["bounded"] if admitted else exact0
            expected = dict(prompt=prompt,offset=offset,position=position,dense=3*n*1024,
                            full_coded_all=sum(coded.values()),
                            exact_baseline0_full_coded13_27=exact0+coded[13]+coded[27],
                            repeated_seal0_full_coded13_27=layer0+coded[13]+coded[27])
            for mode in MODES:
                middle = [select[mode,prompt,13,g,offset] for g in GROUPS]
                assert {r["group"] for r in middle} == set(GROUPS)
                assert all(r["position"] == position and r["n"] == n and not r["fallback"] for r in middle)
                for r in middle:
                    source = full[prompt,13,r["group"],offset]
                    assert r["full_coded"] == source["key_bytes"] + source["value_bytes"]
                    assert r["summary_pressure"] <= 0.05
                    max_errors[mode] = max(max_errors[mode],r["summary_pressure"])
                expected[mode] = layer0 + sum(r["total"] for r in middle) + coded[27]
                expected[f"{mode}_plus_layer0_amortized_writer"] = expected[mode] + amortized
            assert expected == expected_rows[prompt,offset]
    summaries = actual["summary"]
    for workload, rows in actual["rows"].items():
        for mode, outcome in summaries[workload].items():
            p95 = quantile([r[mode]/r["dense"] for r in rows])
            paired = quantile([(r[mode]-r["full_coded_all"])/r["dense"] for r in rows])
            wins = sum(r[mode] < r["full_coded_all"] for r in rows)
            assert outcome == dict(p95_fraction_dense=p95,paired_p95_delta_vs_full_coded_as_fraction_dense=paired,
                                   wins_vs_full_coded=wins)
    print(table, len(expected_rows), f"first PG19 floor ratio {gates['pg19-test-26239-16384']:.8f}",
          "static p95", [(w,s["static"]["p95_fraction_dense"],s["static_plus_layer0_amortized_writer"]["p95_fraction_dense"]) for w,s in summaries.items()],
          "source reported values", max_errors)


if __name__ == "__main__":
    inputs = cli()
    archive = load(GREEDY)
    first = load(PACKET / OLD_JOINT)
    select = load(PACKET / SELECTIVE)
    full = load(PACKET / FULL)
    manifests = {file_hash(GREEDY),first["manifest_sha256"],select["manifest_sha256"],full["sha256"]["manifest"]}
    assert len(manifests) == 1
    sources = [Path("artifacts/kv-cache-reuse/greedy-baselines.json.gz")]
    assert file_hash(sources[0]) == full["sha256"]["baseline"]
    check_assets(archive["prompts"],inputs.archives)
    full_db = {full_locator(r):r for r in full["rows"]}
    select_db = {(r["mode"],*full_locator(r)):r for r in select["rows"]}
    assert len(full_db) == len(full["rows"])
    assert len(select_db) == len(select["rows"])
    evidence = load(inputs.artifact / "evidence.json.gz")
    for table,path in (("large","dispatch.json"),("capped","dispatch-capped.json")):
        check_dispatch(archive,first,full_db,select_db,evidence,table,inputs.artifact/path)

