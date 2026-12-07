#!/usr/bin/env python3
"""Verify the K query-reuse receipt hashes, matched ledgers and rank summaries."""

import argparse
from collections import defaultdict
from fractions import Fraction
import gzip
import hashlib
import json
import math
from pathlib import Path


RECEIPTS = {
    "greedy-manifest.json": "a558711665e30e101d2cebd11467899133dbfe8a09ca62938c4d86124a1e727a",
    "temporal/greedy-temporal.json.gz": "1d08182c5ff21fb30f6ac427460bbe4ba0febb487dad0f2d694c6d42678f3b3e",
    "temporal/greedy-harvest.json.gz": "c18d2fe3f4719f6c94b52f06520131cba31d5a102e6ac8670071b1cb16077a6a",
    "temporal/greedy-paid-interval.json.gz": "d3aac2d68bf0edf6d5cf960f0efd1800b7cf4327216eed22651906911c526280",
    "layout/layout-screen.json.gz": "74a97a4fcabf19f60ef65fdd0cb4d3fe67d450130291527d5fb1a096b9e9cb01",
    "layout/small-prefix.json.gz": "a59fbec9c9d29f87b454e1ba3a8e7d8e3bf42a2f468380627d79529ae7e59a63",
    "layout/actual-caps.json.gz": "6b361ed301917fbb45fd0e1162ad7d0ab0d9b2b4ee04994f517a58e93e6da712",
    "layout/pivot-paid.json.gz": "6d0b0a83529185db884402055f8ccc2f192d5dd3b99285be060f91e1b8029b35",
    "cap-frontier.json.gz": "691fb582a7ff5f365ae29aa787adf99f8186beeee3e1f5218753366031256140",
    "live-16k.json.gz": "fbd4deea1d614bb899a0a8e328545c5141c0ee5cb4e0ff8fbf7b902e8f7a45b4",
    "live-ladder.json.gz": "d30093c3a63a1e83613872b534d20761fc992bed2aacbfcbb596ead1e52c21cd",
    "new-block-greedy.json.gz": "39bc9dcec2671f81e221a0662e9a16c8493601202c6322a17f3e4541ebed19fc",
    "ratio-greedy.json.gz": "5791989e38451bfe60aee2e70efe6da8a165906462039086804bea9685485ac8",
}

WORKLOADS = ("pg19", "ruler")
CHECK_HASHES = True


def read(root, name):
    path = root / name
    with path.open("rb") as source:
        actual = hashlib.file_digest(source, "sha256").hexdigest()
    if CHECK_HASHES:
        assert actual == RECEIPTS[name], (name, actual)
    reader = gzip.open if name.endswith(".gz") else open
    with reader(path, "rt", encoding="utf-8") as source:
        return json.load(source)


def rank(values, numerator):
    ordered = sorted(values)
    return ordered[(numerator * len(ordered) - 1) // 100]


def identity(row, time="position"):
    return (row["prompt"], row["layer"], row["group"], row[time])


def temporal(root, manifest):
    document = read(root, "temporal/greedy-temporal.json.gz")
    histories = read(root, "temporal/greedy-harvest.json.gz")["rows"]
    intervals = read(root, "temporal/greedy-paid-interval.json.gz")
    prompts = {p["id"]: p for p in manifest["prompts"]}
    offsets = manifest["primary_offsets"]
    expected = {(p["id"], layer, group, offset) for p in prompts.values()
                for layer in manifest["layers"] for group in range(2) for offset in offsets}
    groups = defaultdict(list)
    assert len(expected) == 396 and len(document["rows"]) == 1980
    for row in document["rows"]:
        source = prompts[row["prompt"]]["query_positions"]
        offset, width = row["offset"], row["width"]
        assert row["position"] == source[offset]
        assert row["pool"] == (source[offset] + 1 - 64) // 128 * 128
        assert bool(row["lag"]) == bool(offset)
        assert bool(row["periodic"]) == bool(offset)
        for lag, summary in row["lag"].items():
            old = offset - int(lag)
            assert 0 <= old < offset
            assert summary["eligible_regions"] == (source[old] + 1 - 64) // 128 * 128 // width
            name = f"{row['workload']}/{row['nominal_context']}/all/all/{row['order']}/{width}"
            groups[name, f"lag{lag}_scaled_blocks"].append(summary["scaled_blocks"]["mass_total_upper_log_factor"][1])
    assert {identity(r, "offset") for r in document["rows"]} == expected
    for (name, method), values in groups.items():
        assert rank(values, 95) == document["summary"][name][method]["mass_total_upper_log_factor"]["p95_group_p95"]
    assert len(histories) == 132
    for row in histories:
        sample, joint = (int.from_bytes(bytes.fromhex(row["exact_lines"][arm]), "little")
                         for arm in ("sample", "joint"))
        assert sample & joint == sample
        assert row["key_reads"]["joint"] - row["key_reads"]["sample"] == 128 * (joint.bit_count() - sample.bit_count())
    assert len(intervals["rows"]) == 528
    assert {identity(r, "offset") for r in intervals["rows"]} == {identity(r, "offset") for r in histories}
    for row in intervals["rows"]:
        index = offsets.index(row["offset"])
        assert row["prior"] == (offsets[index - 1] if index else -1)
        assert ("oracle_prior" in row) == bool(index)
    print("Temporal reuse | 396 calls, 132 paid histories, matching chronology and rank summaries")


def layouts(root):
    screen, small, actual, paid = (
        read(root, f"layout/{name}.json.gz") for name in ("layout-screen", "small-prefix", "actual-caps", "pivot-paid")
    )
    pairs = [{identity(row): row for row in document["rows"]} for document in (screen, small, actual, paid)]
    assert len(pairs[-1]) == 256 and all(a.keys() == pairs[-1].keys() for a in pairs)
    for key in pairs[-1]:
        sc, sm, ac, pi = (a[key] for a in pairs)
        assert pi["floor"] == sc["floor_bytes"] == sm["exact_value_bytes"] == ac["floor"]
        assert pi["floor"] == 256 * (sc["sample_rows"] + pi["n"] - pi["m"])
        assert pi["extrapolated_key_bytes"] == ac["layouts"]["8_oracle_free_exact_pivot"]["key_bytes"] + pi["extra_pivot_bytes"]
        for arm in ac["layouts"].values():
            fields = ("directory_bytes", "map_bytes", "book_bytes", "prefix_bytes", "raw_tiles_bytes",
                      "raw_tail_bytes", "refinement_bytes", "cap_bytes")
            assert arm["key_bytes"] == sum(arm[f] for f in fields)
            assert arm["excess"] == arm["key_bytes"] - pi["floor"]
            assert arm["signed_ceiling"] == pi["signed_key_bytes"] - arm["key_bytes"]
    for workload in WORKLOADS:
        rows = [r for r in paid["rows"] if r["workload"] == workload]
        excess = rank(((r["extrapolated_key_bytes"] - r["floor"]) / r["m"] for r in rows), 95)
        headroom = rank(((r["signed_key_bytes"] - r["extrapolated_key_bytes"]) / r["m"] for r in rows), 5)
        assert excess == paid["summary"][workload]["excess_per_pool"]["p95"]
        assert headroom == paid["summary"][workload]["signed_margin_per_pool"]["p05"]
        caps = [r for r in actual["rows"] if r["workload"] == workload]
        for name in caps[0]["layouts"]:
            cohort = rank((r["layouts"][name]["excess"] / r["m"] for r in caps), 95)
            assert cohort == actual["summary"][workload][name]["excess"]["p95"]
        print(f"Paid pivot | {workload} p95 excess {excess:.3f}, paired p05 headroom {headroom:.3f} B/pool row")
    return pairs[-1]


def frontier(root, paid):
    document = read(root, "cap-frontier.json.gz")
    assert {identity(r) for r in document["rows"]} == paid.keys()
    for row in document["rows"]:
        before = paid[identity(row)]
        outcome = row["outcomes"]["oracle_plus_0"]
        assert outcome["reader_bytes"] == before["extrapolated_key_bytes"]
        assert outcome["exact_pivot_tiles"] == before["pivot_tiles"]
        assert (row["pool"], row["baseline"], row["floor"]) == (before["m"], before["signed_key_bytes"], before["floor"])
    for workload in WORKLOADS:
        for method, saved in document["summary"][workload].items():
            rows = [r for r in document["rows"] if r["workload"] == workload and method in r["outcomes"]]
            margins = [(r["baseline"] - r["outcomes"][method]["reader_bytes"]) / r["pool"] for r in rows]
            assert saved["p05_budget"] == rank(margins, 5)
            assert saved["count_won"] == sum(margin > 0 for margin in margins)
        half = document["summary"][workload]["oracle_plus_0.5"]["p05_budget"]
        assert document["summary"][workload]["cone4"]["count_won"] == 0
        print(f"Cap frontier | {workload} +0.5-logit paired p05 headroom {half:.3f} B/pool row")


def clocks(root):
    for name, count in (("live-16k.json.gz", 4), ("live-ladder.json.gz", 12)):
        rows = read(root, name)["rows"]
        assert len(rows) == count
        for row in rows:
            arms = row["arms"].values()
            assert len({a["mark_sha"] for a in arms}) == len({tuple(a["levels"]) for a in arms}) == 1
            assert len({a["paid_exact_values"] for a in arms}) == 1
            for a in arms:
                assert a["key_aligned"] == 256 * (a["paid_exact_keys"] + row["n"] - row["pool"]) + 384 * a["headers"]
                assert a["completed_event_checks"] == sum(a["frozen_active_counts"]) + 6
        print(f"Lazy clocks | {name}, {count} matched finite transcripts")


def block(root, manifest):
    document = read(root, "new-block-greedy.json.gz")
    contexts = {r["id"]: r["nominal_context"] for r in manifest["prompts"]}
    assert len(document["rows"]) == 72
    for row in document["rows"]:
        for name, method in row["modes"].items():
            width = int(name.split("/")[1])
            assert method["rows"] == width * method["blocks"] + row["n"] - row["pool"]
    for workload in WORKLOADS:
        rows = [r for r in document["rows"] if r["workload"] == workload]
        for name, item in document["summary"][workload].items():
            assert item["exact_KV_share"]["p95"] == rank((r["modes"][name]["rows"] / r["n"] for r in rows), 95)
        for context in (16384, 24576, 32768):
            values = [r["modes"]["chronological/4/known_global_vmax"]["rows"] / r["n"]
                      for r in rows if contexts[r["prompt"]] == context]
            assert len(values) == 12
            print(f"Block sampling | {workload} {context} p95 raw K/V {rank(values, 95):.2%}")
    values = (1, -1)
    assert sum(values) == 0 and sum(v * v for v in values) / 2 == 1


def ratio(root):
    rows = read(root, "ratio-greedy.json.gz")["rows"]
    assert len(rows) == 1296
    for row in rows:
        n, m, width = row["n"], row["pool"], row["width"]
        assert m == (n - 64) // width * width
        for arm in row["methods"].values():
            assert arm["regions"] == m // width
            assert arm["raw"] == 512 * (arm["opened"] * width + n - m)
            assert arm["profile_bf16_ideal_floor"] == (6 * (8 + 2 * 128) + 260) * arm["regions"] + 1536
            assert arm["profile_float64_bytes"] == (6 * (8 + 8 * 128) + 260) * arm["regions"] + 1536
            assert arm["max_seen_error"] <= arm["max_pressure"] + 5e-12
            assert arm["max_pressure"] <= .05 + 5e-12
    for workload in WORKLOADS:
        calls = [r for r in rows if r["workload"] == workload and r["prior"] == "lag1"
                 and r["width"] == 32 and r["layout"] == "spatial"]
        oracle = [r["methods"]["oracle"]["raw_share"] for r in calls]
        billed = [(r["methods"]["oracle"]["raw"] + r["methods"]["oracle"]["profile_bf16_ideal_floor"])
                  / (512 * r["n"]) for r in calls]
        print(f"Ratio | {workload} spatial-32 oracle p95 raw {rank(oracle, 95):.2%}, with ideal profile {rank(billed, 95):.2%}")
    approximate = (Fraction(1, 2), Fraction(1, 2))
    ratios = (Fraction(2), Fraction(1, 2))
    a = sum(t * r for t, r in zip(approximate, ratios))
    b = sum(t / r for t, r in zip(approximate, ratios))
    exact = tuple(t * r / a for t, r in zip(approximate, ratios))
    values = tuple(1 - t / p for t, p in zip(approximate, exact))
    error = sum((p - t) * v for p, t, v in zip(exact, approximate, values))
    moment = sum(p * v * v for p, v in zip(exact, values))
    assert error**2 / moment == a * b - 1 == Fraction(9, 16)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path, help="Directory containing the archived receipts")
    parser.add_argument("--replay", action="store_true", help="Check regenerated contents and allow differing gzip envelopes")
    options = parser.parse_args()
    global CHECK_HASHES
    CHECK_HASHES = not options.replay
    root = options.evidence
    manifest = read(root, "greedy-manifest.json")
    temporal(root, manifest)
    frontier(root, layouts(root))
    clocks(root)
    block(root, manifest)
    ratio(root)


if __name__ == "__main__":
    main()
