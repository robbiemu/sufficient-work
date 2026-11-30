#!/usr/bin/env python3
"""Join the four 16K coverage policies and regenerate their combined figure."""

import argparse
from bisect import bisect_left, bisect_right
import csv
import gzip
from hashlib import sha256
import io
import json
from math import inf
from pathlib import Path
from statistics import mean
from xml.sax.saxutils import escape


IDENTITY = ("cohort", "workload", "prompt", "layer", "position", "group")
POLICIES = {
    "k3": "K3 · Index regions",
    "k1b": "K1b · Joint summaries",
    "k4a": "K4a · Selective key precision",
    "combined": "Exact K4a reconstruction + K1b",
}
UNION = "Union of the four policies"
BANDS = ("≤50%", "50–80%", ">80%")
FIELDS = (IDENTITY + ("dense_bytes", "retention_floor")
          + tuple(f"{name}_{field}" for name in POLICIES for field in ("backing_bytes", "certified"))
          + ("joint_temporary_bytes", "rank_refinement_batches", "rank_values_per_scan_bytes"))


def group_rows(path, cohort=None):
    opener = gzip.open if path.suffix == ".gz" else open
    output = {}
    with opener(path, "rt") as source:
        for line in source:
            row = json.loads(line)
            row.setdefault("cohort", cohort)
            if row["cohort"] == "fresh":
                row["cohort"] = "follow-up"
            if cohort is not None and row["cohort"] != cohort:
                raise ValueError(f"unexpected cohort in {path}")
            row.setdefault("position", row.get("history"))
            key = tuple(row[field] for field in IDENTITY)
            if key in output or row["position"] != row.get("history", row["position"]):
                raise ValueError(f"inconsistent query identity in {path}: {key}")
            output[key] = row
    return output


def certified(observed, upper, limit=.05):
    return (upper is not None and observed is not None and
            0. <= upper <= limit and 0. <= observed <= upper + 1e-12)


def join(args):
    directory = args.artifacts
    regions = group_rows(directory / "kv_decoder_region_groups_16k.jsonl.gz")
    region_meta = json.loads((directory / "kv_decoder_region_index_16k.json").read_text())
    floors = group_rows(directory / "kv_decoder_uncertainty_groups_16k.jsonl.gz")
    rank = (group_rows(directory / "kv_decoder_channel_rank_suffix_groups_16k.jsonl.gz", "original")
            | group_rows(directory / "kv_decoder_channel_rank_suffix_groups_16k_follow_up.jsonl.gz", "follow-up"))
    joint = group_rows(args.joint_original, "original") | group_rows(args.joint_follow_up, "follow-up")
    if len(regions) != 7168 or any(other.keys() != regions.keys() for other in (floors, rank, joint)):
        raise ValueError("expected four ledgers for the same 7,168 query groups")

    with args.ledger.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as packed:
        with io.TextIOWrapper(packed, encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(FIELDS)
            for key in sorted(regions):
                historical = regions[key]["history"]
                raw_keys = 256 * historical
                dense_bytes = 2 * raw_keys
                region = dict(zip(region_meta["per_group_fields"], regions[key]["methods"]["radial/radial97"], strict=True))
                mixed = joint[key]["methods"]["classes16_32_int8_score1_half_headers"]
                bins = rank[key]["methods"]["8"]
                if joint[key]["dense_bytes"] != dense_bytes or mixed["key_bytes"] != raw_keys:
                    raise ValueError(f"inconsistent dense traffic for {key}")
                region_bytes = sum(region[field] for field in ("raw_key_bytes", "header_bytes", "library_bytes",
                                                               "profile_bytes", "offset_bytes", "value_bytes",
                                                               "value_norm_bytes"))
                region_pass = (certified(region["actual_output_error"], region["certified_output_error"])
                               and certified(region["actual_missing"], region["certified_missing"], .025))
                mixed_pass = certified(mixed["observed_error"], mixed["certified_upper"])
                bin_pass = bins["verified"] and certified(bins["error"], bins["certified_upper"])
                # Full lossless reconstruction leaves the mixed policy's scores
                # intact. If it retries, its ledger charges two extra K scans.
                scans = 3 if mixed["dense_retry_bytes"] else 1
                combined_bytes = mixed["backing_bytes"] + scans * (bins["stored_key_bytes"] - raw_keys)
                writer.writerow((*key, dense_bytes, floors[key]["mass"]["128"]["lower_share"],
                                 region_bytes, int(region_pass), mixed["backing_bytes"], int(mixed_pass),
                                 bins["logical_kv_bytes"], int(bin_pass), combined_bytes, int(mixed_pass),
                                 mixed["temporary_traffic"], bins["refinement_batches"], bins["value_bytes"]))


def ledger_bands(path):
    bands = [[], [], []]
    seen = set()
    with gzip.open(path, "rt", newline="") as stream:
        reader = csv.DictReader(stream)
        if tuple(reader.fieldnames or ()) != FIELDS:
            raise ValueError("unexpected coverage ledger columns")
        for row in reader:
            key = tuple(row[field] for field in IDENTITY)
            floor = float(row["retention_floor"])
            counts = {field: int(row[field]) for field in FIELDS[len(IDENTITY):] if field != "retention_floor"}
            if (key in seen or not 0. <= floor <= 1. or counts["dense_bytes"] != 512 * int(row["position"])
                    or counts["dense_bytes"] <= 0 or min(counts.values()) < 0
                    or any(counts[f"{name}_certified"] not in (0, 1) for name in POLICIES)):
                raise ValueError(f"invalid coverage ledger row {key}")
            seen.add(key)
            bands[bisect_left((.5, .8), floor)].append(counts)
    if len(seen) != 7168 or not all(bands):
        raise ValueError("expected 7,168 groups across all three retention bands")
    return bands


def fractions(rows, *, joint_scratch=False, rank_value_rereads=False):
    values = {name: [] for name in (*POLICIES, "union")}
    for row in rows:
        costs = {name: row[f"{name}_backing_bytes"] if row[f"{name}_certified"] else inf for name in POLICIES}
        if joint_scratch:
            costs["k1b"] += row["joint_temporary_bytes"]
            costs["combined"] += row["joint_temporary_bytes"]
        if rank_value_rereads:
            costs["k4a"] += row["rank_refinement_batches"] * row["rank_values_per_scan_bytes"]
        costs["union"] = min(costs.values())
        for name, cost in costs.items():
            values[name].append(cost / row["dense_bytes"])
    return values


def areas(shares):
    return {name: mean(max(0., 1. - cost) for cost in values) for name, values in shares.items()}


def coverage_data(bands, **assumptions):
    curves = [fractions(band, **assumptions) for band in bands]
    band_areas = [areas(curve) for curve in curves]
    overall = areas(fractions([row for band in bands for row in band], **assumptions))
    return curves, band_areas, overall


def coverage_svg(bands, backing, charged, ledger_sha):
    counts = [len(band) for band in bands]
    count = sum(counts)
    metadata = escape(json.dumps({"ledger_sha256": ledger_sha, "groups": counts, "band_area": backing[1],
                                  "overall_area": backing[2], "accounting": "logical backing-cache reads",
                                  "transfer_band_area": charged[1], "transfer_overall_area": charged[2],
                                  "transfer_accounting": "joint-summary scratch and K4a packed-value rereads"},
                                 sort_keys=True))
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1120 712" width="1120" height="712"'
        ' role="img" aria-labelledby="title description">',
        '<title id="title">KV research coverage under two byte conventions</title>',
        '<desc id="description">The same four policies under backing-cache reads and with modeled scratch'
        ' transfers and value rereads. The table gives the coverage change for each policy.</desc>',
        f'<metadata>{metadata}</metadata>',
        '<rect width="1120" height="712" fill="white"/>',
        '<g font-family="system-ui, -apple-system, Segoe UI, sans-serif" fill="#182434">',
    ]

    def label(x, y, size, value, *, anchor="start", color="#182434"):
        parts.append(f'<text x="{x:.2f}" y="{y}" font-size="{size}" text-anchor="{anchor}"'
                     f' fill="{color}">{escape(value)}</text>')

    def plot(origin, title, panel):
        curves, band_areas, overall = panel
        top, bottom, width = 196., 407., 450.
        left = origin
        boundaries = []
        label(origin, 144, 22, title)
        for name, rows, data, area in zip(BANDS, counts, curves, band_areas, strict=True):
            span = width * rows / count
            mid = left + span / 2
            label(mid, 181, 17, name, anchor="middle")
            parts.append(f'<rect x="{left:.2f}" y="{top}" width="{span:.2f}" height="{bottom-top}" fill="#eaf0f5"/>')
            for policy, color in (("union", "#79bca7"), ("k3", "#28529b")):
                sorted_fractions = sorted(data[policy])
                points = [f"{left:.2f},{top:.2f}"]
                for budget in range(100, -1, -1):
                    x = left + span * bisect_right(sorted_fractions, budget / 100) / rows
                    y = bottom - (bottom - top) * budget / 100
                    points.append(f"{x:.2f},{y:.2f}")
                points.append(f"{left:.2f},{bottom:.2f}")
                parts.append(f'<polygon points="{" ".join(points)}" fill="{color}"/>')
            label(mid, 434, 16, f'{area["union"]:.1%}', anchor="middle")
            left += span
            boundaries.append(left)
        for budget in (100, 75, 50, 25, 0):
            y = int(bottom - (bottom - top) * budget / 100)
            label(origin - 10, y + 5, 14, f"{budget}%", anchor="end", color="#40526a")
            if 0 < budget < 100:
                parts.append(f'<path d="M{origin} {y}H{origin+width}" stroke="#203247" stroke-opacity=".45"/>')
        for boundary in boundaries[:-1]:
            parts.append(f'<path d="M{boundary:.2f} {top}V{bottom}" stroke="white" stroke-width="3"/>')
        label(origin, 462, 22, f'{overall["union"]:.1%} coverage with any policy')

    label(38, 46, 31, "KV research coverage under two byte conventions")
    label(38, 78, 18, f"16K Qwen2.5 · {count:,} six-head groups · PG-19 and RULER · 5% error cap", color="#40526a")
    label(88, 110, 17, "Allowed read budget as a share of dense BF16 K/V")
    plot(88, "Backing-cache reads", backing)
    plot(622, "With modeled scratch and value rereads", charged)
    for x, color, value in ((88, "#28529b", "K3 coverage"), (236, "#79bca7", "Additional policy coverage"),
                            (493, "#eaf0f5", "Uncovered in replay")):
        parts.append(f'<rect x="{x}" y="472" width="16" height="16" fill="{color}"/>')
        label(x + 23, 488, 15, value, color="#40526a")
    columns = ((88, "Policy"), (602, "Backing reads"), (826, "With transfers"), (1009, "Change"))
    for x, title in columns:
        label(x, 523, 16, title, anchor="start" if x == 88 else "middle", color="#40526a")
    parts.append('<path d="M88 532H1072" stroke="#c5d2de"/>')
    for i, (name, title) in enumerate(POLICIES.items()):
        y = 554 + 25 * i
        before, after = backing[2][name], charged[2][name]
        delta = f"{100 * (after - before):+.1f} pp" if before != after else "0.0 pp"
        label(88, y, 16, title)
        label(602, y, 16, f"{before:.1%}", anchor="middle")
        label(826, y, 16, f"{after:.1%}", anchor="middle")
        label(1009, y, 16, delta.replace("-", "−"), anchor="middle")
    label(88, 669, 15, "Columns group queries by the exact-mass retention floor in chronological 128-token records.",
          color="#40526a")
    label(88, 692, 15, "The right panel adds joint-summary scratch transfers and K4a packed-value rereads.",
          color="#40526a")
    return "\n".join(parts + ["</g>", "</svg>"]) + "\n"


def render(args):
    bands = ledger_bands(args.ledger)
    backing = coverage_data(bands)
    charged = coverage_data(bands, joint_scratch=True, rank_value_rereads=True)
    _, band_areas, overall = backing
    digest = sha256(args.ledger.read_bytes()).hexdigest()
    args.figure.write_text(coverage_svg(bands, backing, charged, digest), encoding="utf-8")

    print("| Policy | ≤50% | 50–80% | >80% | Overall coverage |")
    print("| --- | ---: | ---: | ---: | ---: |")
    for name, label in (*POLICIES.items(), ("union", UNION)):
        cells = " | ".join(f"{area[name]:.1%}" for area in (*band_areas, overall))
        print(f"| {label} | {cells} |")
    print("\n| Temporary-traffic assumptions | K3 | K1b | K4a | Combined | Union |")
    print("| --- | ---: | ---: | ---: | ---: | ---: |")
    rows = [row for band in bands for row in band]
    for name, summary in (
        ("Backing-cache reads", overall),
        ("Add joint-summary temporary transfers", areas(fractions(rows, joint_scratch=True))),
        ("Also reread packed values after each K4a refinement batch",
         charged[2]),
    ):
        cells = " | ".join(f"{summary[policy]:.3%}" for policy in (*POLICIES, "union"))
        print(f"| {name} | {cells} |")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(required=True)
    build = commands.add_parser("join")
    build.add_argument("joint_original", type=Path, help="original compact 32-row mixed-moment JSONL replay")
    build.add_argument("joint_follow_up", type=Path, help="follow-up compact 32-row mixed-moment JSONL replay")
    build.add_argument("ledger", type=Path)
    build.add_argument("--artifacts", type=Path, default=Path("artifacts"))
    build.set_defaults(function=join)
    export = commands.add_parser("render")
    export.add_argument("ledger", type=Path)
    export.add_argument("figure", type=Path)
    export.set_defaults(function=render)
    args = parser.parse_args()
    args.function(args)


if __name__ == "__main__":
    main()
