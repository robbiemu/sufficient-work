#!/usr/bin/env python3
"""Plot the matched 44% frontier and the separate near-32K key-mass diagnostic."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("composition", type=Path)
    parser.add_argument("mass_oracle", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    matched = json.loads(args.composition.read_text())["panels"]["logical"]["old_union_44_remaining"]
    oracle = json.loads(args.mass_oracle.read_text())["panels"]
    references = (
        ("guarded 66/79 + grouped keys", "Guarded 66/79 rows"),
        ("calibrated tagged 79 + grouped keys", "Tagged 79-byte rows"),
        ("capped 64 + split tags", "64 resident key records + tags"),
        ("page bound + all values", "Page bound + all encoded values"),
        ("joint interleaved page upgrades", "Interleaved key and value upgrades"),
    )
    total = matched["panel_size"]
    bars = []
    for source, label in references:
        item = matched["policies"][source]
        if item["tested"] != total:
            raise ValueError(f"{source} did not test the entire matched panel")
        bars.append((label, item["hits"]))
    bars.append(("Retrospective union", matched["covered_by_any_tested_policy"]))

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.labelcolor": "#222d3b",
                         "xtick.color": "#465367", "ytick.color": "#222d3b", "text.color": "#222d3b"})
    fig, (hits, mass) = plt.subplots(1, 2, figsize=(12, 4.35), gridspec_kw={"width_ratios": [1.19, 1]})
    fig.subplots_adjust(left=.25, right=.98, top=.76, bottom=.16, wspace=.25)
    fig.text(.02, .94, "Two limits on certified KV-cache reads", fontsize=17, fontweight="bold")
    fig.text(.02, .866, "Qwen2.5-1.5B  ·  six query heads per KV group  ·  normalized output tolerance 0.05", fontsize=10)

    hits.set_title("Prior 16K misses recovered at 44% of dense bytes", loc="left", fontsize=11, pad=10)
    for y, (label, value) in enumerate(bars):
        color = "#00768a" if y < len(bars)-1 else "#61728a"
        hits.barh(y, value, color=color, height=.62, zorder=2)
        hits.text(value + 1.5, y, f"{value}/{total}", va="center", fontsize=9)
    hits.set_yticks(range(len(bars)), [b[0] for b in bars])
    hits.invert_yaxis()
    hits.set_xlim(0, total+9)
    hits.set_xticks([0, 25, 50, 75, 100])
    hits.set_xlabel("Groups meeting the logical read cap")

    mass.set_title("Near-32K  ·  p95 historical key records retained", loc="left", fontsize=11, pad=10)
    for i, workload in enumerate(("pg19", "ruler")):
        data = oracle[f"32768/{workload}"]
        mass_floor = 100*data["mass"]["128"]["p95_floor"]
        output = 100*data["p95_output_diagnostic"]
        mass.hlines(i, output, mass_floor, color="#c3cbd5", linewidth=3, zorder=1)
        mass.scatter(output, i, c="#00768a", s=60, zorder=2, label="Output-error oracle" if i == 0 else None)
        mass.scatter(mass_floor, i, c="#9b4d20", marker="D", s=53, zorder=2,
                     label="97.5% mass lower bound" if i == 0 else None)
        mass.text(output, i-.18, f"{output:.1f}%", ha="center", va="bottom", fontsize=9)
        mass.text(mass_floor, i-.18, f"{mass_floor:.1f}%", ha="center", va="bottom", fontsize=9)
    mass.set_yticks([0, 1], ["PG-19", "RULER"])
    mass.set_ylim(1.6, -.5)
    mass.set_xlim(0, 100)
    mass.set_xticks([0, 25, 50, 75, 100], ["0%", "25%", "50%", "75%", "100%"])
    mass.set_xlabel("Fraction of 128-row records by historical key count")
    mass.legend(loc="lower center", frameon=False, fontsize=8)

    for axis in (hits, mass):
        for key in ("top", "left", "right"):
            axis.spines[key].set_visible(False)
        axis.spines["bottom"].set_color("#aeb9c8")
        axis.grid(axis="x", color="#e2e7ed", alpha=.75)
        axis.tick_params(length=0, pad=4)
    fig.savefig(args.output, dpi=170, facecolor="white", metadata={"Software": "Matplotlib"})


if __name__ == "__main__":
    main()
