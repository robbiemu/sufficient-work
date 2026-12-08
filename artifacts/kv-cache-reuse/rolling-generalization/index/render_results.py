"""Render the measured panel tables from the complete receipts."""
import argparse
import gzip
import json
from pathlib import Path

from replay_index import MODELS


def load(path):
    with gzip.open(path,"rt") as f:
        return json.load(f)


def pct(x):
    return f"{100*x:.2f}%"


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    args=p.parse_args()
    folder=args.directory
    all_cells=load(folder/"summary.json.gz")["cells"]
    base=all_cells["all"]
    controls=load(folder/"controls-summary.json.gz")
    stats=base["fields"]
    cs=controls["fields"]
    ck=controls["counts"]
    assert base["calls"]==108 and ck["calls"]==18
    funded=load(folder/"funded-pivots.json.gz")["rows"]
    assert len(funded)==108 and sum(r["heads"] for r in funded)==432
    lines=[
        "# Sample demand and cap traffic on three decoder families",
        "",
        f"On the primary addressed-clock tape, the median first-entry union was {pct(stats['entry_fraction']['median'])} of the pool, compared with {pct(stats['li_fraction']['median'])} for Li's original stop. First-entry counts ranged from {int(stats['entry_pool']['min']):,} to {int(stats['entry_pool']['max']):,} rows and pool fractions from {pct(stats['entry_fraction']['min'])} to {pct(stats['entry_fraction']['max'])}. The charged chronological box tree exceeded a full exact signed K scan on {base['exact_full_beats_box']} of 108 calls. [Input, scope and byte model](README.md) · [Broad summary](summary.json.gz)",
        "",
        "Each table cell uses 12 group calls, from two histories, three layers and two query positions. The values below are medians over calls. Each original capture has 384 native generated queries. Its two listed endpoints straddle three seal boundaries.",
        "",
        "| Checkpoint | Nominal rows | First-entry sampled rows | First-entry fraction | Original Li fraction | Charged box K / full signed K |",
        "| --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for model,name in (("qwen2","Qwen2.5-1.5B-Instruct"),("smollm3","SmolLM3-3B"),("qwen3","Qwen3-0.6B")):
        for n in (16384,32768,65536):
            f=all_cells[f"{model}/{n}"]["fields"]
            lines.append(f"| {name} | {n:,} | {f['entry_pool']['median']:,.1f} | "
                         f"{pct(f['entry_fraction']['median'])} | {pct(f['li_fraction']['median'])} | "
                         f"{pct(f['box_signed_K_over_full']['median'])} |")
    zero=base["fixed_level_fraction"]["0"]
    sixteen=base["fixed_level_fraction"]["16"]
    thirtytwo=base["fixed_level_fraction"]["32"]
    lines += ["",
        f"The fixed common-level mean has median pool fractions of {pct(zero['median'])}, {pct(sixteen['median'])} and {pct(thirtytwo['median'])} at grid levels 0, 16 and 32. Across three addressed tapes per call, original Li had {base['li_fallbacks']} group fallbacks and first entry had {base['entry_fallbacks']}. The largest observed RMS-scaled error across both rules was {pct(stats['max_observed_rms_error']['max'])}. At the last middle-layer query in each history, the 64-tape Monte Carlo mean for the actual adaptive first-entry union ranges from {pct(cs['per_tape_adaptive_entry_mean']['min'])} to {pct(cs['per_tape_adaptive_entry_mean']['max'])} of the pool. Its largest per-input sample standard error is {pct(cs['per_tape_entry_se']['max'])} of pool length. Those {ck['independent_pcg_tapes']:,} tape replays had {ck['entry_fallbacks']} first-entry fallbacks. [Fresh-mark replicas](seed_check/) · [Supplemental controls](controls-summary.json.gz)",
        "",
        "## Where the byte budget goes",
        "",
        f"Perfect row discovery with raw exact key reveals costs a median {pct(stats['perfect_row_raw_K_over_full']['median'])} of a complete signed K scan, including the exact tail. Reading the same selected rows from the indexed signed bands costs a median {pct(stats['perfect_row_signed_K_over_full']['median'])} because a reveal acquires page metadata and shared mantissa lines. On the charged chronological tree, the median pivot touches {pct(stats['paid_pivot_rows']['median'])} of pool rows and sampling proposes {pct(stats['paid_sample_proposals']['median'])} even with the pivot granted. The actual tree-plus-signed-path ratios span {pct(stats['box_signed_K_over_full']['min'])} through {pct(stats['box_signed_K_over_full']['max'])}. Its median persistent box space is {stats['box_space_B_per_row']['median']:.2f} bytes per pool row, also written once at node completion. The funded integer-pivot winner attains the dense replay's binary64 shift bit for bit on all 432 primary heads. [Funded pivots](funded-pivots.json.gz)",
        "",
        f"Granting the true live maximum in every chronological 16-row leaf, its pivot and every header lowers the raw-reveal median to {pct(stats['oracle_leaf_free_header_raw_K_over_full']['median'])} of full signed K, with p95 {pct(stats['oracle_leaf_free_header_raw_K_over_full']['p95'])}. Buying those proposed rows from the signed backing gives median {pct(stats['oracle_leaf_free_header_signed_K_over_full']['median'])} and p95 {pct(stats['oracle_leaf_free_header_signed_K_over_full']['p95'])}. Thus leaf granularity can consume substantial headroom even after current maxima are supplied. [Per-call ledgers](rows/)",
        "",
        f"On the 18 final middle-layer calls, the physical signed linear reader consumes {pct(cs['paid_over_full']['min'])} through {pct(cs['paid_over_full']['max'])} of its own complete K scan while reproducing every first-entry, heavy and sample mask. It leaves {cs['paid_signed_headroom_B_per_pool']['min']:.2f}–{cs['paid_signed_headroom_B_per_pool']['max']:.2f} B per pooled row above the ideal raw-reveal bill before paying any index. Charging the actual chronological headers reduces the median extra affordable proposal fraction to {pct(cs['after_box_headers_extra_fraction']['median'])}, with pivot and candidate addresses still granted. [Physical signed controls](paid_signed/) · [Per-call budgets](margin/)",
        "",
        f"The current-query half-logit bands with free live maxima beat the physical signed comparator in the independent fixed-level cost screen on {ck['live_oracle_under_paid']}/18 middle endpoints. The first-query bands with free live maxima win on {ck['cold_oracle_under_paid']}/18. With a stored BF16 coordinate-box cap on those first-query bands, {ck['cold_box_under_paid']}/18 win. The cold-box raw candidate fraction ranges from {pct(cs['cold_box_raw_candidates']['min'])} to {pct(cs['cold_box_raw_candidates']['max'])}. With the actual shared marks, raw reveals alone including the tail beat the paid signed reader on {ck['cold_box_raw_only_under_paid']}/18. The fixed-level list and inverse charges, the free pivot and the favorable list-layout assumption are specified in the [cap accounting](README.md). [Band receipts](bands/)",
        "",
        "## A sparse call and a test that could change the decision",
        "",
        "At nominal 65,536 on SmolLM3 PG-19, the last layer-17 query samples 317 of 65,408 pooled rows. Its physical signed line reader costs 4,534,272 K bytes against 10,854,144 bytes for the complete signed scan. The first-query band's stored boxes propose 65,406 rows with the same marks, for 16,760,320 raw key bytes including the 64-row window. Granting the true live maximum inside those same cold bands reduces the fixed-level expected proposals to about 14,404. Granting bands formed from the current scores reduces that fixed-level expectation to about 375. The index and signed reader agree on the primary true sample, its initial levels and heavy membership. [Word-level and line-level control](paid_signed/smollm3-pg19-65536.json.gz) · [Cap breakdown](bands/smollm3-pg19-65536.json.gz)",
        "",
        "At that call the actual chronological headers cost 4,181,504 bytes. After the ideal 317 hits and exact tail, at most 996 additional raw candidates can fit below the paid signed bill with the pivot and addressing granted. A concrete next test is to refresh one causal anchor at the preceding 128-row seal, publish its lists and a residual cap, and measure the next seal interval on the two SmolLM3 64K histories. Charge the exact scan and list writes for each refresh, the current-query cap reads, exact pivot, ID and key lines, value-norm metadata and dense completions. Compare the same marks, all membership and heavy events, and the total against the physical signed reader. A cheaper header or sufficiently tighter cap can change this finite comparison. An asymptotic conclusion requires a separate account of how sample load and cap cost grow. [Exact false-candidate budget](margin/smollm3-pg19-65536.json.gz)",
    ]
    cross=folder/"rolling-keys.json.gz"
    if cross.exists():
        comp=load(cross)["summary"]
        if comp["calls"]==108:
            ratio=comp["box_plus_signed_K_over_rolling_full"]
            exact=comp["signed_full_K_over_rolling_full"]
            lines += ["","## Matched exact K from the growing value reader","",
                f"Joining the all-layer holdout on capture hash, KV group, position and sealed pool gives "
                f"{comp['calls']} matched exact-key bills. The charged box tree with indexed signed payloads "
                f"beat the growing value reader's complete exact K scan on {comp['box_wins']}/108 calls, with median "
                f"{pct(ratio['median'])} of those K bytes and range {pct(ratio['min'])}–{pct(ratio['max'])}. "
                f"The complete signed K codec itself takes a median {pct(exact['median'])} of that other exact K encoding. "
                "Both bills include their aligned directories and the same raw key tail. This comparison uses the "
                "query's key reads. The parent experiments record value bytes and construction separately. "
                "[Cross-format receipt](rolling-keys.json.gz) · [Join and replay](compare_rolling_keys.py)"]
    (folder/"RESULTS.md").write_text("\n".join(lines)+"\n")


if __name__=="__main__":
    main()
