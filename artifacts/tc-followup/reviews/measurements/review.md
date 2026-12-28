# Independent replay of the selection measurements

**Reproduced on the stored numerical evidence.** This internal Codex review covers the [report](../../reports/measurements.md) at `acf82c0c`, its [script](../../reports/measurements.py) and [log](../../reports/measurements.txt) at base `8e0069e1566e73d77940a5c363b619a09b0ceaa7` plus the follow-up files. The [manifest](inputs.sha256) pins the full digests and eight source manifests. The revision clarifies the scope of the log, the Qwen draw changes and the separate bank accounting raised in review of `f992c66d`.

## What changes at 51

The [recount](recount.py) used the saved Qwen scores and direction matrices for the original finals. For all six subsequent banks it summed the stored binary64 group entries as exact dyadics. With positive squared norms, sorting by $d_i|d_i|/n_i$ uses query dot $d_i$ and row squared length $n_i$. The common query normalization cancels. Ties use increasing ID. I checked the 90% choice before sampling, counted discordant pairs on each population and its first 32 priority IDs, and checked both selected sets. For both cosines the threshold comparison used the sign of the dot and integer squares. The largest discrepancy with the stored cosine fields was below $4.5\times10^{-16}$. The closest distance to .8 exceeded .00016. This tests recorded numbers. Real-gradient error remains unbounded by this comparison.

All 63 uniform series in the log, 64 stratified series and four transfer choices matched. The [transcript](recount.txt) also gives the two complementary key-line controls outside the log. Neither released. At 51 the [planned comparison](../../plans/pilot51.md) changes ten proxy decisions, all Kendall-good. They reuse panels and draws.

| Bank and query | Additional releases relative to 48 on its own draw |
|---|---|
| Original Qwen final, readout | None |
| Later Qwen, first | Readout 02 and 15, attention 15, suffix 09 and 19 |
| Later Qwen, mean | Readout and attention 00, suffix 20 |
| Pythia primary and transfer | None for either query or any of the four proxies |
| Fresh 70M, first | Query choice on GSM8K |
| Fresh 160M, first | Suffix on MRPC |
| Fresh, mean | None on either checkpoint |

The 26 Qwen first-query readout and reference orders agree across acquisitions. Corresponding pilots share only 14–20 IDs. At 48 both released 19, with 02, 09 and 19 only in the original and 00, 10 and 22 only in the later sample. On 02 and 15 the original counts were 42 and 52, the later counts 49 and 51. Three later Qwen depth choices went straight to full, two first and one mean. All cost 64 candidates each.

GSM8K at 70M illustrates the limit. One block retained .933447 of query energy. The sample had 51 discordances and the full ranking had 201, giving $\tau=1-201/1008$. Despite 14 hits and raw cosine .915893, centering gave **.765907**. At 48 both timed calls completed full scoring. The 51 comparison has no clock. Separately, on 70M `common0-average` both exact gates selected 28 in place of 42. Both omitted outsiders 12 and 42. Only 42 could expose a crossing, giving pass probability $2/48$ on that fixed input.

## Costs and scope

The [paired check](costs.py) reconstructed all nine timing rows from individual receipts, including full keys shared with the direct scorer, gates, returned orders, refusals and charges. [Totals](costs.txt) agree with the report. The four cited timing replays passed again. Within each comparison the same checkpoint, inputs, query and full scoring task are paired. Pythia pays a stand-in shuffle on gated calls. Qwen includes encoding and uses pregenerated draws. Both charge scoring through sorted completion. Rotations reuse requests and priorities. Different suites use different panels. Receipts leave resumption order uncertain.

The 160M transfer policy's two `program0` calls contribute 7.886 of 8.165 seconds saved. The separate Qwen bank trace combines 4,910.050 audit seconds with 612.254 final readout seconds. Direct scoring and encoding total 3,179.048. The 1.737 ratio includes extra audit and journal work. The [worker ledger](../../worker/README.md) includes interrupted attempts and overlaps resident costs. I used no weights, raw examples, new timing runs or remote access. Capture chronology and draw randomness remain assumptions.

The [48 and three-choice](../risk/review.md) and [51](../risk51/review.md) bounds apply to fixed rankings, uniform sampling independent of those rankings and scores preserving the sampled restrictions. The three-choice rule compares three fixed proxies with one fixed reference. These are per-request false-assurance bounds. Conditional error among releases and joint risk for trying several rules need separate analysis. The later threshold is retrospective. The evidence leaves [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) open because individual cutoff decisions and deterministic savings require further certificates.

## Reproduction

Run from the repository root with Python 3.11.15 and its standard library. The final commands repeat the cited timing checks and ledger verification.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
o=artifacts/tc-overnight
r="$x/reviews/measurements"
shasum -a 256 -c "$r/inputs.sha256"
for manifest in $(awk '$2 ~ /\.sha256$/ {print $2}' "$r/inputs.sha256")
do
    shasum -a 256 -c "$manifest"
done
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/reports/measurements.py" | cmp - "$x/reports/measurements.txt"
python3.11 -B "$r/recount.py" | cmp - "$r/recount.txt"
python3.11 -B "$r/costs.py" | cmp - "$r/costs.txt"
python3.11 -B "$x/reviews/clock-primary/replay.py"
for p in "$o/reviews/timing" "$x/reviews/transfer" "$x/reviews/fresh"
do
    python3.11 -B "$p/check.py" | cmp - "$p/check.txt"
done
python3.11 -B "$x/worker/ledger.py"
~~~
