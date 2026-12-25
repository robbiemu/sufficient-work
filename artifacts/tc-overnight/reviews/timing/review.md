# Independent review of the single-query timing comparison

**Reproduced from the saved receipts.** On the first eight audit subjects, the uniform 32-candidate Kendall pilot passed five. Across two complete rotations it took **792.124 s** against **978.364 s** for direct full scoring. This saved 186.240 s or 19.04% of resident request time. Uniform was faster in 14 of 16 pairs. Both rotations reused the same tasks and draws, giving eight distinct diagnostic trials.

I checked [the report](../../reports/timing.json) at SHA-256 `71dcf8db63d95a74d3588e2ec3cd35e54bb3bf0280ba322be0c0d4e355af2796`. The supplied [replay](../../t/timing.py) produced identical bytes. My [independent checker](check.py) imports no study code. It reconstructed all 96 rows, the cost breakdowns and both sets of paired comparisons from [the receipts](../../t/timings/), allowing roundoff for sums and ratios. See [the output](check.txt) and [128 input digests](inputs.sha256).

## What was compared

The [primary plan](../../plans/training.md), [secondary rules](../../plans/selection-supplement.md), [schedule](../../plans/execution.md), [draws](../../plans/draws.json), driver and eight reference panels match the [earlier driver review](../standalone/review.md) pins. All eight panel digests match the [audit seal](../../t/authorization.json). The separate bank decision is outside this comparison. Each method used the same subject's first dev query, 64 candidates and 64-token cap. The gates used the saved draws. The [driver](../../t/night_deploy.py) rotates the six methods left by audit index and reverses the order for the second rotation. Reported slots follow that rule. The receipts carry no independent execution timestamps.

Metadata agree on the Qwen2.5-0.5B checkpoint, prompt file, label IDs, scorer, guard, single CPU thread and software versions. For a fresh decision the driver reads the canonical panel and checks the encoded input digest after timing. On restart it validates prior receipts and skips completed requests. The direct full route runs the [same scorer](../../t/night_score.py) on one query and 16 batches of four candidates, reusing the query factors. It has no direction tape or folded readout audit. All methods sort by decreasing numerical cosine with smaller candidate index first on ties.

I recomputed each reference cosine from its dot and squared norms. Each logged singleton norm matched its reference. All 4,544 full and 4,312 head scores returned across the six methods matched the reference binary64 values exactly. The two restricted orders, evidence, release method and final ranking agreed on every attempt. That agreement refers to each method's corresponding reference. Head and full rankings differ on all eight tasks.

## Decisions and costs

I recomputed the four gates from the allowed scores and checked the logged candidate sequence including each partial batch. The stratified gates score all heads, then query 10 provisional insiders and 22 outsiders in saved priority order. Recall allows one crossing. Weighted Kendall permits at most 26,000 with weights 646, 905 and 764 on inside, outside and cross discordances. The 16-pair gate requires agreement on every draw, keeping multiplicities and scoring distinct IDs once. Uniform compares the 496 pairs within the first 32 priorities and allows 48 discordances.

Both pre-ranking gates get the query and pilot readout scores from full factors. On acceptance they complete only the missing heads. Every refusal keeps the full probes and scores the remaining full candidates. The table counts physical slots including singleton queries and padding. Folded scores use no additional model slots. Each row covers 16 requests.

| Method | Head returns | Full slots | Head slots | Elapsed s | Faster than full |
| --- | ---: | ---: | ---: | ---: | ---: |
| Direct full | 0 | 1,040 | 0 | 978.364 | — |
| Direct head | 16 | 0 | 1,040 | 366.848 | 16 |
| Stratified recall | 8 | 784 | 1,040 | 1,104.886 | 8 |
| Stratified Kendall | 0 | 1,040 | 1,040 | 1,345.074 | 0 |
| 16 pairs | 0 | 1,080 | 0 | 1,017.694 | 3 |
| Uniform 32 | 10 | 720 | 320 | 792.124 | 14 |

Uniform used 16 full queries, 512 full probes, 192 full fallback candidates and 320 head completions. All ten approved requests were faster, totaling 427.331 s versus 611.155 s. The six fallbacks took 364.793 s versus 367.209 s, with four wins despite no full evaluations saved. Timing variation can affect those wins. Over the two rotations combined, uniform was faster for six of eight subjects. Direct head was faster on every request and supplies no individual diagnostic.

The [ledger](../../plans/ledger.md) reports guard exits. Setup metadata differ between full and uniform on audit 00 and 05 in rotation zero. Keeping only pairs with the same setup gives 707.169 s versus 858.421 s and 12 wins in 14 pairs. This is a sensitivity check. All pairs remain in the headline totals.

## Where the clock starts and stops

The forced resource check precedes the request clock. The clock includes encoding, within-request guard polls, selecting IDs from saved draws, all query and candidate work, folded readout computation, gate checks, completion and sorting. For uniform, pilot and fallback batch walls alone account for 478.505 s and 179.798 s. The 0.189 s auxiliary interval includes folded work. ID selection and gate checks took 0.000059 s and 0.001897 s. These are components of the elapsed time. Generating the random draws was an offline step with no separate timer here.

I checked the nested timers against 128 query walls, 1,994 candidate batch walls and all decision clocks. All six methods together took 5,604.990 s. Nine represented setups add 35.365 s, including 29.154 s of model loading. Post-decision comparison adds 0.0264 s. The resulting 5,640.382 s subtotal excludes process startup, forced preflights outside these clocks, parts of validation such as reference I/O and digest checks, receipt writing and unfinished work. The maximum recorded peak was 4,136,940 KiB.

The ledger describes two interrupted timing jobs retaining receipts and another stop without a completed request. It reports under 2,800 s of selection allowance left when the optional third rotation was skipped. Each completed rotation already exceeded 2,802 s in request clocks alone. The evolving ledger is outside the input manifest. I could not verify the total worker budget or interruptions independently without the job logs. I used no model, raw prompts or remote machine. The files establish internal agreement, leaving capture chronology, environmental conditions and randomization assumptions to the acquisition record.

## What the result establishes

Every head order had at most 379 discordances out of 2,016, below the Kendall limit of 504. All top sets had at least 13 hits. No assurance was wrong on its target. There were no bad panels here to test detection, and error among approvals is undefined for the two gates that never passed. The [panel review](../final-panels/review.md) addresses the separate probability bounds, which assume the prescribed draws and fixed population orders. The timing data support a conditional ranking diagnostic for this workload. They give no estimate for training outcomes or new tasks.

[Audit 00](../../t/panels/audit-00.json) illustrates the limit. The [pilot](../../t/timings/timing-0-00-uniform.json) saw 44 discordances and approved. The population had 207, comfortably meeting the target. An illustrative full cosine cutoff of 0.36 picks exactly the full top 16 here. Unprobed ID 9 scored 0.44831 and ranked 18th by head. Unprobed ID 14 scored 0.33714 and ranked 16th by head. The released top set thus made errors in both directions at this cutoff. [Project T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) requires individual cutoff certificates, exact evaluation for ambiguous cases and a savings characterization. This comparison leaves that criterion open.

## Reproduction

This independent Codex review used CPython 3.11.15 and the standard library. Run from the project root with assertions enabled.

```sh
set -e -o pipefail
a=artifacts/tc-overnight
r="$a/reviews/timing"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$r/check.py" | cmp "$r/check.txt" -
python3.11 -B "$a/t/timing.py" | cmp "$a/reports/timing.json" -
```
