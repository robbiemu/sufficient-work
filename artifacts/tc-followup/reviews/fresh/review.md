# Query-selected depth on four new panels

This internal AI review reproduced the [70M](../../selection/results/fresh-70.json) and [160M](../../selection/results/fresh-160.json) summaries byte for byte. A [separate scalar replay](check.py) supports the reported resident time reductions and **seven Kendall releases on eight first-query requests**. All eight chosen proxies already met the population Kendall target. This test contains no bad chosen ranking on which to measure rejection. [Plan](../../plans/fresh.md) · [Policy](../../plans/query-policy.md) · [Pinned evidence](inputs.sha256)

## Paired resident clocks

Each checkpoint used the same BoolQ, GSM8K, SQuAD and MRPC panels twice. Each rotation reused the first query and saved permutation. Savings equal one minus the ratio of summed policy seconds to summed direct seconds. Full rows count candidate evaluations across both rotations. Each route also paid for eight full queries. [All pairs](check.txt)

| Model | Direct seconds | Policy seconds | Saved | By rotation | Faster calls | Policy full rows / direct |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 70M | 53.905106 | 48.538125 | 9.96% | 10.70%, 9.20% | 8/8 | 320/512 |
| 160M | 166.387222 | 145.642093 | 12.47% | 12.35%, 12.59% | 8/8 | 256/512 |

The [runner](../../selection/fresh.py#L69-L116) uses the same resident checkpoint, padded token rows, mean response loss, [full extraction](../../selection/transfer_clock.py#L30-L90), FP64 contractions and ID tie rule. Direct scores all 64 in order. The policy pays for a [stand-in shuffle](../../selection/timed.py#L109-L116), chooses the shallowest suffix reaching 90% of full query energy, then uses the archived draw. Setup includes the shuffle. Each of 32 full probes supplies both keys. Approval at 48 or fewer sample inversions leaves 32 full forward passes with shortened reverse passes. Refusal completes 32 full rows. Both timers include sorting and row polling.

Loading, input verification, warmup, forced pre-call polls, receipt writing and constructing updates lie outside the clocks. The planned first method alternates by panel and reverses on repetition. The resumable receipts lack timestamps to establish execution chronology. Separate Gram acquisition took 55.726 and 208.339 seconds, including factor writes and reads. The additional BoolQ audit took 1.889 and 7.301 seconds. These components leave cold and interrupted costs unmeasured here.

## Decisions and limits

The replay assembled cosine keys from the packed group Grams, counted discordant pairs directly and used full candidate inner products with weights 3 inside and −1 outside each top 16 for centered updates. It checked all 80 method outcomes across both query definitions. All 2,560 timed keys agreed in order with replay. Maximum absolute error was below $2\times10^{-15}$. All shared full keys matched exactly across methods, and repetitions preserved keys, samples, decisions and orders. The stored direct-gradient comparison covers eight BoolQ rows per checkpoint. Its maximum full-Gram error scaled by the two row norms was below $1.30\times10^{-8}$.

* **First queries.** Chosen depths were 3, 1, 3, 2 at 70M and 6, 5, 7, 9 at 160M. The pilot released 3/4 and 4/4 respectively. Each release had at most 92 of 2,016 discordances against the limit of 504 for Kendall $\tau\ge0.5$. All seven shared at least 15 winners with full and cleared 0.8 centered cosine. Two changed the top set. The readout alone met Kendall on 1/4 and 2/4 respectively and its separate pilot released none.
* **The 70M GSM8K refusal** had 51 of 496 sampled discordances but only 201 overall. Despite 14 common winners, centering reduced update cosine from 0.915893 to 0.765907. Both timed calls returned the direct order. Their 0.10% and 0.11% measured savings coincided with zero full rows saved.
* **Four-query means** yielded 4/4 and 3/4 releases with zero Kendall misses. GSM8K at 160M refused on 53 sampled discordances despite only 168 overall. These are untimed.

The [preparer](../../worker/fresh_prepare.py) reported no exclusions. All 272 retained indices follow the specified hash order. Prefix truncation affected 232 rows and response truncation affected four. Distinct counts of 2, 54, 68 and 2 refer to retained response token sequences. This review checked stored file metadata, tokenizer digest agreement and priority permutations. Raw strings, deduplication, draw randomness, plan chronology and checkpoint computation remain independently unverified. The timer asserts positive norms where the written policy describes fallback. Every observed norm needed for scoring was positive.

The [hinge argument](../../../tc-overnight/t/theory/pilot_kendall.md#an-upper-bound-on-subgraphs-with-few-inversions) gives a [false release bound](../../../tc-overnight/t/theory/uniform32.txt) below 0.04974234 per fixed bad ranking with stable orders and an independent uniform sample. Conditional error among releases, simultaneous risk, membership and update direction require separate evidence. The [LESSER diagnostic](../../../tc-overnight/reports/selection.md) concerns ranking before full selection. [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) still requires deterministic individual cutoff certificates and a savings characterization.

## Replay

Run from the repository root with Python 3.11.15. The [independent transcript](check.txt) uses the standard library. The [archived verifier](../../selection/verify_fresh.py) used NumPy 2.3.5 for its [transcript](verify.txt). Both read stored summaries only.

~~~sh
set -e
x=artifacts/tc-followup
r="$x/reviews/fresh"
out=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$r/check.py" > "$out/check.txt"
cmp "$out/check.txt" "$r/check.txt"
python3.11 -B "$x/selection/verify_fresh.py" "$x/selection" "$out" > "$out/verify.txt"
cmp "$out/verify.txt" "$r/verify.txt"
cmp "$out/fresh-70.json" "$x/selection/results/fresh-70.json"
cmp "$out/fresh-160.json" "$x/selection/results/fresh-160.json"
~~~
