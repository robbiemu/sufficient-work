# An exact cosine cutoff at a depth chosen before selection

For the 64 primary Pythia panels, a three-bit angle field at the chosen suffix settled **3,600 out of 4,096** strict decisions on the first queries. That includes 460 of 697 true accepts. Buy full gradients for the remaining 496 candidates. A full backward pass just to acquire the fields would spend all 4,096 upfront. A new [ordered scan](../progressive/README.md) gets a useful result **without** those fields and has a [Lean proof](#what-lean-checks).

[Plans](../plans/angle-cutoff.md) · [Margin theorem](../angle-bits/theorem.md) · [Data and earlier diagnostics](../angle-bits/README.md) · [Detailed counts](counts.txt)

## A check before scoring

Use a frozen checkpoint, per-example gradients and an orthogonal partition of the **actual gradient coordinates**. Require nonzero query and visible candidate norms. Use the same deterministic scoring arithmetic for summaries and the reference or provide sound enclosures connecting them. For stored fields require the same parameters, prompts, loss, normalization and coordinate grouping since acquisition. An untied readout followed by complete transformer blocks supplies disjoint parameters naturally. Tied readout contributions on Qwen do not meet that condition. Arithmetic here is exact on the saved numerical Grams. The accuracy of those Grams as ideal derivatives remains a separate question.

Fix the full gradient cosine and a strict threshold of **$1/4$**, represented as that rational. Pick the shallowest suffix containing at least 90% of the squared query norm, before scoring candidates. Depth zero is the readout. Add final normalization and one complete block at depth one, then successive blocks. Reaching the full stack would go straight to direct scoring. All choices on this bank were proper. Compare with a separate proxy retaining the head and one key line per attention head and layer. That projection still traverses the entire stack.

The summary is the visible row's dot against the visible query and its squared length. The optional additional field specifies a dyadic angle bin for that projection. At three bits, retain one of eight equal subintervals of $[0,\pi/2)$. Zero bits means unrestricted missing length. Measure exact-length information as a comparator. Compute upper and lower full score limits using the [extremum calculation](../angle-bits/theorem.md#how-to-use-the-record). Accept only when the lower bound is strictly above the threshold and reject when the upper bound is at most the threshold. Unresolved decisions pay for the full score. One probe per unresolved row suffices. For independent row completions, if both answers are possible in the given cell every correct decoder must buy that row. This comparison grants just **the current field**, even when other fields have been retained for other depths.

The [census](intervals.py) brackets each extremum from both sides. Inner values evaluate the attainable endpoints or their limiting values, plus a stationary value if the derivative checks place it strictly in the cell. Outer values use a conservative maximum when that test is uncertain. Compare in integer ticks by the increasing map $x\mapsto x|x|$ including negative values. Every unresolved case in the tables had strict witnesses for both decisions. The census would stop if the inner check failed. The separate [guard](../progressive/strict.py) treats a numerical overlap as a request for full scoring. Its [controls](../progressive/controls.py) include exact contact. Do not deploy a census assertion as a decision.

## Fixed-depth results

The primary panels are 32 groups of examples scored under two losses on Pythia-70M. The extra eight use the transfer index zero on 70M and 160M. The 32 paired cases use both models on the remaining transfer indices and four other tasks. See [cohort definitions](../reports/measurements.md#what-was-fixed). All inputs were studied previously under other criteria. Thresholds and comparisons were specified before these counts. Each of the two query views has the same candidates. The heading 'Mean' uses the average of four validation gradients before normalization.

| Request | Candidates | Actual above | No field, saved | Three bits, early yes | Early no | Full fallback | Exact lengths, saved |
|---|---:|---:|---:|---:|---:|---:|---:|
| Primary, first | 4,096 | 697 | 2,302 | 460 | 3,140 | 496 | 3,739 |
| Primary, mean | 4,096 | 1,062 | 1,891 | 680 | 2,642 | 774 | 3,540 |
| Extra, first | 512 | 34 | 207 | 8 | 429 | 75 | 458 |
| Extra, mean | 512 | 93 | 117 | 27 | 373 | 112 | 420 |
| Paired, first | 2,048 | 181 | 594 | 63 | 1,699 | 286 | 1,842 |
| Paired, mean | 2,048 | 427 | 642 | 135 | 1,429 | 484 | 1,686 |
| Paired key lines, first | 2,048 | 181 | 528 | 45 | 1,500 | 503 | 1,696 |
| Paired key lines, mean | 2,048 | 427 | 403 | 99 | 1,284 | 665 | 1,534 |

All decisions including fallback matched direct full scoring. With no field at the positive cutoff every early decision is a rejection. On first queries the primary zero-bit comparison saved something on 50 of 64 panels, three bits on 64 of 64. At zero cutoff the no-field rule saved **no** full row on any query in this analysis. At $1/2$ it saved 3,916 primary first-query rows, but just 137 actual scores exceeded that cutoff. An unbalanced decision can make a rejection rule look very effective.

[All masks](masks.json.gz) include cutoffs $1/4,-1/4,0,1/2$, widths 0, 1, 2, 3, 4 and 6 bits and exact lengths, and all 15 nonempty equal-weight query subsets. A set bit in `truth` means above, in `amb` it means full fallback. ID zero is the low bit. The reported no-field and three-bit comparisons are distinct tests. Select the information contract before the candidate scores. We did not tune individual widths or cutoffs to each panel.

## Acquisition and reuse

One fixed field per depth takes $3L$ bits per candidate on an $L$-block model. Compute the nested squared norms and bin comparisons while doing the first full scoring. Retain no uncharged gradient vectors. Warm counts assume these messages are supplied. Cold counts pay for a direct first request and then use them. Deferred acquisition starts without a record and captures all its fields the first time a candidate is bought. A row with no code uses the unrestricted bound. At all later calls each unresolved score pays for another full gradient, even if the field is already installed. This models limited retained space.

Fifteen requests on each unchanged panel, in subset-size order then lexicographic order, strict quarter and three bits. Block counts assume a full restart after each partial row that needs fallback.

| Projection | Direct rows | Warm paid | Cold paid | Deferred paid | Direct blocks | Cold blocks | Deferred blocks |
|---|---:|---:|---:|---:|---:|---:|---:|
| Primary suffix | 61,440 | 10,176 | 13,776 | 12,949 | 368,640 | 206,304 | 210,302 |
| Extra suffix | 7,680 | 1,385 | 1,822 | 1,799 | 69,120 | 46,720 | 49,078 |
| Paired suffix | 30,720 | 5,949 | 7,711 | 7,613 | 276,480 | 194,422 | 202,980 |
| Paired key lines | 30,720 | 8,336 | 9,881 | 9,729 | 276,480 | 355,326 | 360,750 |

Each partial pass costs the chosen depth and each fresh full pass costs $L$. Across the suffix rows, add 23,808 validation blocks if computing all the query ingredients on each call, or the four validation rows per panel once if stored. Both baselines can reuse them. Also charge the forward pass for each candidate scored, any restart, head and embedding work, bin construction on acquisition, field reads and the decision itself. The [detail](counts.txt) separates partial rows, full rows, acquired rows and block charges with and without reuse of a partial backward pass. Verification against every reference required all the original Grams. No actual elapsed-time saving is inferred.

If the 15 requests are known at acquisition, direct scoring can instead store 15 answer bits per candidate for this threshold, or save four query dots and the candidate norm for arbitrary combinations with the query Gram. If space permits, keeping all candidate gradients also buys each just once. The absolute baseline across all 104 suffix panels then falls to 6,656 full evaluations plus the subsequent answer work. Neither table beats that row count. The angular summary addresses **unknown future queries** without retaining the gradients. A checkpoint change breaks the reuse case.

## What Lean checks

[Standalone package](lean/) · [Internal proof audit](../reviews/angle-lean/review.md) · [Build transcript](lean/verified.txt)

The new Lean proof covers the positive-cutoff **no-field** guard, its sharpness over scaled Gram completions, and scanning an ordered list of delayed reports. For rational cutoff $p/b>0$ set $B=b^2,T=p^2 Q$ with $Q$ the squared query length. Exact acceptance requires positive full dot $A$ and $BA^2>TD$ for candidate squared length $D>0$. A visible stage $a,d$ and remaining query energy $v$ can reject at $B(\max(a,0)^2+vd)\le Td$. Use a common integer scale for dots and squared norms. [Written proof](../progressive/theorem.md) gives the real-vector interpretation and the ordered-access optimality argument.

| Declaration in namespace `AngleGate` | Coverage |
|---|---|
| [`SharpChallenge`](lean/AngleGate/Challenge.lean), [`sharp`](lean/AngleGate/Witness.lean) | Rejection iff every compatible scaled tail fails, and explicit aligned witnesses for rejection and, on ambiguity, acceptance |
| [`twoBlocks` and `sound`](lean/AngleGate/Bound.lean) | Integer inequality from the hidden Gram determinant, with positive scale and signed full decision |
| [`cauchy`, `prefixRejects`, `quarterRejects`](lean/AngleGate/Coordinates.lean) | Cauchy by sums of squares, visible and unseen lists of integer coordinate pairs |
| [`scanCorrect`, `scanMeasured`](lean/AngleGate/Scan.lean) | Exact fallback, first stopping position and logical full purchase for actual prefixes or checked residual dot inequalities |

Scaled witnesses can require noninteger coordinates. In the [independent example](../reviews/angle-lean/Checks.lean) a half unit passes where every integer fails. The input hypotheses matter. Missing reports and invalid sign guards cannot authorize rejection. A plausible but false report can do so if the prefix or residual hypothesis is dropped. The Lean proof does not verify network execution, numerical error in the underlying Grams, finite-word encoding or the multi-field optimization.

With pinned Lean 4.36.0, the new package built from clean sources with warnings treated as errors. The seven named checks and the separate review of all 16 public theorems found only `propext`, `Classical.choice` and `Quot.sound`. The executable matched 12 boundary fixtures and 6,656 recorded candidate decisions on the first query, including fallback status and logical visits. [Replay.lean](lean/Replay.lean) deliberately reads the full data and all prefixes for verification. Those visits describe the logical policy.

## Reproduce

Use Python 3.11 with assertions and NumPy 2.3.5 for the positive Gram check. The nominal core inputs are exact dyadic entries from the recorded binary64 arrays. Summing the validation rows instead of averaging is a positive rescaling before cosine. The [split checker](bank.py) verified 522 positive blocks across the depth and projection choices, including the separate key-line comparison. One local split check took 13.77 s, the fixed-depth census 15.92 s, and the clean build and Lean replay 11.96 s. These are verification costs on saved summaries.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/cutoff
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
(cd "$d/lean" && shasum -a 256 -c SHA256SUMS)
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3.11 -B "$d/bank.py" | cmp - "$d/split.txt"
python3.11 -B "$d/run.py" --raw | cmp - <(gzip -dc "$d/masks.json.gz")
python3.11 -B "$d/summary.py" | cmp - "$d/counts.txt"
bash "$d/lean/verify.sh"
~~~

The last command uses the pinned Lean and Lake on `PATH` and creates a fresh isolated build directory. The [more extensive audit](../reviews/angle-lean/review.md) is a separate check.
