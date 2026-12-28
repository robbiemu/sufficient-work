# Independent check of the calibration synthesis

**Supports a constrained answer to [C](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md).** This internal Codex review covers the [synthesis](../../reports/calibration.md) at SHA-256 `3d838ba236a9a4958870a70bae05d12f15087a243e6cf4ce8585bd52dd51c91d`. The only change from the first review copy `6e224650505d` clarifies that only the fused policy in the [96-bank study](../../frontier/README.md#what-the-computation-checks) forces consumers to agree. All 40 links resolve, including 12 heading fragments. This supplies no outside-author review or editorial decision.

## What the criterion requires

The [grid](../../../tc-overnight/plans/shared.md) fixes a shared W4 recipe per tile, the two batches, A8 rounding and the isolated squared errors. Each output belongs to one tile. With [private clipping blocks](../../plans/clipping.md) each entry also belongs to exactly one column block. A binary function of those two choices has a unique expansion in the constant, each bit and their product. Differences of the five frames give these coefficients separately for the two tasks. Hence the table preserves both losses exactly at **every** joint mask. A mixed metric can break the argument.

One attaining mask per efficient pair suffices for inclusive ceilings. Every omitted pair can be replaced without raising either loss. This preserves feasibility and optimal first loss, with freedom at ties. Building the table still evaluates the original product and every local recipe. Pricing from the table takes a scan over the tiles for the fixed eight activation bits. Building the list also pays for optimization. A cached list uses binary search. Those charges and the measured comparisons cover the written criterion. Lower total time against an equally cached direct solver from acquisition through delivery remains open.

## Information bounds

On the constructed bank the spread bound gives $76\cdot1{,}277{,}318/4<80{,}192{,}465/2$. Each subset sum differs from its count times the mean by less than half that mean. This separates counts on both axes. At the first affordable ceiling for each count, only ties at the last price can vary. Maximizing first gain there recovers the paired differences in the stated order. For prices $(8,8,9)$ and gains $(10,12,11)$ the improvement jumps from 22 to 23 between 16 and 17 without a count change. This explains why arbitrary later ceilings fail. [Run-end masks](../price-challenge/ties.md) restore labels even if intermediate witnesses are disjoint.

I checked the [corrected argument](../../interfaces/value-bit/README.md) against the [independent regression](../value-bit-recheck/review.md). The repeated-row allowance gives a combined bound $894831263/1363148800<0.657$. The special prefix of length 511 has sum $(255+129)/128=3$. Using the audited mean lower estimates rounded down, the certified width is 8,481. Recomputing the shift, digit and baseline counts gives $N^2/(76!\,2^{15558})>1.0053515$ and $N^2/2^{15927}>1.57643$.

Even rounding the two [mean baseline capacities](../price/upper.md) upward to 36,767,911 and 36,766,238 in physical loss units leaves the labelled ratio below 0.957120. For price alone I charged a full 138-bit grid per repeated sorted vector as in the [recheck](../value-bit-recheck/review.md#independent-upper-check). The ratio stays below 0.610393. This gives **15,928 and 15,559 bits**, respectively. The cap includes all retained private state and assumes fixed length or a prefix-free worst case. All public fields, nearest-even endpoints, exact rational queries and infeasibility detection matter.

Recomputing the [weighted permutation recurrence](../window-check/review.md) and using its rounded-down count supports the 8,358-bit mask lower bound. The enlarged upper capacities still give 15,717 bits, or 8,334 for private priority and 7,964 for public priority. The [earlier interface table](../../interfaces/README.md) predates the stronger bounds. I relied on the audited cell extrema, realizability and interval averages, window count inputs and codec checks. I did not regenerate the synthetic tensors or rerun the full counting and ranking programs.

## Saved measurements

* The [check](check.py) decoded 840 frames and compared every coefficient with the single-table bytes. All 168 base hashes matched the earlier census. Summing dimension bounds by source passed for all 96 banks. Every mixed term was nonzero. Ignoring them failed 15,120 of 21,504 checks.
* Repricing all 540 fixed and 577 expanded-menu witnesses, comparing the packed lists and sweeping the union of exact knots gave 163 strict gains on the common domain, two feasibility-only gains and three unchanged curves. Both examples on projection 009 agree. Frontier completeness across 43,008 activation branches relies on the [packet audit](../packet/review.md).
* The state reservations use the full surviving bit counts. Pattern exclusions tighten the list size only. Reapplying the recorded rules on 131 gives 232, 216, 204 survivors and a 7,808-byte bound against 8,052 bytes. The [screen audit](../serving-bound/review.md) checked the dominance inequalities. The two tasks need independent activations for the weight-only pair count. Recomputing the powers-of-four example gives 244 versus 320 bytes at four tiles and 452 versus 389 at five.
* The first guard selected dense 308 times. The [repair driver](../../calibration/repair_run.py) compares the same resident inputs with separate caches, reversed order and identical checks. The recorded counts reproduce 147 admissions, six compact routes and one fallback per comparison pass. Adding the same measured search charge twice to each builder gives 22.677346 and 20.805438 seconds, a saving of 8.2545%. Repair won 289 calls and 149 paired maps. Map 150 lost 0.017723 seconds overall despite faster original products. The recorded match fields copy prior hashes. Actual equality relies on the driver's assertions. Raw products, capture and wall clocks were unavailable for fresh verification.
* The [service comparison](../../serving/compare.py) solves once on each path, at table load or list build, with the same cached lookup. The files contain 535,379 and 29,908 bytes. Summing the 154-map comparison receipts gives 0.453506 and 0.307120 seconds over two passes. Preparation, optional screens and retrospective checks are separate. The receipts count 8,560 replies over all maps and both methods. The [serving audit](../serving/review.md) replayed those replies. These local times cannot be combined with the worker clocks to infer end-to-end savings.

## Reproduction

Use Python 3.11 from the repository root with assertions enabled. This check used 3.11.15 and the standard library. The [input list](inputs.sha256) pins the [clipping manifest](../../calibration/clipping.sha256). The script checks its selected packet and solution entries directly. It reads stored summaries without running the worker or timing a new comparison. [Expected output](check.txt)

~~~sh
set -eo pipefail
r=artifacts/tc-followup/reviews/calibration-audit
shasum -a 256 -c --status "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c --status SHA256SUMS)
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
