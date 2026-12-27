# Independent check of the fixed activation cell price

**Supported under the stated assumptions.** This internal Codex review
covers the [theorem and census](../../cell-access/README.md) at
[manifest](../../cell-access/SHA256SUMS) SHA-256
`72d601b4a3bda38640a8a674c7e956406f0c17c414a5563e8187a01c691b3c38`.
For [question C](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md)
the reader preserves feasibility and every feasible optimum. The price
counts individual loss requests when the reader has no other information
about their values.
The competitive factors apply to **positive inputs** with correctness
required on every nonnegative integer table.

## Why both endpoints matter

The first feasible ceiling and the first ceiling giving the minimum first
loss are rational. Their two prices determine both endpoint pairs, even
when the service returns only prices. Replace all unpaid entries by a
number greater than every endpoint coordinate. A mask attaining either
endpoint must now consist entirely of paid cells, so it already attained
the same pair on the actual input. Each such mask must choose a joint
minimizer wherever one exists. A local improvement in just one coordinate
would contradict efficiency. Strictly opposed preferences force both
choices across the two endpoints.

Setting unpaid entries to zero cannot increase any tile minimum. If any
paid sum falls below that task's local minimum, one endpoint changes.
Thus a joint minimizing option costs $2h$ plus the fewest rival entries
reaching its total on each task. Take the cheaper certificate if both
options qualify. The partial sums suffice to discard the rival under
every completion. Opposed preferences cost $4h$. Adding the
tile prices works even with interleaved requests. One can test a proposed
certificate and buy the rest on failure, so the pointwise minimum uses a
reader valid everywhere. A countable intersection over inputs and rational
ceilings gives the same necessity almost surely for zero-error readers.

The [check](check.py) compared all 256 binary inputs in each of two
layouts, one tile with two blocks and two tiles with one block. It
searched subsets by size and enumerated all masks under zero and large
completions. The first successful size always equalled the reported price.
A shared activation switch can invalidate the tile argument. Two tiles
with costs $(0,2)$ and $(2,0)$ under a single switch have minimum two.
Summing their separate minima gives zero.

## Competitive ratios and boundary cases

On positive tables a winning option has every proper prefix below its
total. Before checking for conflict the rule buys exactly the first
sufficient rival prefix. A tie completes both options and preserves both
possible winners. Each task costs at least $h+1$ in a certificate and at
most $2h$ online. For a joint winner the rival prefix ends no later than
the last of the $r$ largest entries. Under shuffling this last entry has
expected position $r(h+1)/(r+1)$ by symmetry of the $r+1$ gaps. Summing the
per-task inequalities bounds the ratio by the largest of
$(h+r(h+1)/(r+1))/(h+r)$.

For $r<h$ place $r$ marks worth $h$ among ones opposite a constant $r$
on each task. Missing any mark leaves at most $hr-r$ on the rival side.
The deterministic adversary can place a single mark last on each task.
Independent uniform mark sets stay uniform on the unseen positions
conditional on every past reply, including queries to the other task.
This gives the same last-mark expectation for adaptive readers. The
certificate size is constant over this distribution, so a fixed input
attains at least the average ratio. At $r=h$ both sides tie.

For four blocks and one mark, the minimum is ten cells. Last marks cost
sixteen and uniform marks cost thirteen in expectation. The check ran all
$24^2$ order pairs for each mark count and confirmed maxima $8/5$ and
$13/10$. Two qualifications matter.

* On each task let option zero be $(0,0,0,1)$ and option one all zeros.
  With the saved tie priority, the minimum is eight, fixed order pays
  sixteen and shuffling pays thirteen in expectation. Zeros invalidate
  both positive-input factors for this rule.
* If the reader could assume positive integers, an all-ones tile would
  need only eight cells. One complete choice ties the known lower bound
  on both tasks. Correctness on nonnegative tables requires sixteen.

## Archived decisions and charges

I checked the [quantizer](../../../tc-overnight/shared/dyadic.py) and
[table indexing](../../calibration/centers.py) against the
[plan](../../../tc-overnight/plans/shared.md). Both recipes use each
weight row's maximum magnitude divided by 7 or 8, with A8 fixed at
divisor 127. Scales use positive binary16 bounds and one on zero.
Scale and code rounding use nearest even with codes saturated at
$\pm7$ and $\pm127$. Squared BF16 product errors fit integer units
of $2^{-532}$. The fields total $m(4k+16)+64(8k+16)$ bits per map.
The selected scales already encode the choice.

All 19,008 tile, task and option totals matched the
[earlier row tables](../../../tc-overnight/shared/tables/) after exact
unit conversion. No task totals tied. Guarded reads in `fixed.step`
matched the required prefix indices on all 4,752 tiles, including full
reads on 214 conflicts. I enumerated rival subsets to check the minimum,
then kept every combination of trade choices, including dominated
prefixes. Pairwise comparisons of 2,475 final masks reproduced all 540
knots and witnesses in both archives. The original pruning rule considered
15,658 extensions, at most 1,204 per map.

Across 168 maps the minimum, online and full counts were 71,135, 71,555
and 76,032. Fixed order saved cells on 150 maps and reached the minimum
on 61. Seventeen maps required every cell. Map 037 spent all 32 despite
a certificate of size 31. At $512k$ terms per rectangle the three totals
are 42,878,763,008, 43,168,956,416 and 45,801,799,680. Charging one
reference product adds 22,900,899,840 terms to each and leaves 3.83%
online savings against full evaluation.

This replay reads the entire archive to check the simulated charges.
The independent-cell converse allows tables outside the BF16 family.
Raw products, quantizer preparation and timings were outside this review.
Whether skipping cells saves total calibration time remains open.

## Replay

Run from the repository root with assertions enabled. Python 3.11.15
reproduced both archived outputs and the [additional checks](check.txt).
The check verifies the earlier row tables against their archived manifest.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/cell-access
r=artifacts/tc-followup/reviews/cell-price
shasum -a 256 -c "$r/inputs.sha256"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/fixed.py" | cmp - "$d/fixed.csv"
python3.11 -B "$d/test_fixed.py" | cmp - "$d/fixed.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
