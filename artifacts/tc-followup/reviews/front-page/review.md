# Scope of the PR 22 handoff

**Internal AI review.** I support the [revised handoff](../../README.md) at SHA-256 `d47bfda77c014d76e2e31875ab61bf2176f0e5227ef653651b4618d17dad829e` as a local research summary. The [first version](../../README-first.md) assigned the two timing percentages to rotations and left important observation and transform assumptions implicit. The [second version](../../README-second.md) corrected these points. The final wording also identifies the two vectors that reverse. [Pinned inputs](inputs.sha256) · [Independent checks](check.py) · [Output](check.txt)

## What the T evidence establishes

The 14-probe result assumes two fixed valid orders, independent random tickets for the halves and certain approval of every identical order. For one 505-inversion order the approval probability rises from 4.9501% to 9.9987% when the tickets are shared. The 31 and 62 caps instead require sure approval of every perfect top set, with defined updates for the direction result. Each risk bound applies to an individual bad panel. The costs cover the approval decision. [Rank audit](../rank-policy/review.md) · [Selection audit](../selection-audit/review.md)

I reconstructed the five-parameter example at unit scale. Only candidate 15 changes gradient. Its norm stays fixed. The two signs give zero and one inversions, respectively. In the changed panel the two top sets share 15 members and the readout selection gives exactly −3 times the full selection’s nonzero centered update. Knowing the changing ID would allow a single targeted probe. The adaptive lower bounds use a separate family. [Witness](../../probes/one-exchange.md) · [All-scale proof audit](../exchange/review.md)

On the 104 saved first queries, 4 readout rankings and all 104 query-chosen suffix rankings meet the target. The 14-probe approval counts are exact retrospective expectations. The 32-probe pilot refused all 64 primary readout rankings, including their one good case. On the four fresh sources at two sizes it released seven of eight requests. All eight rankings were good. I checked the sampled decisions and returned orders against the saved scores and charged the fallback. Fresh 70M saved 10.70% and 9.20% in its two resident rotations, pooling to 9.96%. The 160M rotations saved 12.35% and 12.59%, pooling to 12.47%. The comparisons exclude reference acquisition, cold startup and update construction. [Coverage](../known-coverage/review.md) · [Primary and transfer counts](../../reports/measurements.md) · [Fresh clocks](../fresh/review.md)

Adding the key lines takes the paired ranking count from 3/32 to 32/32 and reaches 29/32 for centered direction. The two checkpoints share panels and the scorer traverses every block. The scale intervention preserves the function in real arithmetic and reuses recorded Grams. The hidden-score precision assumption faces a retrospective moment test. Training effects remain unmeasured. Repository T concerns a strict cutoff. Its seven probes presume the prepared affine score with separately rounded keys. The first-query cosine cutoff uses a full query and disjoint gradient blocks. Its 28,196 resumed and 50,464 restarted candidate visits compare with 47,616 direct visits. Runtime with resumable backward passes remains unmeasured. [Mechanism](../depth-lines/review.md) · [Parameter scaling](../../scales/README.md) · [Conditional model](../../query-orientations/README.md) · [Cutoff review](../closure-scope/review.md)

## Calibration information and work

The 76,622-bit necessity and 83,792-bit sufficiency use the full finite BF16 domain at the stated shape. One extreme family establishes the lower bound. On a different, moderate-scale family, the weights and encoded activations stay public while the two unrounded batches vary. A single packet must serve every rational ceiling, including infeasibility. The exact worst-case fixed or prefix-free lengths there are 15,928 bits for a priced witness and 15,559 for price alone. For choice alone 9,068 is necessary and 15,717 suffices. These counts concern retained information. [Full-domain bounds](../../../tc-overnight/shared/theory/loss-information.md) · [Moderate-scale prices](../value-bit-recheck/review.md) · [Choice-only count](../gap-count/review.md)

The cell reader has access only to purchased entries and must work on arbitrary nonnegative completions. Summing the 168 fixed-input certificates gives 71,135 necessary cells, 71,555 online purchases and 540 knots. A solver with access to matrix operands has other ways to obtain information. The 8.25% resident repair saving on 154 comparison maps is also available to direct calibration. C meets its written objective for disjoint tiles, fixed inputs and an additive isolated loss. C4 establishes attainment for one scalar contraction with fixed finite nearest books, both zero flags and deterministic ties. [Cell audit](../cell-price/review.md) · [Repair timing](../repair-clock/README.md) · [C assessment](../calibration-audit/review.md) · [Scalar proof](../../../tc-overnight/c4/C4-any-finite-books.md)

## Shared weights and publication status

Commuting output Grams characterize common attainment under the stated operator norm bound, joint sender, conditional means and free orthogonal outer maps. The metric restriction matters. Take the columns of $V=\left(\begin{smallmatrix}1&3/5\\0&4/5\end{smallmatrix}\right)$ and $A=I$. Their Gram commutator has an entry $12/25$. Allow the nonorthogonal outer map $V^{-1}$ and the inner map $V$. Every transformed coefficient is then zero or one and both outputs are exact. [Shared theorem](../../papers/shared.md) · [Weighted planes](../weighted-global/review.md)

With fixed factors, zero padding and all fields charged, pairwise independence, independence in triples and independence in fours give different behavior as the rank-14 example is padded. The sufficient pairwise width spans every feasible ceiling with a design chosen for that ceiling, subject to the original width. The matching exponent concerns exact attainment. The W4A8 counts describe nondominated pairs under two frozen menus. Seven row receipts sum to 784,791 points, and the smallest recorded fusion penalty is positive. The 247 and 17 library sizes refer to separate hard and expected comparators on known batches. Their optimality is assigned to the separate library review. The general GaugeFloors criterion remains open. [Dependence audit](../dependence-article/review.md) · [W4A8 curves](../lookup/review.md) · [Library contract](../../fixed-menu/README.md) · [Revised criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)

The local catalog at draft commit `8e0069e1566e73d77940a5c363b619a09b0ceaa7` has no adopted decision for T, C, C4 or GaugeFloors. The prepared-score correction needs a successor T record. Formal resolution needs a review by someone outside the result’s authors and a maintainer decision adopted in the catalog. I confirmed that 44 distinct local link targets exist. The reproduction index, fixed-library review and one-address-bit note are separately owned. Their contents and the live PR status fall outside this audit. [Criterion assessment](../../reports/closure.md) · [Repository policy](../../../../CONTRIBUTING.md#map-and-editorial-review)

## Replay

Run from the repository root with Python 3.11.15. The four additional saved transcripts also matched byte for byte. This review used the stored data and the cited mathematical audits. No new model run, timing or Lean build was performed.

```sh
set -eo pipefail
x=artifacts/tc-followup
r="$x/reviews/front-page"
shasum -a 256 -c --status "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
python3.11 -B "$x/probes/cancellation.py" | cmp - "$x/probes/cancellation.txt"
python3.11 -B "$x/probes/rank-policy/check.py" | cmp - "$x/probes/rank-policy/check.txt"
python3.11 -B "$x/reports/measurements.py" | cmp - "$x/reports/measurements.txt"
python3.11 -B "$x/reviews/closure-scope/check.py" | cmp - "$x/reviews/closure-scope/check.txt"
```
