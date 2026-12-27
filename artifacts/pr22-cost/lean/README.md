# Certified interval decisions for C

This standalone Lean 4.36.0 package checks the decision rules in the
[protocol](../plan.md) and [controls](../controls.md). It uses Lean's
bundled library. All declaration names below are in `LossGate`.

## Scope of the proof

`Rows` gives lower and upper endpoints for each of two options on each
tile. `Truth` gives the actual pair of losses. The executable `run` sees
only the endpoints. `Valid` requires both actual losses inside the closed
intervals for every tile and option. For a priced reply the first interval
must be a singleton. Losses add across tiles in natural units of
2^-532. Tile zero is the low bit.

`Correct` compares against **every original mask**. A winner meets the
inclusive second budget and minimizes the pair (first loss, unsigned
mask) in lexicographic order. A priced winner includes the exact first
loss. Infeasibility means every original mask exceeds the budget.
Abstention leaves the request unresolved.

| Step | Checked declarations |
| --- | --- |
| Packing the key as (price shifted left by n) + mask and enclosing the sum for every legal mask | [`packedKey`, `totalValid`](LossGate/Model.lean) |
| Drop a choice only when the other upper key strictly beats its lower key and the other upper cost is at most its lower cost | [`keep`, `keepCovers`](LossGate/Reduction.lean) |
| Sum the retained options. For each original mask construct a retained witness with no larger actual key or cost, even after several eliminations | [`countPoints`, `endpoints`, `retainedValid`, `retainedCover`](LossGate/Reduction.lean) |
| Filter by lower cost ≤ budget. Take a minimum packed lower key. An empty list certifies infeasibility | [`possibleCover`, `lowerSolve`, `assessCorrect`](LossGate/Decision.lean) |
| Check the cap before enumeration. Require upper feasibility and, for the mask alone, strict upper-key separation from every other lower-feasible survivor | [`runCorrect`, `abstainIff`](LossGate.lean) |
| Given a correct reply for the exact-first, lower-second problem on **all** masks, test just the winner's upper cost. Preserve infeasibility and abstention. This version needs no enumeration cap | [`confirmPriced`, `pricedCorrect`](LossGate.lean) |

The mask-only protocol passes 4096 as the cap on the product size. An
unknown lower solve must remain an abstention. In `assess`, `none` means
that the solver found **no** lower-feasible point, as required by
`Minimum`. The independently supplied solver in `pricedCorrect` uses a
distinct `Reply.abstain` for an unknown answer.

## Matched global screen

The global control gives each mask the same pair of error allowances.
For each loss, take the larger option radius in each row and sum those
maxima across rows. Every mask's actual loss lies within that allowance
of its summed center. The inputs are nonnegative integer centers, radii
and budget, with a valid radius for each actual cell.

During planning, expand both options and sort by (center cost, packed
center key). Keep a candidate whenever its key enters the cheapest two
seen so far. Any discarded candidate has **two distinct retained keys**
strictly below its key, both at center cost at most its own. Appending
the same remaining options preserves both inequalities. If later
compression drops either witness, its two replacements still suffice.
Encoding the mask in the key makes the per-stage keys distinct.

At budget `B`, the query scans through center cost `B + cost allowance`.
An empty scan certifies infeasibility. To release a decision, the best
center cost plus its allowance must fit the budget. When a runner-up
exists, its key must strictly exceed the winner's key plus twice the
first-loss allowance shifted by the mask width. This certifies both
the actual first-loss comparison and the smaller-mask tie-break.

| Python control or proof step | Checked declarations |
| --- | --- |
| Each selected sum has the uniform radius and separation implies the true lexicographic comparison | [`Global.uniformBound`, `Global.separatedKeys`](LossGate/GlobalCenters.lean) |
| Sort and scan with two distinct cheaper witnesses for a discarded row | [`Global.rankSpec`, `Global.compressCovers`](LossGate/GlobalTopTwo.lean) |
| Add any common suffix, re-compress, and cover every original prefix. A built plan contains real prefixes with distinct keys, sorted costs and the correct two radii | [`Global.coveredCompletion`, `Global.planInvariant`](LossGate/GlobalPlan.lean) |
| Check cumulative expanded pairs and pre-expansion resident slots before each expansion | [`Global.capacityAbstains`](LossGate/GlobalPlan.lean) |
| Stop at the budget cutoff, certify the true winner or infeasibility, and abstain on an unavailable plan or failed release test | [`Global.releaseAbstains`, `Global.judgeCorrect`, `Global.runCorrect`](LossGate/GlobalDecision.lean) |
| Upgrade any correct mask-only reply, including either screen, by supplying the exact first loss of the selected mask | [`withExactPrice`, `exactPriceCorrect`](LossGate/GlobalDecision.lean) |

The formal scope begins at additive integer losses with valid cell
bounds. The implementation comparison below covers the recorded fixtures.
BF16 products and their error analysis, external process and shared-service
limits, exact fallback, cache use, physical memory and trained-model
timings have separate evidence. The pricing theorem takes the exact
selected price as an input. [Product construction](../products.md) and
[timed service](../service.py)

## Replay

From the repository root with the pinned Lean toolchain available, run

```sh
cd artifacts/pr22-cost/lean
shasum -a 256 -c SHA256SUMS
./verify.sh
```

The script copies the source package into a fresh temporary directory,
builds with warnings fatal and one Lean thread, then checks the
declarations' axiom dependencies. The captured audit lists only
`propext`, `Classical.choice` and `Quot.sound`. [Axiom audit](Audit.lean)
and [captured output](verified.txt)

There are 19 endpoint checks and 12 global fixtures with explicit
expected replies. In the full repository a Python replay consumes the
same global inputs emitted by Lean. It compares the successful plans'
ordered state lists, allowances and expansion counts, both modes of
capacity failure, and every mask reply. Exhaustive enumeration on the
supplied actual cells also checks each released answer and its exact
price. The output records the tested Python source digest.
[Endpoint checks](Replay.lean), [global fixtures](GlobalReplay.lean),
[Python comparison](compare_global.py), and [measured control](../decisions.py)

In the 13-row global example, a row offers (price 16, cost 0) or
(price 0, cost 1), both exact. Every row is free in the tilewise screen,
so its 4096-mask cap triggers. The global screen keeps 26 states after
the last row. At budget 13 all 13 low-price options fit, giving mask
8191 and exact price zero. A one-row boundary example uses center prices
4 and 6 with radius 1 and actual prices both 5. With the lower center
on mask 0, the packed keys certify the tie and repricing returns 5.
Reversing the options makes the screen abstain.

For the equal-price example, mask 1 costs zero while mask 0 costs
`(127*73)^2 * 2^514` ticks. One tick below that cost only mask 1 is
feasible. At equality mask 0 wins on the tie-break. The replay takes
these endpoint values as inputs.

The overlap example explains why all competitors matter. At budget 4
the lower pairs (2,1) and (3,2) favor mask 0 on both coordinates. Its
first price may reach 8 while mask 1 costs at most 4 on either coordinate.
Removing mask 1 on the lower pairs alone would conceal a possible
reversal. The gate abstains. Other checks cover equality in both
directions, three simultaneous eliminations, priced replies and unknowns,
infeasibility, 12 and 13 free bits, and the empty product.
