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
`Minimum`. The `pricedCorrect` interface uses a distinct `Reply.abstain` for an
unknown answer. The priced frontier below supplies its optimistic solve.

## Priced frontier and exact fallback

With exact first losses and bounded second losses, the planning table
uses each exact price and its lower second cost. For center/radius
input the latter equals `max(0, center − radius)`. The packed integer
key `(price << g) + mask` distinguishes even equal first losses.

Each row starts at its cheaper second cost, breaking ties by packed key.
A row offers a move only when its other option lowers that key. The move
adds a positive cost and subtracts a positive gain. The planner processes
moves in nonincreasing gain/cost order. For each move it merges the
staircase with a shifted copy in (cost, key) order and keeps strict
key improvements. At an equal cost the cheaper key arrives first.
The proof adds back the common premium of the unprocessed reference choices
to identify the subtraction step with selecting a real option in every row.

| Algorithm or claim | Lean declarations |
| --- | --- |
| Every reduced sum represents an original mask. Each original mask has a reduced witness with no greater cost or packed key | [`Priced.prepareSpec`](LossGate/PricedReduction.lean) |
| A two-way merge with the shifted copy retains a witness for each choice. Common pending gains preserve order and prevent truncated subtraction | [`Priced.transitionStair`, `Priced.transitionCover`, `Priced.mergeShiftSpec`](LossGate/PricedStaircase.lean) |
| A successful build in any permutation of the trades covers all original masks inside the optional ceiling. The rate-ordered executable inherits this guarantee | [`Priced.inOrderFrontier`, `Priced.exactCurveFrontier`](LossGate/PricedPlan.lean) |
| The retained points are precisely the undominated states inside the ceiling. At any budget within it, the last point of the inclusive prefix supplies the exact price and smallest winning mask, or certifies infeasibility | [`Priced.Frontier.memIff`, `Priced.pointSpec`, `Priced.exactReplyCorrect`, `Priced.exactReplyDefinitive`](LossGate/PricedDecision.lean) |
| An eligible move checks previously expanded pairs plus twice the current length against work, and three times the current length against resident slots | [`Priced.capacityAbstains`](LossGate/PricedPlan.lean) |
| Valid center/radius cells with zero first radius yield valid priced bounds. Each quote caches the exact first price, mask and sum of selected upper second costs | [`Priced.priceRowsValid`, `Priced.pricePlan`, `Priced.priceGate`](LossGate/PricedDecision.lean) |
| One cached upper-cost comparison certifies the optimistic winner against every original mask | [`Priced.annotatedGate`, `Priced.runCorrect`](LossGate.lean) |
| A failed upper check on a completed plan triggers exact search on the supplied true table. It carries the earlier work charge. A completed rebuild returns a definitive answer | [`Priced.fallbackDefinitive`](LossGate/PricedDecision.lean) and [`Priced.withFallbackCorrect`](LossGate.lean) |

For example, let mask 0 have price 1 and cost in [4, 6], and mask 1
price 3 and cost in [0, 2]. At budget 5 the optimistic winner is mask
0, whose upper cost 6 makes the gate abstain. With actual costs 6 and
2, exact fallback returns mask 1 at price 3. At budget 6 the original
certificate already releases mask 0. A capacity failure during construction
has a separate representation from a successfully built empty curve.
The ceiling-limited search skips individually unaffordable moves before
charging an expansion and clips the remaining staircase after each merge.

The theorems start with additive natural-number loss ticks and a
nonnegative integer budget. A ceiling-limited result answers budgets
through its construction ceiling. The Lean model decodes the witness from
the packed key and scans for the inclusive predecessor. Python also carries
an explicit mask through each flip and locates the predecessor by bisection.
The shared fixtures compare their observable curves, charges and answers.
The real product kernels, cache, physical allocations and elapsed times
have separate evidence. [Search and gates](../decisions.py),
[frontier primitives](../../tc-overnight/shared/frontier.py) and
[service fallback](../service.py)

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
limits, cache use, physical memory and trained-model timings have separate
evidence. The global repricing theorem takes the exact selected price as an input. [Product construction](../products.md) and
[timed service](../service.py)

## Replay

From the repository root with the pinned Lean toolchain and Python 3.10 or
newer available, run

```sh
cd artifacts/pr22-cost/lean
shasum -a 256 -c SHA256SUMS
./verify.sh
```

Set `PYTHON` to a Python 3.10+ executable if `python3` names an older
installation. The script copies the source package into a fresh temporary directory,
builds with warnings fatal and one Lean thread, then checks the
declarations' axiom dependencies. The captured audit lists only
`propext`, `Classical.choice` and `Quot.sound`. [Axiom audit](Audit.lean)
and [current captured output](verified-priced.txt)

The 21 priced fixtures compare every stored optimistic quote, every exact
breakpoint inside the ceiling, expanded-pair counts, cap outcomes and
priced, exact and fallback replies with the Python routines. Exhaustive
enumeration independently recomputes both curves and every released answer.
The suite covers equal-price switches, an equal-cost collision, an
unsupported deterministic optimum, clipping at zero, strict and inclusive
cap boundaries, a rate order that fits the final expansion and a fallback
that exhausts the shared work allowance. A separate Lean-only check covers
the empty product. Python requires at least one row for this search.
[Priced fixtures](PricedReplay.lean) and [Python comparison](compare_priced.py)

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

## Edition history

The endpoint and global-screen edition at revision `604b774798f4` contains
11 Lean files and its original verification transcript. Its package manifest
has SHA-256 `27e87bb95fc7659ec75b97bc650660444c82fd6267bc167ae57911b16ed87954`.
The priced edition adds four proof modules and one Lean fixture file. Its
manifest identifies the current sources and the new transcript.
[Previous edition](https://github.com/robbiemu/sufficient-work/tree/604b774798f46bb87083129568f779a79b13fc6e/artifacts/pr22-cost/lean),
[original transcript](verified.txt) and [current manifest](SHA256SUMS)
