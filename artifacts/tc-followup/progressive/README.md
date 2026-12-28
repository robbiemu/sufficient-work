# T at a strict quarter cutoff

**An exact no-record rule saved 5,576 of 6,656 full evaluations** on 104 first-query Pythia requests. It pruned only negatives. The 1,080 rows it completed included all 912 true positives. Under an ordered backward sweep with exact reuse, the count dropped from 47,616 to 28,196 candidate block visits. Restarting at every tested depth would instead take 50,464. These are logical operation counts. There is no timing result for this rule.

[Written proof](theorem.md) · [Lean proof and replay](../cutoff/README.md#what-lean-checks) · [Independent Lean audit](../reviews/angle-lean/review.md) · [Plan](../plans/progressive-cutoff.md) · [Combined results](tables.txt) · [By task bank and threshold](counts.txt)

## The rule a practitioner can check

Use this when a **frozen** model has untied, disjoint gradient blocks that can be read in backward order, with well-defined nonzero score norms and consistent dot and norm arithmetic. Compute one validation gradient first. The rule needs no prior candidate measurements. On an ordinary untied transformer a readout, final normalization and successively earlier blocks give this partition. Parameters shared across blocks require separate treatment. For a floating implementation, establish outward error bounds against the intended scorer or complete in full. Retained numerical Grams here define the scorer.

At a prefix let $a$ be the dot of the visible candidate with the visible validation gradient, $d$ the squared visible candidate norm, $Q$ the squared full validation norm, and $v$ its squared norm still outside the prefix. Once the validation backward pass reaches the output, the energy by block is known. Before taking any candidate decisions, find the first suffix capturing at least **15/16** of that energy. There is no need to test any shallower prefix. At that depth and each subsequent one, stop and reject if
$$
                     16(\max(a,0)^2+vd)\ \le\ Qd.
$$
Continue an uncertain row. At full depth, for dot $A$ and squared norm $D$, accept exactly when $A>0$ and $16 A^2>QD$. A score equal to one quarter rejects. A missing report never authorizes a decision. Invalid full denominators give no cosine. Use the [guard](strict.py) with checked integer inputs.

For arbitrary unseen vectors this is the **earliest sound decision** at each candidate in the ordered model. The bound is the best possible full score over all remaining lengths and directions. Whenever it leaves the row open, there are two legal tails with opposite decisions. They agree on every earlier block and every other candidate. This is the mechanism that creates the saving. On a query whose energy is concentrated near the output, even the most favorable unknown contribution cannot rescue some rows. On a query with 10% still hidden, **no row** can be safely rejected at this cutoff by this information alone. At zero cutoff every proper prefix on this bank left both signs possible, saving nothing.

## Measured scope

Reuse the [fixed-depth study](../cutoff/README.md) and the prior [Pythia cohorts](../reports/measurements.md#what-was-fixed). The 64 primary panels use two losses on each of 32 groups of prompts at 70M. Eight additional and 32 paired panels cover the two models at 70M and 160M. Use the first validation gradient separately from the mean of four and their 15 nonempty equal-weight subsets. Those requests overlap. All outcomes are retrospective. No new models or training. Full truth and eligibility checks come from the exact dyadic sums of stored numerical component Grams. Every reported early exit matched the full reference.

| First query | Panels saving a full score | Full evaluations | True accepts | Visits with reuse | Direct visits |
|---|---:|---:|---:|---:|---:|
| Primary | 64/64 | 745 / 4,096 | 697 | 12,972 | 24,576 |
| Extra | 8/8 | 94 / 512 | 34 | 3,140 | 4,608 |
| Paired | 32/32 | 241 / 2,048 | 181 | 12,084 | 18,432 |
| All | 104/104 | 1,080 / 6,656 | 912 | 28,196 | 47,616 |

No first-query request saved fewer than 20 rows. Eleven needed no full candidate. The separate [Lean executable](../cutoff/lean/Replay.lean) and [direct reconstruction](../reviews/angle-lean/check.py) checked all 47,616 possible stage triples. The Lean scan visits every prefix until it stops, including the ones where the query rules out early exit. Its 33,772 logical visits include the head. The optimized policy skips these unnecessary comparisons, leaving 10,348 checks with the same stopping depths. Backpropagation still reaches those depths. A head visit traverses zero transformer blocks. On a full survivor the final step also includes the input embedding.

## Which strategy saves work?

First queries. The **full rows** column counts full evaluations after completion. **Resume** assumes an interrupted backward sweep can continue on the same tape, from exactly the computed state. **Restart** charges a new sweep from the output through every requested depth and a full new pass on each survivor. Both count blocks, without weighting models by their different widths. One row of depth $d$ costs $d$ in these columns. For one validation gradient per request add 744 query blocks to every row. The retained-record options below start warm.

| Strategy | Panels saving anything | Full rows | Resume | Restart | Comparisons at partial depths |
|---|---:|---:|---:|---:|---:|
| Direct | 0 | 6,656 | 47,616 | 47,616 | 0 |
| First 90% suffix only | 67 | 3,553 | 35,925 | 48,772 | 6,656 |
| First 15/16 suffix only | 104 | 1,795 | 30,038 | 37,158 | 6,656 |
| Best single depth in hindsight | 94 | 1,731 | 30,409 | 33,320 | 6,656 |
| Scan at most half the stack then full | 87 | 2,087 | 31,182 | 36,241 | 6,554 |
| Scan every eligible depth | 104 | 1,080 | 28,196 | 50,464 | 10,348 |
| Three bits per depth, current field | 104 | 205 | 19,274 | 50,267 | 25,725 |
| Three bits per depth, all fields | 104 | 154 | 18,634 | 46,337 | 25,136 |

The hindsight comparison picks one depth for all 64 after knowing every stopping possibility, including going straight to full. Ties go to the shallower depth. On ten panels the head alone tied direct scoring on block visits, so each still paid 64 comparisons. This policy minimizes the **restart** count, so it need not minimize visits when computation is reusable. A gate chosen from query energy alone needs no such information. For the extra transfer bank even the single 15/16 gate used 4,690 restart visits against 4,608 direct, though it saved full evaluations. An early stop needs to repay the summary and scheduling work.

For each visited group charge forming the candidate partial derivative, accumulating its squared norm and query dot, and any input preparation. With explicit vectors this is linear in the number of visited coordinates plus one constant-size comparison per eligible prefix. Store the query or a way to access its needed components, a running dot and norm per active candidate, and whatever activations continuation requires. There is at least one candidate forward pass on either route. Resumption may require memory for an activation tape or compaction of a batch. Restart can require another forward pass. No cycle or byte measurements are available for these costs here. Finite precision against the original network, actual gradient materialization, building the selected update and downstream utility remain separate obligations.

## Reusing a record

Consider a recurring selection request at the same checkpoint and loss. On an earlier full evaluation keep a three-bit angle field for each proper depth, 18 bits per candidate with six blocks and 36 with twelve, before packing and identifiers. These summarize the fraction of total squared norm visible at that depth. Using all fields together constrains how much unknown energy can remain in each block. The [allocation proof](theorem.md#2-a-message-for-every-proper-depth) makes this an exact extremum check. Use no unpurchased candidate gradients. A certifiable row can now be positive. On first queries 818 of 912 positives were settled before full scoring with all fields, 785 with only the current one. A numerical ambiguity must go to another block or full fallback. Every continuing three-bit allocation in this experiment had strict witnesses on both sides.

| Fifteen requests per frozen panel | Full rows | Resume | Restart | Early positive | Early negative |
|---|---:|---:|---:|---:|---:|
| Direct per call | 99,840 | 714,240 | 714,240 | 0 | 0 |
| First 15/16 gate | 33,341 | 463,795 | 583,858 | 0 | 66,499 |
| Scan without record | 19,833 | 427,859 | 859,515 | 0 | 80,007 |
| Current field supplied | 4,135 | 295,849 | 778,614 | 14,928 | 80,777 |
| All fields supplied | 3,181 | 286,990 | 724,287 | 15,616 | 81,043 |
| All fields acquired on first call | 9,683 | 315,972 | 725,566 | 14,798 | 75,359 |

The first call for the last row costs 6,656 full evaluations, already included. For just the first and four-query mean requests this policy takes 6,911 full rows, 67,572 resumed or 100,253 restarted blocks against 95,232 direct. Across 15 requests charge another 23,808 validation visits with separate computation, or share the four validation rows between requests. Weighting a restart like a continuation would reverse the comparison. [Single-depth alternatives](../cutoff/README.md#acquisition-and-reuse) include deferred recording, where no initial pass is assumed.

A known 15-request list permits precomputing 15 Boolean answers per row. Alternatively a baseline can cache four query dots, a squared length and the query Gram, or retain all gradients if space permits. These alternatives can acquire full gradients just once. Our angular record addresses unknown future queries under limited retained space, and consumes additional arithmetic on every use. Recomputing it after a parameter update changes the economics.

## Review and reproduction

The [proof checks](../cutoff/README.md#what-lean-checks) cover the no-message positive cutoff and scan logic under explicit hypotheses. The allocation proof and code use mathematical and numerical checks separately. The first implementation of the inner feasible corridor could raise an assertion on a valid narrow cell. The [regression](controls.py) uses $D=2^{120}$ and cumulative lengths squared $D/2,D/2+1$. Its compatible fraction interval can be narrower than the $2^{-112}$ resolution. The guard now returns undecided on such an ambiguity. The census requires strict witnesses before declaring a purchase necessary. Stress controls include missing stages, invalid fields, zero norm and equality, plus 32,256 signed scalar trials with no wrong early decision.

Run from the project root with Python 3.11.15. Use the [input checks](../cutoff/README.md#reproduce) for the fixed-depth reference, the Gram validation and the Lean executable. The full progressive summary replay took 29.51 seconds initially. The revised fallback reproduced identical paths and reports in 28.67 seconds. These timings measure verification on saved arrays.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/progressive
shasum -a 256 -c "$d/inputs.sha256"
cd "$d"
shasum -a 256 -c SHA256SUMS
python3.11 -B controls.py | cmp - controls.txt
python3.11 -B replay.py --raw | cmp - <(gzip -dc paths.json.gz)
python3.11 -B report.py | cmp - counts.txt
python3.11 -B tables.py | cmp - tables.txt
~~~
