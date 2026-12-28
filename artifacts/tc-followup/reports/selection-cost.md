# How many gradient blocks have to be read?

**The observation rule changes the answer.** At 16 of 64, suppose every perfect set has a defined centered update and must be approved. To assure centered cosine at least .8 with at most 5% false assurance on each bad panel, the sharp cap is 62 probes when each probe reveals a whole candidate gradient. Suppose instead we can resume a backward pass one block at a time and require an error-free answer. On the 104 saved Pythia first queries, a screen for a deeper proxy bought 36,677 of 47,616 candidate block visits. Any such screen with the same information and fallback costs at least 36,351. For the actual readout the refined screen used **46,472 visits against a lower bound of 46,454**. It rarely agreed here. The counts are retrospective. No resumable scorer was timed.

[Sharp probe separation](../papers/selection.md) · [Prospective pilot and clocks](measurements.md) · [Written criteria](closure.md) · [Response to PR review](review-response.md)

## Start with the output you need

[Repository T](../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) asks for certified decisions at a fixed score threshold. The [prepared line](../affine/README.md) meets that criterion under a specific rounded-key convention. Below is a different answer for the first request that needs **no prior candidate pass**. [LESSER §6](https://arxiv.org/html/2610.03702v1#S6) also asks for preselection prediction of rankings and update directions, computations that explain agreement and a realistic theory. Recovering the actual top set, approving a proxy ranking by Kendall and approving a centered update are three different services.

Consider an untied frozen checkpoint with disjoint parameter groups, deterministic scoring, nonzero readout lengths and one full validation gradient. These conditions are natural when each layer owns its parameters. Check that each unvisited suffix can be represented by a separate block and that the query has positive energy left at each proper stop. The exact-set theorem below uses this last condition. The replay passed it on every first query. A tied input and output embedding can defeat the grouping because the two contributions to one parameter interact. Use direct scoring unless those contributions have been accounted for.

Purchase a forward pass and the readout of every candidate, then successive gradient blocks in backward order. A block visit is the charge for one candidate through one additional block, including the last block with the remaining parameters. For the lower bounds, allow every unseen vector independently with no prior lengths, hidden aggregates or model constraints. All arithmetic refers to the stored numerical Grams, with signed squares and integer comparisons for order. Use consistent keys, justified enclosures or fallback in a live implementation. Nothing here assumes that arbitrary completions can all come from a particular trained model.

## One inequality, three decisions

At a prefix let $a$ be the visible dot, $d>0$ the visible squared length, $v$ the remaining squared query length and $Q$ the total squared query length. In units omitting the common query denominator, the supremum of the score is
$$
                   U=\sqrt{v+\max(a,0)^2/d}.
$$
Align the unseen row with the unseen query and optimize its length. For $v>0$ and $a>0$ the maximizing vector is the missing query times $d/a$. At a proper prefix with $v>0$ and $a\le0$ this upper limit is open. Negate the calculation for the infimum. Preserve open endpoints and ID tie priority in all order tests.

**Strict threshold.** At cosine greater than $1/4$, reject if $16(\max(a,0)^2+vd)\le Qd$. No earlier positive answer is safe in this model, since an arbitrarily adverse tail is still possible. Until $15/16$ of query energy is visible even the rejection cannot work. With $Q=d=1$, $a=0$ and $v=1/16$, rejection is safe at equality. With $v=1/10$ approval and rejection are both possible. Finish every ambiguous row. At a zero cutoff this same information saved no rows on the bank.

The [ordered rule](../progressive/README.md) completed 1,080 of 6,656 rows, including every one of the 912 positives. The 5,576 early exits were all correct negatives. All 104 requests saved at least one evaluation. A single check at the first eligible depth followed by restart used 37,158 visits with one cohort losing. [The Lean package](../cutoff/README.md#what-lean-checks) verifies the no-field positive-cutoff guard, scaled Gram completions and delayed reports. The real-vector argument, ranking, direction and trained-model fidelity have different evidence. [Lean review](../reviews/angle-lean/review.md) · [Ordered proof review](../reviews/progressive-proof/review.md)

**Exact top set.** Unfinished scores can have either sign. If a winner and an outsider are both unfinished, independent completions can exchange them. So either every winner or every outsider must be paid fully. Let $P_+$ finish the winners and advance each loser just enough to fall below the last winner's key even at its upper limit. Let $P_-$ reverse the entire order, priority included. The minimum sufficient price on each panel is $\min(P_+,P_-)$. A priority queue advancing the largest remaining upper key realizes $P_+$ online. It removes a row only when that row heads the queue and is fully paid. Reverse for $P_-$. Both orders are necessary in the general theorem. When the best outsider's score is positive, finishing all winners is forced. On all 104 first queries the upper procedure proved its own optimality from its paid transcript, without seeing the full reference. It saved work on 77.

The best worst-case factor relative to this minimum is $4/3$ deterministically and $243/209$ in expectation for an always-correct randomized reader. These factors concern continued block charges with the common query and readout outside. With a fixed query, [a separate theorem](../query-price/README.md) includes common charges. When no query energy remains in the last blocks, stopping at a sign boundary can become a third, cheaper option. [Proof](../exact-set/README.md) · [All sizes with randomization](../exact-set-random/all-sizes.md) · [Reviews of the price](../reviews/ordered-price/review.md), [random switches](../reviews/switch-cost/review.md) and [fixed query](../reviews/fixed-query/review.md)

**Centered direction.** Choose the cheapest complete suffix capturing at least 90% of query energy, then pay that depth on every candidate. Define $S$ by the top 16 at this depth and $F$ by the full scores. Compare the full sums with coefficients $4\mathbf1_S-1$ and $4\mathbf1_F-1$. The target is cosine at least .8, with undefined counted as failure. On these 104 first requests 100 directions pass, of which only 65 have identical winner sets.

For a service returning $F$ **and** the verdict, the [joint price theorem](../ordered-direction/theorem.md) requires nonzero visible centered sums for the two sets. Fall back to full scoring if this fails. Complete differing rows for a yes and test every remaining common displacement. For a no, complete agreeing rows and test opposite displacements after rescaling. Four possible purchases give the exact hindsight minimum under the precheck. The online upper search trying yes first met it on every first suffix query. The incremental price for the verdict was 88 visits. [Independent replay](../reviews/direction-cost/review.md)

For **approval alone**, full scoring is the fallback. First complete $S$. If a candidate can enter above a positive finished cutoff $c>\sqrt v$, its unseen row $u$ must satisfy
$$
           (a+\langle u,q_{\rm tail}\rangle)^2
              \ge c^2(d+\|u\|^2)
$$
with a positive numerator. This confines $u$ to a bounded ellipsoid. Bound the largest possible difference of the updates for each possible winner set, and allow common outsiders to shift both updates together. A single quartic test bounds all such common shifts. The [reader](../entry-direction/README.md) enumerates at most 256 sets before buying more evidence. A [refinement](../entry-local/README.md) keeps extra observed blocks for challengers. The analytic limit is sharp at common depth with the conditions in the [entry proof](../entry-direction/theorem.md), including two free outsiders. Mixed depths, outward rounding and the cap can increase cost.

It approved early on 76 requests. On 73, different full sets were still possible. On 23 of the 76 the actual sets differed. At `hellaswag4-text` it proved all 77 alternatives after 244 of 384 visits. The actual sets had 15 hits. Every early assurance was right. The 28 full fallbacks included all four failures. At `70-math` the proposed ranking was good, with 14 hits and centered cosine .765907.

[The converse](../entry-lower/README.md) constructs adversarial completions that differ on one or two entrants, with other outsiders accommodating the common shift. Each refuted pair of depths forces at least one more purchase on that pair. Each first request stands alone. Require a positive 17th score, nonzero visible sums on tested sets and room for a perpendicular hidden component. These checks passed here. Optimizing the constraints and charging full work on each bad panel gives 36,247 visits. A second bound advances shallow rows to the fourth-smallest depth among common outsiders for the proof, applies the pair tests and credits back the artificial work. Taking the stronger bound on each request gives 36,351. This bound meets the 36,677 observed price on 52 of the 100 good requests individually. The remaining total gap is 326 visits, 0.897% above the lower bound. Paying for exact membership and direction instead costs 350 more visits than this approval rule. Most of the gain comes from ordered access.

A [small adversarial case](../reviews/entry-price/review.md#an-instance-requiring-a-pair) shows why pairs matter. Two challengers can shift centered sums to $(8,-4,0)$ and $(8,4,0)$, giving cosine $3/5$. Neither challenger alone can spoil the angle. Sixteen purchases leave that pair possible. Seventeen suffice even though two sets remain possible. [Certificate audit](../reviews/entry-certificate/review.md) · [Lower price, power and guard corrections](../reviews/entry-price/review.md)

## Costs when continuation is available

The same 104 first queries comprise 64 primary views, eight additional transfers and 32 paired views. Inputs overlap across losses and models. Full scoring costs 47,616 candidate visits. Add 744 query visits to each row, plus forward passes and readouts for 6,656 candidates. The 90% suffix itself costs 20,608 candidate visits. All columns include those visits where required.

| Output and access | Candidate visits | With the stated restart policy |
|---|---:|---:|
| Strict quarter cutoff, successive checks | 28,196 | 50,464 |
| Exact top 16, priority queue from readout | 36,929 | 156,868 |
| Exact top 16, one live tape in input order | 43,502 | Single pass |
| Exact top 16, serial chunks of 16 in input order | 47,616 | Single pass |
| Exact top 16, sort once at $15/16$ energy, then groups of 16 | 39,184 | 58,736 |
| Exact top 16 after the compulsory 90% suffix | 36,939 | 121,368 |
| True set and direction verdict after that suffix | 37,027 | 121,844 |
| Direction approval alone, original suffix priority | 36,677 | 120,220 |

The [single-tape study](../stream/README.md) charges work while each candidate stays live. The [group study](../batches/README.md) compares against 39,072 for the least sufficient evidence with free regrouping into width 16. One sort came within 112 visits and proved minimum work on 100 of 104 requests. [Stream audit](../reviews/ordered-census/review.md) · [Batch audit](../reviews/dense-selection/review.md)

The quarter test skips checks before eligibility. Under restart, both the quarter test and the queue repeat the full sweep from the readout to each requested depth. The last three rows buy the 90% suffix once, then restart to each additional depth. The one-sort restart repeats the prefix once for each continuing lane, paying for 5,168 extra forwards. Keeping those lanes live after restart costs 58,736 visits. Running each continued group through the entire model instead costs 61,824. Keeping the original groups and interleaving their advances by priority used 47,600 visits with continuation.

All of these comparisons need memory for live activations or equivalent states, arithmetic on observed gradients and additional processing to form the actual update. Restart charges describe specific schedules. They can exceed direct cost. Neither purchases nor restarts determine wall time.

## What extra information buys

[Three prior bits about a candidate](../angle-bits/README.md) at the selected depth allow early direction approvals on the 64 primary requests, 17 before any new full probe. All 64 actually pass. In the 32 paired cases four directions fail and all four go to fallback. This record must exist for any depth the query may choose. [Exact menu lengths](../angle-menu/README.md) with earlier blocks observed are 10 and 14 bits per candidate to return a field at one requested depth on six- and twelve-block models, or 11 and 16 to return every field, including the current one, at the readout. A fresh full candidate pass to create these records consumes the first-use savings. Giving the service [exact lengths instead](../gate/README.md) also changes the problem.

The most informative next experiment would test the one-sort policy against direct scoring with identical live memory limits, allowing both paths the same batching and caching. Measure the price of storing or recomputing activations, compare fixed numerical decisions and keep the probes, failed requests and updates in the clock. A prospective ranking pilot has [measured evidence](measurements.md). No such runtime conclusion follows for the new block readers. All linked follow-up audits are internal checks.
