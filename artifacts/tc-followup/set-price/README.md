# How much would the best possible set decoder save?

**At `70-wiki1` the [direction test](../gate/README.md) needed 27 full gradients. Every error-free decoder of the actual winners needed at least 41.** This comparison gives the decoder the same visible key lines, full query and exact hidden lengths. Each of 41 distinct rows can change the winning set by itself. Testing all 41 suffices. The direction proof tolerates 210 possible sets at its stopping point.

On 32 first queries with those projections and lengths, direction finished below the hindsight minimum for exact membership on 15 panels, tied it on four and paid more on 13. In total the direction rule paid **1,186**, against **1,165** for a different best set certificate on each panel. A single adaptive set decoder paid 1,178. The attractive comparison to the previous direct decoder's 1,290 is sensitive to how the baseline probes.

[Question and prior work](../plans/set-price.md) · [All results](counts.txt) · [Certificates and adverse supports](witnesses.json) · [Code](check.py)

## The information model

Use independent row completions as in the [gate](../gate/safety.md). The gradients can be coupled in a trained model. The oracle permits every hidden vector in the specified length range independently of the other rows. One probe discloses that row in full. Consequently any choice of allowable individual scalar scores can occur together. This is the fact needed to apply interval selection to the gradient oracle. It would fail with a known hidden total or other cross-row restriction. Costs count distinct candidate probes after fallback.

The exact-set comparison is a specialization of [basis verification under uncertainty](https://drops.dagstuhl.de/storage/00lipics/lipics-vol364-stacs2026/html/LIPIcs.STACS.2026.32/LIPIcs.STACS.2026.32.html). Pair queries have a [general matroid precedent](https://ir.cwi.nl/pub/28413/28413D.pdf#page=38). We give direct proofs to account for ties, limiting endpoints, unequal row prices and the distinction between identifying the set and assuring an update. No priority claim for the set algorithms.

Write $s_i$ for the true key and $L_i,U_i$ for the infimum and supremum. Use lexicographic ordering with largest first. At an attained endpoint or actual score $t$ use $(t,0,-i)$. At an unattained lower endpoint use $(t,1,-i)$, at an unattained upper endpoint $(t,-1,-i)$. This handles open ends and ID priority even if a set of possible scores is disconnected. For distinct IDs, row $j$ can outrank $i$ exactly when $U_j>L_i$. For strict numerical separation take attainable scores close enough to the extremes. At equality both endpoints must be attained and priority must favor $j$. On a probe narrow both endpoints to the true key.

## A lower and upper certificate of the same price

Fix a realized panel, full winners $F$ and nonnegative probe costs $c_i$. Define mandatory IDs as follows.

* A winner $i$ is mandatory if $L_i<s_j$ for some outsider $j$.
* An outsider $j$ is mandatory if $U_j>s_i$ for some winner $i$.

Changing that ID alone can reverse a comparison across the cut. Among remaining IDs join $i\in F$ to $j\notin F$ if $U_j>L_i$. The two rows together can force a change. **A set of probes determines $F$ if and only if it includes every mandatory ID and covers every such edge.** Necessity follows from the changes. For sufficiency, two probed IDs have their realized order. One probed ID opposite an unprobed one is safe by nonmandatory status of the latter. An unprobed pair is safe because there is no edge. This also proves that an adaptive decoder with zero error must pay for a certificate on this very panel. The finitely many chosen counterfactuals suffice for the same statement almost surely with random coins and zero risk.

Minimize the resulting weighted cover as follows. Try $t$ equal to each $s_i$ and $L_i$ for $i\in F$. Require that every true insider is at least $t$ and every true outsider below it. Pay for winners whose lower endpoint falls below $t$ and outsiders whose upper endpoint reaches it. Take the cheapest feasible threshold. This succeeds, and every sufficient transcript supplies such a threshold, namely the smallest final winner lower endpoint. This solves the hindsight problem. Installing one chosen certificate in advance gives a rule attaining its price at that reference. It checks the purchased scores for sufficient separation and completes on other inputs if necessary.

There is a matching system of lower witnesses. Charge each mandatory singleton its price and remove it. Process the remaining winners in increasing $L_i$, pairing each with the first still available outsider in increasing $U_j$ that can beat it. Transfer the smaller remaining price along this edge, decreasing both capacities. Saturated vertices leave. For integer costs split each vertex into that many copies with the same neighbors. The rule is greedy matching between these copies. A maximum matching can always take the first available compatible pair. If both were differently matched, move the first winner's old partner to the later winner. Its upper endpoint is at least as high as the exchanged partner's, so the replacement works. When just one endpoint was matched, exchange that edge. Induct. For completeness, the matched size equals a cover size. From unmatched winners follow unmatched edges forward and matched edges backward. No unmatched outsider is reached, or there is an augmenting path. Unreached winners and reached outsiders cover every edge and use exactly one endpoint of each matched edge. For each original vertex, all its copies have the same neighbors. Any copy cover includes all copies on at least one end of each original edge, giving the claimed weighted cover. Scale for rational costs and use continuity of the finite threshold minimum and greedy transfers for real costs. Zero costs may simply be queried for free.

For a **binary approval of this designated set** with error probability at most $\alpha$ on every panel where it is wrong, this gives an exact pointwise cost after fallback. Couple the random seeds at every chosen failure. Approval while skipping its support has probability at most $\alpha$. If total packed charge is $C$, the expected amount covered by purchases, including every refusal, is at least $(1-\alpha)C$. Row capacities bound this by expected paid cost. A blind approval of probability $\alpha$ and the deterministic test otherwise attain it at this reference. The argument uses the same designated set on the alternatives. A decoder allowed to guess a different set incorrectly on its own reference has a different risk contract.

## One direct policy before knowing the answer

Take the top $k$ current lower endpoints. Let $i$ be their last row and $j$ the remaining row with highest upper endpoint. If $L_i>U_j$, finish. Otherwise probe both still unpurchased members of this pair. Repeat.

Every sufficient certificate on the actual input must include at least one **still unbought** member. Even granting it all previous purchases, leaving both endpoints unchanged is impossible. With only $i$ selected, $j$ could beat it. With only $j$ selected, $i$ could beat it by the tentative lower order. If neither wins, another row from outside the tentative list wins, whose true key is below $U_j$. If both win, some other tentative winner loses with true key above $L_i$. Each case contradicts separation. Each disjoint purchase group therefore costs at most twice its necessary unit charge. For unequal costs, starting with zero loads, increase the charge of each such witness until a member reaches its price, paying for all newly tight rows. Every sufficient certificate intersects each charged group. Total payments are at most twice the sum of the charges, which is at most the best certificate cost.

## Evidence, costs and boundary

For the 504 valid requests in the [gate comparison](../gate/counts.txt), the checker brackets true keys and extremal keys by directed integer ticks. For sufficiency use the **outer** endpoints and a lower bound on each purchased winner and upper bound on each purchased outsider. For necessity use the opposite enclosures and only strictly separated numerical witnesses. This proves the price independently of endpoint attainment in all reported instances. An undecided gap would stop the replay. The upper cost and adverse pack match every time, for unit prices and for the arithmetic control $1+(i\bmod 7)$. The adaptive pair policy sees only available boxes and purchased scores. All 504 paths agree with the reference, and all costs are within twice the optimum. The code replays this comparison with outward intervals, checking both properties explicitly as interval rounding can matter in general.

All figures below are paid full candidates out of 2,048 for first queries. Invalid caps pay 64 for every route. Use each row separately. Early and late comparisons in the last column count only eligible panels.

| Projection | Lengths | Best set price | Pair decoder | Upper order | Direction | Earlier / equal / later |
|---|---|---:|---:|---:|---:|---:|
| Key lines | None | 1,963 | 1,973 | 1,963 | 1,963 | 0 / 32 / 0 |
| Key lines | Cap | 1,828 | 1,828 | 1,834 | 1,784 | 23 / 7 / 0 |
| Key lines | Exact | 1,165 | 1,178 | 1,290 | 1,186 | 15 / 4 / 13 |
| Chosen suffix | None | 1,931 | 1,945 | 1,931 | 1,931 | 0 / 32 / 0 |
| Chosen suffix | Cap | 1,730 | 1,732 | 1,737 | 1,678 | 23 / 6 / 1 |
| Chosen suffix | Exact | 975 | 989 | 1,119 | 1,029 | 14 / 3 / 15 |

The direction target authorizes a particular proxy or forces full completion. It can require more information than the winners alone. For example, two hidden orientations can agree on **all** scores and have different centered cosine decisions, as in the [three-row example](../reviews/panel-limit/review.md#fixed-lengths-and-the-limits-of-axial-changes). Conversely the [17-way visible tie](../gate/safety.md#5-arithmetic-examples-and-boundary) has two possible full sets and a certified direction. There is no uniform implication from set cost to direction cost. The restricted cap also needs independent validation. These counts grant the specified metadata and do not include its acquisition, query scoring, pilot calculation, computing an actual update or any speed claim.

### Replay

Run from the project root with Python 3.11 standard library and assertions. One pass over the saved summaries took 4.18 seconds.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/set-price
shasum -a 256 -c "$d/inputs.sha256"
cd "$d"
shasum -a 256 -c SHA256SUMS
python3.11 -B check.py | cmp - witnesses.json
python3.11 -B check.py counts | cmp - counts.txt
~~~
