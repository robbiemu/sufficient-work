# Independent check of the pre-ranking probe caps

**Verdict.** I support the caps and the fractional result in [the corrected note](../../t/theory/prehead.md). The [input hashes](inputs.sha256) pin the proof at `b1fd8df7a0e839537c15392a75dce75a892283bab0d585a56fc051f0738667e6`. The earlier link from the Kendall paragraph described the related stratified test. I checked that the revised link reaches the [uniform-32 rule](../../plans/selection-supplement.md#two-more-single-task-kendall-gates).

The game supplies the query, withholds both candidate keys until a probe and requires a decision before any remaining head scores are read. Risk bounds the chance of approval on **each fixed bad panel**. It leaves the error rate conditional on an approval unrestricted. The claim assumes total orders with stable tie priority and an integer cap $0\le b\le N$.

| Target at risk $1/20$ | Unit coverage on equal orders | Unit coverage on equal top sets |
|---|---:|---:|
| Kendall $\tau\ge1/2$ | 17 | Infeasible |
| At least 12 shared winners out of 16 | 33 | 60 |
| Exact set | 63 | 64 |
| Defined raw or centered cosine at least $4/5$, separately or together | 63 | 64 |

## Why the bounds are sharp

**Information.** In the displayed four-dimensional rank family both blocks have squared norm $1/2$. Projection gives cosine $a$ and the whole vector gives $f$. The intervals keep $0<2f-a<3/4$. Independent insertion into the two orders preserves every observed vector. For a fixed seed, even an adaptive, padded list of distinct IDs discovers uniformly ordered positions under a random relabeling. Fix a single promised completion per extendible labeled transcript. The abstaining seeds following that transcript would abstain on its completion. Their measure is zero. Finitely many transcripts suffice for a fixed scored pair and its relabelings. This proves (1) without choosing the bad panel after learning the seed. The upper test sees only the tie-resolved orders.

**Clean samples.** In the clique induction the positive-degree vertices alone force $d\le a-1$ by the degree sum. For $d>c$ the two arguments $d,a-1+c-d$ have fixed sum and lie in $[c,a-1]$. The first differences of $\binom{x}{b-1}$ are nondecreasing for $b\ge2$, so the extremes maximize the sum. For $d\le c$ the two terms count disjoint subfamilies of subsets of a $c$-set. The witness has exactly the required clique and extra edges, including $c=0$. At 64 rows the first bad inversion count is 505. Reversing both strata internally preserves the winners while giving 1,248 inversions. For (3), sampling both marked groups forces an inversion. Exchanging adjacent intact blocks produces precisely these inversions. A single adjacent swap also attains the bound for exact order.

**Allowed misses.** For (4), using the larger retained prefix bounds the common sampled winners, and at most $k-s$ common unseen winners can join them. Placing those unseen winners first achieves equality. For a bad panel at $h$ misses the prefix bound in (5) subtracts two positive parts from a linear function. Its minimum over the allowable cuts is at least the smaller endpoint value on the larger interval $[k-u,k]$. Increasing $h$ by one removes at most one omitted row from each common group under the nested coupling. Neither endpoint decreases. In the adjacent block example the exact minimum is
$$
\max(0,r-u+\min(a,d)).
$$
Indeed the first and last cuts have signed distances $r-u+a,r-u+d$ into the middle from the two ends before clipping. Each retained middle size is at least the larger signed distance. Clipping at zero or the sample size permits a zero discrepancy whenever a signed distance is nonpositive. This also covers empty common groups. The minimum caps for $g=0$ through 4 at $r=5$ are 60 through 64. Each attaining cap has zero risk.

For example take $H=1234$, $F=1324$, $k=2$. Omitting 2 or 3 leaves equal orders. Omitting 1 allows it to be placed last in both orders, yielding winners $\{2,3\}$. Omitting 4 allows it to be placed first, yielding $\{4,1\}$. For exact set identity at three probes, uniform relabelings of this example force worst-case risk at least $1/2$ for equal-order coverage and 1 for equal-set coverage.

**Directions.** In the [one-exchange construction](../../t/theory/direction-cap.md#a-family-where-any-one-exchange-fails-both-direction-targets) the two zero-sum groups leave the original raw and centered sums in the visible and first hidden coordinates. The exchanged sum has an orthogonal component of norm $\sqrt{2-4\delta^2}$. The in-plane components have norms bounded by $\sqrt3 k\delta$ and $\sqrt2 k\delta$ respectively since $1\le kn/N\le k$. Both ratios are strictly below $\rho$ at $\delta=\rho/(4k)$ for $k,n\ge2$. Nonzero sums and strict failures persist under sufficiently small strict ranking perturbations. In the completion box the radicand exceeds $1-14\delta^2>0$. A missing crossing row can restore the order by changing only its full key. Any one omitted row permits equal sets when both keys are free, as in the example. The third coordinate keeps raw sums nonzero and the strict top mean of $a$ keeps the centered sum nonzero. This proves the lower bounds even on vector replies. Testing cleanliness or set equality supplies the corresponding upper bounds under the existence promise.

**Fractional coverage.** Conditional on cleanliness, the order of arrival labels is uniform and independent of the seed. It generates the same comparison transcript law as a random identical-order panel, including padded early stops. Hence perfect-order coverage $p$ costs risk at least $p q_b$ on the extremal pair. Random thinning attains the bound, with full coverage if $q_b=0$. I checked the [path-mass reduction](../../t/theory/minimax.md#numerical-values-cannot-improve-these-uniform-guarantees-on-a-free-infinite-score-domain). A restriction of a separated $2N$-level assignment keeps the two level groups separated. Homogeneity for $2j$ levels thus controls each history of length $j$, and homogeneity for $2j-2$ levels controls its parent on the same replies. Vanishing rounding error and a common subsequence for finitely many masses preserve conservation, risk and coverage. This result concerns rank targets and equal-order coverage on free real domains or in the comparison game. A known two-value alphabet with distinct scores on two rows lets one probe recover both orders exactly.

## Checks and scope

The [independent checker](check.py) imports no project code. It enumerates six-vertex graphs, propagates minimum misses down successive deletions from all seven-row orders, then counts accepting deletions with multiplicity. It checks all 160 choices of $k,r,g,b$ there. For 64 rows it counts increasing subsequences and weights the four retained block sizes. It encloses square roots with integer bounds on a strict one-swap panel and verifies a completion for each omitted row with the other 63 vectors untouched. The [output](check.txt) gives absolute cosine upper bounds $0.228559$ raw and $0.136240$ centered.

With [the head already known](../../t/theory/minimax.md), hitting both marked groups in independent within-stratum samples has probability equal to the product of the two hit probabilities. Under independent relabelings within groups, conditional on a perfect comparison history, the two within-group position sets remain independent uniform subsets. The intact-block coupling thus bounds adaptive rules by the best split. The same numerical reduction applies to the fixed-head direction family since only the individual full key varies. The split checks recover 31 for recall and 62 for either direction.

The [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) asks for certified cutoff decisions with exact scoring of ambiguous examples and a savings characterization. These caps address the [project's account of LESSER §6](../../../../investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md) through a per-panel diagnostic. T remains open. An approval can save $N-b$ full candidate scores while requiring those remaining heads. Fallback uses all $N$ full scores with reuse. The sorting bound concerns the explicit sample tests. Completing the ranking, sampling and computing the query also cost work. The [primary](../../plans/training.md) and [supplemental](../../plans/selection-supplement.md) plans specify different gates, and the primary plan counts undefined directions as failures. I checked local statements only. No model runs, timing, measured coverage, external paper verification or finite-precision transfer were part of this review.

## Reproduction

Python 3.11.15 with assertions enabled. From the project root the source replay and independent comparison both match byte for byte. Run in a shell with pipeline failures enabled.

~~~sh
set -e -o pipefail
review=artifacts/tc-overnight/reviews/prehead
shasum -a 256 -c "$review/inputs.sha256"
(cd artifacts/tc-overnight/t/theory && python3.11 -B prehead.py | cmp - prehead.txt)
(cd "$review" && python3.11 -B check.py | cmp - check.txt)
(cd "$review" && shasum -a 256 -c SHA256SUMS)
~~~
