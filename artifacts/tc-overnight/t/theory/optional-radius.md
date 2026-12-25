# Choosing the probe count and the validation range after seeing probes

A pilot can tell a user **how far** validation examples may be reweighted before the ordering guarantee ends. The user can keep sampling after seeing the results. For one fixed task the probability of **any** false Kendall assurance over **all** counts and **all** nested ranges below is less than $1/20$. The test runs before scoring the unprobed examples. Its only full-gradient inputs are the queries and the sampled candidates. The guarantee covers a procedure deciding which remaining scores to compute. It is not a per-approval posterior probability or a direction guarantee.

## Observable rule

Take 64 fixed candidates, arbitrary already specified pairs of total orders on them for each request, and an independent uniform permutation of their IDs. Each probe supplies both keys at that ID for every request considered. Use the fixed tie priority. For a request $u$ let $X_m(u)$ count discordances induced by the first $m$ IDs. The unrestricted count $X_{64}$ exceeds 504 exactly when $\tau<1/2$.

Use any fixed nested chain $\mathcal A$ of request sets, possibly uncountable. For example include every validation weight on all four rays from the equal-weight center out to radius $r$, using the same $r$ for all rays. For $32\le m\le64$ use
$$
 h_m=\max\left\{
 \left\lfloor48\binom m2/496\right\rfloor,\ 
 \binom m2-1512,\
 \left\lfloor183\binom m2/1540\right\rfloor\ \text{when }m\ge56
 \right\}.
$$
Approve any $A\in\mathcal A$ if $X_m(u)\le h_m$ for every $u\in A$. A verified upper bound suffices. Treat invalid inputs as abstentions. Use the largest approved range so far, retaining the order guarantee for that entire range, and optionally continue probing to enlarge it. Do not alter the permutation or candidate pool after seeing the pilot. The [measurement](../../plans/optional-radius.md) checks multiples of four through 60. At 60 the deterministic threshold 258 uses only the number of pairs left unobserved.

## Why optional inspection is allowed

First fix **one** bad request. The inversion graph on 64 vertices has at least 505 edges. Set $S_m$ equal to the first $m$ IDs as an unordered set. For a starting size $b$ and radius $r$ let $Z=(r-X_b)_+$. Given the sequence of sets $S_m,S_{m+1},\ldots,S_{64}$ with $m\ge b$, the $b$-set is uniform inside $S_m$. Thus
$$
 M_m=\mathbb E[Z\mid S_m,\ldots,S_{64}]
 \ \ge\ (r-\tbinom b2 X_m/\tbinom m2)_+ .
$$
The inequality is Jensen's, using uniform inclusion of each pair. For any $h<r$, let $E_m$ be the event that $m$ is the **last** size with $M_m\ge r-h$. It is measurable given precisely that sequence of sets. Consequently
$$
 (r-h)\Pr(\exists m\ge b:M_m\ge r-h)
 \le\sum_m\mathbb E[M_m\mathbf1_{E_m}]
 =\sum_m\mathbb E[Z\mathbf1_{E_m}]
 \le\mathbb E Z .
$$
This is the reverse-martingale maximal inequality in finite form. See [Manole and Ramdas](https://arxiv.org/abs/2103.09267) for the general use of exchangeable filtrations in sequential convex bounds. We need no independence assumption on the pair indicators.

The [graph shift argument](pilot_kendall.md#an-upper-bound-on-subgraphs-with-few-inversions) bounds the sum of $Z$ over all $b$-subsets by an integer $H(64,505,b,r)$. Removing edges down to 505 can only increase every hinge. With $b,r,h$ equal to $(32,61,48)$ and $(56,195,183)$ the sum of the two maximal bounds is
$$
 \frac{1185067062696872321}{13\binom{64}{32}}
 +\frac{13682550}{12\binom{64}{56}} < \frac1{20}.
$$
The remaining threshold is sound deterministically, since at most $2016-\binom m2$ pairs remain. This proves the simultaneous guarantee over probe counts.

For a nested chain, project each set to the set of **inversion graphs** it contains. These finite sets are still nested. If there is any bad set there is a smallest bad image, even when there is no smallest bad radius. Choose one bad graph from that image. Passing any bad family member at any size implies passing this fixed graph at that size. The preceding bound therefore applies unchanged. This argument needs no continuity of ordering at ties. It also explains why the user may choose a subrequest inside the approved range after approval.

**A boundary.** Fix the head order $1,\ldots,64$. Offer every 32-subset $S$ its own alternative full order that puts $S$ in head order first, then its complement in reverse. If all 496 pairs in the complement and at least nine cross pairs disagree, this is bad. To ensure a bad alternative for *each* $S$ we can put the complement first instead when that yields more cross disagreements. The larger of the two cross counts is at least 512. Choosing only the request indexed by the actually probed $S$ gives zero sampled inversions and a bad full order with certainty. These singleton families are not nested. In the abstract oracle such keys can even be realized by one coordinate per request in a linear score. This example makes no dimension-four claim.

### What more information inside the pilot can buy

Any checked lower bound on $M_m$ can replace the Jensen test in that branch. For instance choose a few marked vertices of $S_m$, stratify the $b$-subset by exactly which of these it contains and apply Jensen separately to each stratum. Inside a stratum the edge expectation uses just the marked induced edges and the one- and two-vertex inclusion probabilities on the unmarked graph. The marks can be chosen using the sample since even the **best** of the resulting lower bounds stays below $M_m$. This variant is outside the registered comparison.

At $m=55$ let three vertices be adjacent to every other vertex, including one another, with no other edges. The two orders can realize this by moving the last three to the beginning reversed. Then $X_m=159>143$. Mark these three. Conditional on $j$ marked inclusions, $X_{32}=j(63-j)/2$. The conditional mean of $(61-X_{32})_+$ is exactly $31901/2385>13$. Thus the stronger test passes while the count test refuses. Its extra arithmetic can be exponential in the number of marks.

### Exact boundary, tie handling and work

For the four-ray application the [pair-event sweep](query-paths.md) sorts the rational crossing times. For each time test the value at the point and then on its open right interval if one exists. Stop the prefix at the first excessive count, keeping the endpoint only if it was itself acceptable. If an isolated tie is bad, failing to test it would certify too large an interval. Take the shortest of the four ranges and intersect their endpoint conventions. Store empty, a closed singleton and an open interval end distinctly.

For $m$ IDs and $P$ rays, this pilot uses $O(Pm^2\log(m+1))$ arithmetic from scratch, per stage, and $O(m^2)$ scratch by processing one ray at a time. Saved crossing data can reduce the repeated arithmetic. Include acquiring and checking the exact coefficients, the permutation and norm checks. A pass costs $m$ full candidates with both keys plus $64-m$ heads. A failure completing the full scoring costs all 64 full candidates. Four full queries are common to these comparisons. Sampling and contraction require the fixed-order assumption. Validation of the diagnostic against the remaining full keys is a separate measurement cost. The combinatorial constants are calculated offline. The [replay](optional_bound.py) uses exact integers and small permutation tests.
