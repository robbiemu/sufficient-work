# Before scoring the unsampled heads, what can a pilot guarantee?

A candidate probe supplies its head and full score together. Neither score of any other candidate is supplied. For the 64-candidate, 16-winner problem at 5% risk on each bad panel, the following are the **minimum** worst-case probe caps for probability-one approval on every panel of the promised kind.

| Required when approving | All identical orders must pass | All identical top sets must pass |
|---|---:|---:|
| Kendall $\tau\ge1/2$ | 17 | impossible |
| At least 12 of 16 hits | 33 | 60 |
| Exactly the same 16 IDs | 63 | 64 |
| Raw or centered update cosine at least $0.8$ | 63 | 64 |

The last row assumes the two directions being compared are defined. It holds for either test and for their conjunction. These counts concern worst cases. The perfect orders in the first column can be rare. The second Kendall requirement is impossible because reversing the order inside each of the two strata can violate it while preserving the set.

This result addresses the **pre-ranking** version of [LESSER §6](https://arxiv.org/html/2610.03702v1#S6). With a complete tentative head ranking available, [the recall game](minimax.md) and [the update game](direction-cap.md) have different prices. In particular, one can then use 31 probes for the perfect-set recall promise in the rightmost column, or 62 for either direction. No thresholds from this result were used in the [prospective experiment](../../plans/training.md).

## Information and an extension principle

There are $N\ge2$ candidate IDs. A panel fixes two total orders H and F before the pilot randomness. Ties use the same ID priority as direct scoring. An adaptive rule probes up to $b$ distinct IDs and then approves H for a stated target or abstains. It may finish scoring the unprobed heads **after** approving. On abstention it may finish the full ranking using its probe results. A complete validation query is available. There is no information about an unprobed row beyond its ID and the public assumptions. Risk is the supremum of approval probabilities over fixed bad panels. The conditional error fraction among approvals can be one.

For the rank guarantees any pair of strict orders can occur, and any observed restriction can be realized inside the same numerical domains. For instance take a query $(1,0,1,0)/\sqrt2$, project to the first two coordinates for H and use unit candidates
$$
 (a,\sqrt{1-a^2},2f-a,\sqrt{1-(2f-a)^2})/\sqrt2,
 \qquad 0<a<1/4,\quad 1/4<f<3/8.
$$
Their two cosines are exactly $a,f$. Thus even complete gradient replies and known unit norms fit the lower bounds. This is a statement about an oracle giving these replies. A network allowing additional operations on the unseen rows changes the problem.

**Rule.** Draw a uniform $b$-subset. Approve exactly when its pair of rankings extends to a pair in the promise class by inserting the other IDs. The promise and target depend only on the relative permutation. Under the requirement of probability-one approval on every promised panel, the minimum possible risk is exactly
$$
 \max_{W\text{ bad}}
 \Pr\{\text{a uniform restriction of } W\text{ to } b
       \text{ IDs extends to the promise}\}. \tag{1}
$$

**Proof.** This rule gives the upper bound. Fix a bad pair of strict orders. Assign distinct numerical values in the two open intervals above, and relabel the paired vectors by a uniformly random permutation. Pad any adaptive rule to $b$ probes, ignoring the extra replies. Conditional on any seed, the ordered list of underlying positions it discovers is uniform without replacement, since the unqueried positions remain uniformly assigned. If a terminal history extends to the promise, choose unobserved scores for one such extension inside the same open intervals, preserving every observed vector. This can be done even when inserting between adjacent sampled positions. Abstention on that history has probability zero by the promise. Only finitely many ordered ID lists and assignments occur for this fixed pair of scored orders and its relabelings, so the exceptional seeds still have probability zero. At least one fixed relabeling therefore costs the stated risk. The adversary never sees the pilot randomness.

This reasoning also holds for pure comparison access. It does not require the numeric domains to describe the whole model, only that the hard panels and extensions are available. The upper rules use fixed total comparisons, so allow ties.

## Promise of identical orders

A sample extends iff its two restricted orders agree. Call such a sample clean.

**Kendall.** Let $M=\binom N2$ and take $K$ to be the first forbidden number of discordant pairs, $1\le K\le M$. Write $M-K=\binom a2+c$ with $0\le c<a$. For $b\ge2$ the exact risk in (1) is
$$
 q_b=\frac{\binom ab+\binom c{b-1}}{\binom Nb}. \tag{2}
$$
For $b=0,1$ it is one. Binomial coefficients outside the available range are zero.

A clean sample is a clique in the graph of concordant pairs. Here is a short proof of the clique form of the Kruskal–Katona bound. With at most $\binom a2+c$ edges we may add edges up to that number. Induct on edges, with zero immediate. Take a minimum-degree nonisolated vertex of degree $d$. Then $1\le d\le a-1$ since minimum positive degree $a$ requires at least $\binom{a+1}2$ edges. At most $\binom d{b-1}$ cliques use the vertex. If $d\le c$ the induction bound on deletion gives the result by
$\binom{c-d}{b-1}+\binom d{b-1}\le\binom c{b-1}$.
Otherwise the edge count remaining is $\binom{a-1}2+(a-1+c-d)$. Use
$$
 \binom{a-1+c-d}{b-1}+\binom d{b-1}
 \le \binom{a-1}{b-1}+\binom c{b-1}
$$
by discrete convexity between $c$ and $a-1$. Pascal's identity gives (2).

This extremal graph really is available to two rankings. Take H increasing on $1,\ldots,N$. Start F with $N,\ldots,a+2$, then $1,\ldots,c$, then $a+1$, then $c+1,\ldots,a$. The concordances are the $a$-clique and the $c$ edges from the extra vertex into it. For $N=64$ and $\tau=1-2K_{\rm observed}/2016$, a miss begins at $K=505$. Thus $a=55,c=26$, and the risks at 16, 17 and 32 probes are about 0.060896, 0.049478 and 0.001018. The prospective [uniform-32 test](../../plans/selection-supplement.md#two-more-single-task-kendall-gates) permits nonclean samples by a different bound.

**Top sets.** Let $k$ be the selection size, $n=N-k$ and $1\le r\le\min(k,n)$ the first bad number of misses. Every bad pair has two disjoint marked groups of size $r$, one of lost H winners and one of new F winners. Every cross pair is inverted. Thus
$$
 q_b=\frac{2\binom{N-r}{b}-\binom{N-2r}{b}}{\binom Nb} . \tag{3}
$$
This is an upper bound by missing one marked group. It is exact by exchanging the last $r$ H winners with the next $r$ rows as intact blocks. For $r=5$ the risks at 32 and 33 are $4966021/94776066$ and $169551/3829336$. With $r=1$ this also solves the exact-order problem by an adjacent swap. At 62 and 63 probes the risks are $125/2016$ and $1/32$.

## Promise on the hits alone

More generally require approval on every pair with at most $g$ misses, $0\le g<r$. In a $b$-row sample write $H_s,F_s$ for its first $s$ IDs on the two lists and put $d_s=s-|H_s\cap F_s|$. For $u=N-b$ the smallest possible number of full-panel misses is exactly
$$
 \min_{\max(0,k-u)\le s\le\min(k,b)} d_s. \tag{4}
$$
Indeed if an extension selects $s_1,s_2$ sampled rows, put $s=\max(s_1,s_2)$. Its selected intersection has size at most $k-s+|H_s\cap F_s|$. Conversely insert the **same** $k-s$ unseen IDs first on both sides and all other unseen IDs last. Computing (4) needs only one scan of the restricted orders with membership flags. Approve iff this minimum is at most $g$.

**Exact risk.** Partition the $N$ IDs into groups of sizes $k-r,n-r,2r$. Draw $u$ omitted IDs uniformly. Let $a,d$ count omissions from the first two groups. The answer in (1) is
$$
 \Pr\big(u-a\ge r-g\ \text{or}\ u-d\ge r-g\big). \tag{5}
$$
Use the multivariate hypergeometric law, including a population of size zero if needed.

**Proof.** For a bad pair with $h\ge r$ misses, use the common winners, common losers and the remaining $2h$ IDs. Let omissions from the common groups be $a,d$ respectively, and let the retained counts of original H and F winners be $l_1,l_2$. The intersection of the two sample prefixes has at most
$$
 k-h-a+(s-l_1)_++(s-l_2)_+
$$
members. Every shared ID outside the original common winners must fall beyond the retained winners in at least one of those lists. Thus $d_s$ is at least $s$ minus this upper bound. This lower envelope is concave and has values $h-u+a$ at $k-u$ and $h-u+d$ at $k$, using $l_1+l_2=2k-2a-(u-a-d)$. Even if one endpoint falls outside the sample, the bound holds throughout the smaller interval of (4). Consequently the pair cannot extend if both displayed endpoint values exceed $g$. For fixed omissions, both bounds can only increase with $h$ when each additional miss removes one common winner and one common loser. Couple the group labels by these removals. It suffices to bound risk at $h=r$.

For equality take the adjacent block interchange used in (3), writing the two orders as $AXYD$ and $AYXD$ with block sizes $k-r,r,r,n-r$. On the sample, $d_s$ is zero outside the two middle blocks and, inside them, equals the least of the two retained middle sizes and the distances of the cut to the two outside ends of the middle interval. If $r-u+a\le g$, the first allowed cut in (4) is within $g$ positions of the beginning of this interval or earlier. If $r-u+d\le g$, the last allowed cut is within $g$ positions of its end or later. These claims also hold after clipping to 0 and $b$. This proves the reverse implication and (5).

For $r=5$ and $g=0,1,2,3,4$ the minimum caps are $60,61,62,63,64$. Each of those caps already has zero risk. For instance at $g=0$ omitting five rows can hide the five misses with probability $206413/544608$, but omitting only four can never do so on a bad panel. With $g=0,r=1$ even a single omission always lets the block example extend to identical top sets.

## Update directions and what a full gradient reveals

Fix $0<\rho\le1$. For any $k$-set use its mean full gradient as the raw update. For the centered update subtract the full population mean. Assume the requested directions exist for the two selected sets. Equal winners suffice for both comparisons. The lower bounds here hold even with individual full vectors, projected heads and unit candidate norms. For clarity take $k,n\ge2$, covering $16,48$.

Use the strict [one-exchange realization](direction-cap.md#a-family-where-any-one-exchange-fails-both-direction-targets). Given the intended H and an F differing only by the adjacent interchange at $k,k+1$, this panel has raw and centered cosines below $\rho$. Each ID's full score can vary freely in a common open interval without changing its head. Identical-order extensions after omitting either crossing ID preserve the observations by adjusting only omitted scores. Uniform relabeling and the finite-history argument for (1) now give the lower bound (3) with $r=1$ for the first promise. The clean-order rule attains it.

For the identical-top-set promise take the **same bad panel**. Omit even one ID. By (4)–(5) there is an extension to identical top sets with the same restricted orders. For an omitted ID we can change both head and full score. To complete the unprobed rows one may use the same displayed formula for $g$ there, with any unit $w$ in the last four coordinates, $-\delta<a<2\delta$ and $|\tau|<\delta$, $\delta=\rho/(4k)$. All square roots stay strictly positive and all fixed rows can be chosen strictly inside these intervals. The head key $a/\sqrt{a^2+\delta^2}$ is strictly increasing, while the full key is $\tau/\sqrt2$. Insert missing values in the required slots, leaving all observed full vectors untouched. The raw third coordinate is $k\delta$ for sums. The centered second-coordinate sum on the common top set is positive because the largest $k$ distinct $a$ values have mean above the population mean. Both directions are therefore defined in the extension. Probability-one approval there forces probability-one approval on the bad panel at any cap below $N$. With all rows, test set identity directly.

## Fractional coverage on identical orders

For a rank target let $q_b$ be (2) or (3). At risk $\alpha$ the **largest guaranteed approval probability on identical orders** is
$$
 \min(1,\alpha/q_b)
$$
with value 1 for $q_b=0$. Thin the uniform clean approvals to this probability. For the converse, in the comparison model draw a random relabeling and pad to $b$ probes. The order of discovery is a uniform sample of paired positions in random arrival order. Conditional on a clean sample, the relative ranking of their arrival labels is a uniform permutation, independent of which positions were drawn. Consequently a rule approving on average with probability $p$ in the identical-order case must contribute at least $p q_b$ on the adversarial pair. This argument uses *only* rank targets, with the common perfect-order promise.

For numerical keys and full vectors use the two-coordinate family above. The [homogeneous-subset argument](minimax.md#numerical-values-cannot-improve-these-uniform-guarantees-on-a-free-infinite-score-domain) works by coloring $2j$ levels for a history of length $j$. Choose two increasing injections from a countably infinite ordered set into the open intervals for $a$ and $f$. For any $2j$ levels put the first $j$ into the first map and the remaining $j$ into the second, coloring by all rounded path probabilities for all lists of distinct IDs and assignments of the two sets of levels to those IDs. Thin successively through all lengths, using the infinite Ramsey argument given there. Every restriction of a full $2N$-level assignment uses its lower levels for heads and its upper levels for full scores. Thus the limiting path masses give a comparison rule preserving all uniform closed risk and coverage inequalities. This proves the upper bound. The unrestricted real domain or the comparison model matters. With a small known numerical alphabet the upper bound need not apply.

## Charges and checks

Each proposed pilot uses $b$ candidate full evaluations returning both keys, plus the query, a sample, and ordering and testing work of $O(b\log(b+1))$. On approval finish the other $N-b$ heads. On abstention finish the other $N-b$ full evaluations. Sampling may require an additional $O(N)$ initialization. Count extraction of each head score too if a full probe does not already supply it. These are mathematical probe caps, with no speed assertion. The queries need consistent keys even when batches are regrouped. Without that property one must separately certify the comparison model or restrict to the recorded orders.

[Exact replay](prehead.py) enumerates small relative permutations and sampled restrictions, checks sharpness of the formulas and prints [the thresholds](prehead.txt). Run `python3.11 -B prehead.py` here. The numerical-domain reduction and the unbounded family are proved analytically.
