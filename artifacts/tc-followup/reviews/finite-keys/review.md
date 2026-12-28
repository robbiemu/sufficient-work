# Finite numerical probes for top-set and direction assurance

The [moving-cutoff proof](../../probes/finite-keys.md) establishes the advertised caps for adaptive probes. With 16 insiders, 48 outsiders, unit coverage of each perfect panel and false assurance probability at most $1/20$ on each fixed failing panel, 31 full probes are necessary and sufficient for 12 hits. Exact set identity and each of the centered and raw $4/5$ cosine targets require 62. The proof works with 1,064 possible full scores for recall and 76 for the other targets. It gives the tester the head, query, candidate IDs and unit norms. A probe may reveal the whole gradient.

This internal audit reproduced the [source checker](../../probes/check_finite.py) at the requested digests. The [independent checker](check.py) enumerates actual assignments to labels, checks the endpoint arithmetic and encloses all single exchanges using exact coordinate intervals. A new argument below lowers the sufficient alphabet sizes to **234 and 70**. It also gives lower limits of 74 and 66 on the alphabet sizes that could enforce these caps when the possible scores are known and each panel has distinct scores. These new bounds await a separate review.

## Coupling with observable labels and magnitudes

Number the steps $1,\ldots,L$. On a perfect panel $P_j$, each insider uses the level of its next mark and each outsider uses the level of its last earlier mark. Marks have independent ordered uniform draws in each stratum and step. The low and high reserve levels receive independent permutations. The bad panel $B_j$ takes its insiders from $P_j$ and outsiders from $P_{j+1}$. Its central $r$ insiders lose to precisely the marked $r$ outsiders among the candidates crossing the cutoff.

The marked outsiders at step $j$ are independent of the **entire** $P_j$. Changing their replies turns $P_j$ into $B_j$. The marked insiders are independent of the entire $P_{j+1}$ and changing them gives $B_j$. Fixing the private seed, an assurance transcript avoiding a given change on either side is identical on the coupled panel, including its choice of IDs. The statement works in both directions. Pad early stops with unused IDs and keep the original decision. Paths committed to fallback can stop at the cap. Write $\mu_{j,s}$ for assurance mass at split $s,b-s$ on $P_j$. With
$$
x_s=\binom{k-s}{r}/\binom{k}{r},\qquad y_s=\binom{n-b+s}{r}/\binom nr,
$$
the assurance masses on $B_j$ that miss the insider marks and outsider marks are exactly $x_s\mu_{j+1,s}$ and $y_s\mu_{j,s}$, respectively.

For the intersection, fix $j$ and condition on both sorted score lists on $B_j$. Relabeling either stratum preserves this conditional law. Since the scores in a panel are distinct, the product of the two permutation groups acts transitively on all labeled assignments with these lists. Each of the $k!n!$ assignments has the same probability. This symmetry is for the underlying scores. A gradient reply may depend on the ID as well as the score.

An adaptive unseen-ID request therefore draws the next value from a uniformly shuffled stack in the requested stratum. That statement also follows by deferred assignment of scores to the requested labels. Pre-shuffle the ordinary values in each stratum, independently shuffle its marks and independently choose their insertion positions. On the ordinary stacks alone, retain the output and split on completed paths and discard paths that exhaust an ordinary stack. For each completed ordinary path the split and all ID choices are fixed before insertions. The probability the insertions miss the two prefixes of that path is $x_sy_s$. Every genuine run missing both sets of marks comes from such a completed path. Thus the intersection is exactly $x_sy_sz_{j,s}$, where $z_{j,s}$ is the ordinary simulation's assurance mass and $\sum_s z_{j,s}\le1$. Averaging over the sorted lists preserves the identity. It needs only row-local replies and independent private randomness.

For a small failure of conditioning on the split itself, give two insiders levels $10,30$ and two outsiders levels $0,20$, uniformly permuted within strata. Probe an insider first. Switch to an outsider if its value is 10 and otherwise probe the other insider. On the observed split $1+1$, the first mark has already been hit. The probability of missing both is zero although the fixed-split product is $1/4$. Our [transcript](check.txt) also checks both neighboring event identities and the intersection against labeled panels on all 432 chains with $k=2,n=3,r=1,L=2$ and all 1,728 with $r=2$. It includes metric-dependent ID choices, early decisions and stack exhaustion.

## The endpoint loss and the matching upper rules

On averaging over steps, both neighbor sums contain $\mu_s=L^{-1}\sum_{j=2}^L\mu_{j,s}$. The missing endpoints are different. The common interior therefore has total mass at least $(L-1)p/L$ if perfect coverage is at least $p$, including $L=1$ where it is zero. With $M_s=\max(x_s,y_s)$ the two available lower bounds per split are $M_s\mu_s$ and $(x_s+y_s)\mu_s-z_sx_sy_s$. Set $A=\min_s(x_s+y_s)$. For $M_s<A$, the weight $(A-M_s)/\min(x_s,y_s)$ on the second bound is in $(0,1]$ and incurs a debit of $z_sM_s(A-M_s)$. For the other splits the first bound suffices. The debits add to at most $\max_s M_s(A-M_s)_+$ because $\sum_sz_s\le1$. A maximum over fixed bad panels dominates this average.

| Initial cap | $r$ | $L$ | Lower bound on worst bad risk at unit coverage | Next split and upper risk |
|---:|---:|---:|---:|---:|
| 30 | 5 | 100 | $62149297/1240574400>1/20$ | $9+22$, $1683/39104$ |
| 61 | 1 | 6 | $5/96>1/20$ | $16+46$, $1/24$ |

The source's coarser first-row value $2422406483/48382401600$ also exceeds $1/20$. For the second row every feasible split has $M_s\ge1/16=A$. At the next cap, independent uniform strata samples assure when no sampled outsider beats a sampled insider. Every failed rank target contains $r$ displaced insiders and $r$ winning outsiders, with each of the latter above every one of the former. Sampling at least one from each group exposes a crossing. The single-exchange construction supplies failures for each direction target. For the matching upper rule, every direction failure must require an exchange. The nonvanishing promise on perfect panels matters here.

## New finite bounds from keeping the individual edges

Assume unit perfect coverage. Put $X_j=\sum_s x_s\mu_{j,s}$. For each edge, weight the event of missing insider marks by one and its outsider counterpart by $q_s=\min(1,\eta/(x_sy_s))$, using one if the product vanishes. The union bounds the sum of these weighted events after subtracting the weighted intersection. The preceding stack identity caps that subtraction by $\eta\sum_s z_{j,s}\le\eta$. Thus for the bad assurance probability $R_j$ at any one edge,
$$
R_j\ \ge\ X_{j+1}+\sum_s v_s(\eta)\mu_{j,s}-\eta,\qquad
v_s(\eta)=
\begin{cases}
\min(y_s,\eta/x_s),&x_s>0,\\
y_s,&x_s=0 .
\end{cases}
$$
The parameters can vary by edge. They enter only the lower-bound argument.

For $r=1,b=61$, $y_s=1/16-x_s/3$, $x_s\le3/16$ and $x_sy_s\le1/384$. Take $\eta=1/384$ so that $v_s=y_s$. Three successive inequalities with weights $1,3,9$ give
$$
\frac{R_1+3R_2+9R_3}{13}
\ \ge\ \frac1{16}-\frac1{384}+\frac{9X_4-X_1/3}{13}
\ \ge\ \frac{275}{4992}>\frac1{20}.
$$
The interior terms cancel. The same moving-cutoff construction now uses $64+2\cdot3=70$ levels.

For $r=5,b=30$, suppose every edge risk were at most $1/20$. Starting from $X_1\le1$, any known bound $X_j\le U$ gives
$$
X_{j+1}\le\frac1{20}+\eta-
\min\left\{\sum_s v_s(\eta)w_s:
 w_s\ge0,\ \sum_s w_s=1,\ \sum_s x_s w_s\le U\right\}.
$$
The minimum is attained at a single split or a mixture of two splits saturating the last constraint. Indeed a feasible point with three positive entries has a two-sided perturbation preserving the sum and first moment. If the inequality is slack, two entries already allow such a perturbation preserving the sum. Checking singletons and all pairs with mean $U$ therefore proves each step using rational arithmetic.

The 17 successive values of $40000\eta$ are listed in edge order.

~~~
0 61 41 41 35 35 25 25 25 25 25 25 24 24 24 19 12
~~~

Each entry below bounds $10^6X_j$ after rounding **up** to an integer, starting from $j=1$.

~~~
1000000 50000 25065 18254 15114 13648 12888 12280 11620
10901 10118 9265 8335 7320 6207 4987 3557 -579
~~~

The final negative bound contradicts $X_{18}\ge0$. The family uses $64+2\cdot5\cdot17=234$ levels. Both smaller supports use prefixes of the source's dyadic grid, so the same gradient decoder works without changing any public head feature. These sizes suffice. The recurrence leaves open whether fewer levels suffice.

### When knowing the alphabet helps

Let the known alphabet consist of $64+d$ ordered levels, indexed from 1 at the bottom. An insider with index at most 48 cannot be a winner. An outsider with index above $48+d$ must be a winner. Each observation alone certifies an exchange. Of $r$ displaced insiders and $r$ winning outsiders, at most $d$ combined can have indices in the ambiguous interval $49,\ldots,48+d$. All other members of these groups can be recognized individually. This uses distinct scores.

For $r=5,d\le9$, at least one of the ten candidates is recognizable. Sample $s=8$ insiders and $t=22$ outsiders. Assure only if the sample contains neither such an individual witness nor an inversion. If a recognizable displaced insider exists, passing requires either missing all five displaced insiders or missing that particular insider and all five winning outsiders. Its risk is at most $x_s+(1-s/16)y_s-x_sy_s$. A recognizable outsider instead gives $(1-t/48)x_s+y_s-x_sy_s$. The larger is $911/20304<1/20$. Thus even 30 probes suffice up to 73 levels. For exact or defined-direction failure with $d\le1$, every exchange has an individual witness. A uniform sample of 61 of the 64 candidates misses a fixed witness with probability $3/64<1/20$. Perfect panels always pass both rules. The resulting intervals for the least sufficient adversarial alphabet are $[74,234]$ for recall and $[66,70]$ for exact set identity and each direction target under these assumptions.

## Gradient, classifier and binary32 arithmetic

With $a_i=\mathbf{1}_{i\le16}/128+i2^{-22}$, the head cosine is a strictly increasing function of $a_i$. The query norm is $5/4$. Its inner product with a row is $3a_i/4+b_i=5\tau_i/4$. The integer residual construction completes every row to squared norm one. In units of $2^{-24}$ the leftover after taking the integer square root is less than $2^{25}$. Each base-four digit uses three coordinates for its two bits and the remaining high bit uses one, giving 37 extra coordinates. All coordinates, the full score and the doubled classifier features are exactly representable in binary32. The head cosines need only have a strict order.

The signed orthogonal coordinates in the two strata each sum to zero before perturbation. Each residual vector differs from its signed basis vector by less than $1/2000$. For the insider sum the total absolute coefficient is 16 raw or 24 centered. Both have second coordinate above $9/100$. A single exchange changes the ideal residual sum by a vector of length $\sqrt2$ and leaves total absolute coefficient at most 24. These estimates bound the cosine using Cauchy–Schwarz on the visible and residual blocks. For every fixed distinct-score panel the full-set centered update also has positive projection on the query, since its mean full score is strictly above the pool mean and candidate norms agree.

As an independent numerical bound, the checker takes the exact coordinate range for each ID over all 1,064 levels and forms boxes for the original and exchanged sums. It uses the minimum squared norm in each box and endpoint interval products for the dot. This allows independent row levels and even permits incompatible coordinate extrema, both safe enlargements. Across all 768 swaps, the upward-rounded absolute cosine bounds are **0.136665 raw and 0.080568 centered**. The binary classifier realizes the displayed gradients since the zero logit's logistic derivative for label zero is $1/2$, the readout derivative is $2h$, and the body derivative is $2M^\top e_1$. At $\theta=0$ a trainable input table would receive zero gradient. Its individual values vary with the inputs and access to one counts as a full probe.

Exact entries and exact mathematical cosines do not specify a library's reduction. At ID 1 and level 1, rounding each square and addition to binary32 in the displayed coordinate order yields squared norm with bits **3f7fffff**. The reverse order yields **3f800000**. Under the explicit normalization in the checker the returned score words are **34800001** and **34800000**, respectively. The latter is the exact key $2^{-22}$. This is a concrete boundary for exporting the conclusion to a rounded scorer.

## Relation to the draft and the research question

At draft revision **8e0069e1566e73d77940a5c363b619a09b0ceaa7**, the numerical converses for the complete curves pass through an infinite score domain. The finite result proves the unit-coverage thresholds. It supplies neither the draft's exact $3/40$ direction coverage at cap 32 on a finite alphabet nor all its variable-budget statements. Counting undefined perfect directions as failures changes the coverage question. For the constructed strict-score, common-unit-norm panels the displayed direction comparisons exist. [Draft minimax theorem](../../../tc-overnight/t/theory/minimax.md) · [Draft direction theorem](../../../tc-overnight/t/theory/direction-cap.md) · [Undefined-direction review](../undefined/review.md)

As framed in the repository's report, LESSER §6 asks when output-layer gradients preserve rankings or directions before selection. This result limits a universal candidate-probe diagnostic after head scoring. It establishes no incidence on pretrained checkpoints, causes of agreement in a trained model, elapsed savings or training outcomes. An algorithm supplied the hidden tables has additional information. The T settlement criterion requires deterministic individual cutoff decisions, exact evaluation of ambiguous examples and a savings count. The present targets permit per-panel false assurance on a set or direction. This audit used the local report for the LESSER framing and made no external source or model calls. [Selection report](../../../tc-overnight/reports/selection.md) · [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)

## Replay

Run these commands from the repository root in a shell supporting pipefail. The source replay and the new checker used Python 3.11.15, its standard library and enabled assertions. The equality for arbitrary adaptive policies is analytical. The finite enumerations test its individual mechanisms.

~~~sh
set -e
set -o pipefail
bundle=artifacts/tc-followup/reviews/finite-keys
source_dir=artifacts/tc-followup/probes
shasum -a 256 -c "$bundle/inputs.sha256"
python3.11 -B "$source_dir/check_finite.py" | cmp - "$bundle/source-replay.txt"
cmp "$source_dir/check_finite.txt" "$bundle/source-replay.txt"
python3.11 -B "$bundle/check.py" | cmp - "$bundle/check.txt"
(cd "$bundle" && shasum -a 256 -c SHA256SUMS)
~~~
