# Fixed-panel risk for three rankings and a centered update

Independent AI review at revision 8e0069e1566e73d77940a5c363b619a09b0ceaa7. The all-risk cap-63 curve holds for the stated real gradient oracle. The three-depth Kendall policy has wrong-assurance probability at most **4.812213%** per fixed model, panel and query. The separate direction gate can assure a panel whose full-selected centered update is zero. [Pinned inputs](inputs.sha256) · [Boundary argument](../boundary-game/review.md) · [Transfer plan](../../plans/transfer.md)

## Centered direction

Let $S$ and $F$ be the head and full top 16 of 64. On each panel with undefined centered cosine or cosine below $4/5$, assurance probability must be at most $\alpha$. Coverage is the infimum of assurance probabilities on panels with $S=F$ and $D_S\ne0$. Probes return a fixed row exactly. The query, projected heads, positive full norms and logits are public. The rankings have defined keys and a fixed tie priority. The converse allows 64 hidden residual coordinates in addition to the displayed ones. [Oracle](../../../tc-overnight/t/theory/direction-cap.md) · [Undefined-update argument](../undefined/review.md)

| Maximum full rows before assurance | Optimal worst-case coverage | At risk $1/20$ |
| --- | --- | --- |
| 0 through 62 | $\alpha$ | $1/20$ |
| 63 | $\alpha+\min\{47\alpha/96,(1-\alpha)/64\}$ | $83/1280$ |
| 64 | $1$ | $1$ |

At 63 the branches meet at $\alpha=3/97$, with coverage $143/3104$. Risk $1/100$ gives $143/9600$. At risk zero the curve stays zero until 64 rows. At risk one every cap gives one. Unit coverage on undefined perfect panels themselves conflicts with assigning them risk below one. A refusal can complete the full order at 64 cumulative candidate reads with reuse.

For attainment write $y_i=(\mathbf1_{i\in S}-1/4)g_i$ and $d=\sum_i y_i$. The omission certificates $\|d-y_j\|^2-\|y_j\|^2$ sum to $62\|d\|^2$. Every defined perfect panel has a certificate and every zero panel has none. Set $t=\min\{47\alpha/96,(1-\alpha)/64\}$. Allocate joint omission-and-assurance mass $\alpha/48$ to each outsider on clean uncertified views, zero to each insider, and add $t$ to each certified mass. The larger masses total at most one. Distribute the remaining omission probability arbitrarily and use the corresponding conditional assurance coins on clean views. Skip labels of zero sampling probability. On a nonperfect panel only the two endpoints of a fixed cross inversion can hide it. Their combined mass is at most $2t+\alpha/48\le\alpha$.

For the converse the reference Gram annihilates the all-ones vector. The marked perturbation has total sum one before scaling, regular row sums $1/2$ and exceptional row sum $(3-64)/2$. The Schur complement gives positive definiteness. On 62 rows one can extend the restricted perturbation to a symmetric zero-diagonal, zero-row-sum matrix by splitting each visible deficit between the missing rows. With 63 rows that extension exists for every ordinary omission. Translating the compactly supported Gram density makes these visible laws arbitrarily close. Common Haar orientation preserves the comparison for coordinate replies because all realizations of a fixed visible Gram lie on one orthogonal orbit. Padding early stops makes each terminal-subset event measurable from its own rows and seed. Through 62 probes the zero-panel law therefore bounds coverage by $\alpha$, attained by a private coin. At 63 the omitted label is chosen after at most 62 replies. Averaging over the exceptional label gives the upper bound $\alpha+(1-\alpha)/64$. Full probing can test set identity and nonvanishing exactly.

### Independent check of the small-risk branch

Write $n=48$, $k=16$, $\mu$ for the insider mean and $c=n(1-\delta)/k$. The outsider mean is $(1-\delta)\mu$. If $x$ is the marked insider score and $y$ the largest outsider score, the switch sends them to $y,(1+c)y-cx$. In an ordered score chamber let $g_l>0$ be the ascending adjacent gaps. The mean constraint fixes the additive offset. The slice $0<\mu<1/8$ becomes the simplex $\sum_l A_l g_l<\delta/8$, with $A_l=l/n$ for $l\le n$ and $A_l=(n+k-l)/k$ thereafter. For a marked outsider of ascending rank $a$, reversing the switch raises $\mu$ by $\sum_{l=a}^n g_l/(kc)$. The fraction of this chamber with a preimage is therefore $R_a=\prod_{l=a}^n l/(l+u)$, where $u=\delta/(1-\delta)$. The identity $(a+u)R_a=aR_{a+1}$, with $R_{n+1}=1$, telescopes to $\sum_a R_a=n(1-\delta)$. For four outsiders at $\delta=1/2$ the fractions are $1/5,2/5,3/5,4/5$.

The inverse recovers the marked insider as the lowest output insider. Eliminating an unaffected outsider gives a linear chart on the hyperplane. The two changed coordinates have determinant $c$ there. The output density relative to uniform tables with a uniform outsider mark is $n/(kc)$ on an image of mass $1-\delta$, giving total variation exactly $\delta$. At fixed $\delta$, translating the two scores to make the joined inversion strict has vanishing cost. The gap to the second-highest outsider is positive almost surely.

The two base Grams have the same diagonal on their 62 common rows. A two-row extension cancels their difference on that overlap and has norm $O(\delta+\tau)$ for strict-switch size $\tau$. The all-regular perturbed Gram has eigenvalue $\varepsilon$ along the all-ones vector and a uniform gap on its complement. Taking $\delta=\varepsilon^3$, $\tau\le\delta$ keeps the joined Gram positive definite with the required norms. Its two marked observations agree with the perfect laws up to translation of the residual density. Its centered squared length is $64\varepsilon+O(\delta+\tau)$, its dot with either exchanged row is $O(\varepsilon)$, and the exchange length stays bounded below. The resulting absolute cosine tends to zero. The independent exact check uses six rows, eight choices of crossing labels and a nonzero zero-row-sum perturbation. All eight joins have absolute cosine below $1/10$. [Checker](check.py) · [Transcript](check.txt)

The two exceptional omission-and-assurance events are disjoint on the joined bad panel. Their probabilities sum to at most $\alpha+o(1)$. Averaging the perfect-panel inequalities gives $2p\le(2-1/48)\mathbb E R+\alpha+o(1)$, where $R\le\alpha$ is release on the zero law. This yields the first branch. The limits allow strict head and full rankings and two unequal norm values approaching equality. A prescribed norm separation or smaller fixed residual dimension changes the domain.

Equal mean norms inside and outside imply a positive query projection on a perfect panel with nonconstant full scores, by taking two positively weighted score means. Under that promise the cap-63 curve with ties is $63\alpha/64+\min(\alpha,1/64)$. If the proposed set is the tie-default set, a nonperfect panel with a constant observed sample has a sole outlier. Only omitting that outlier can hide its inversions. A nonconstant perfect panel has at least 63 nonconstant views. This justifies the separate risk allocations for tied observations. With defined perfect directions promised, the minimum cap for unit coverage at risk $1/20$ is 62. [Common-norm proof and scope](../undefined/review.md)

## Kendall risk and the implemented cutoffs

Kendall $\tau=1-m/1008$ on 64 fixed total keys, so the first failing inversion count is 505. Deleting surplus edges increases the lower-tail hinge. Shifting two neighborhoods to their union and intersection preserves the sum of the two induced counts for paired subsets and increases their spread. Convexity gives an upper bound using shifted graphs. Such a graph has an isolated last vertex or a universal first vertex. Removing it splits the hinge sum by whether it was sampled. Including a universal vertex reduces the radius by $j-1$ on a size-$j$ sample. The recursive terms may each take their own upper bound. [Hinge proof](../../../tc-overnight/t/theory/pilot_kendall.md) · [C++ calculation](../../probes/multi_hinge.cpp)

The C++ ranges retain each predecessor. Removing a universal vertex decreases the edge count by $i-1$, exactly the difference in successive maximum edge counts. The bases cover zero edges, samples of zero or one, and sampling every row. Each entry is at most $126\binom{64}{32}$. Even multiplying by another 126 for threshold comparisons fits in 75 bits. The independent integer replay packed values by edge count, tested all 1,024 five-vertex graphs, and reproduced all 127 full-size hinge sums. Solving for the cutoff at each radius reproduced the six reported optima within radii 1 through 126. [Stored sums](../../probes/multi_hinge.txt) · [Replay](check.py)

| Proxy | Accept through | Hinge radius | Upper bound on a bad proxy passing |
| --- | --- | --- | --- |
| Head | 25 | 31 | 0.00873133 |
| Last two attention groups and head | 40 | 60 | 0.03065948 |
| Last third of blocks, final norm and head | 25 | 31 | 0.00873133 |

The decimals round up. Each bound divides the hinge sum by $\binom{64}{32}(r-t)$, since a passing sample contributes at least $r-t$. Selecting a wrong proxy requires at least one bad proxy to pass. The exact sum is $1992989221776493/41415234823561368<1/20$. The code selects the first passing proxy on one common uniform sample of 32 distinct IDs and returns full on refusal. The separate attention pilot uses cutoff 48. The replay exercised each cutoff at equality and one higher, fixed-ID ties, both model depth mappings, and all 34 stored Kendall permutations. [Decision code](../../selection/transfer_policy.py) · [Priority generator](../../selection/transfer_draws.py)

The guarantee requires a model, panel, query and four defined total orders fixed before the draw. Subset scoring and completion must induce their restrictions with the same tie priority. A simultaneous guarantee across models or queries, retries until release, and error conditional on release each need separate analysis. The timed entry point uses the same decision routine, reads 32 full candidates on release and completes 64 on fallback. Its receipt checker compares rankings and sampled restrictions. This audit verified the scalar decisions and source paths. Model-dependent key agreement, empirical transfer and elapsed savings require the acquired receipts. [Timed entry point](../../selection/transfer_clock.py) · [Receipt checker](../../selection/verify_transfer.py)

### A zero reference update can pass the separate direction gate

Use query $(1,0,0)$, head projection onto the first two coordinates, and two row types $A=(1,0,1)$, $B=(1,1,0)$. Give IDs 0 through 14 type $A$, ID 15 type $B$, IDs 16 through 60 type $A$, and the last three type $B$. The full scores tie, so $F$ is the first 16. The frequency of $A$ inside and outside is $15/16$, hence $D_F=0$. The head drops ID 15 for 16, giving $D_S=A-B=(0,-1,1)$ with a nonzero visible projection. The head and full orders have just 45 inversions.

The 16-insider, 46-outsider direction gate passes exactly when the omission includes ID 15. That is 47 of 1,128 equally likely omissions, or $1/24$. The scalar decision routines count the undefined cosine as a failed target and these releases as wrong. This meets the per-panel risk cap. The held-out plan's sentence about undefined norms needs qualification if read as a categorical veto whenever $D_F=0$. The three-depth policy issues a Kendall assurance only. Whether a cheap observation of the full-selected update can enforce a categorical veto is a separate question. The deterministic individual-cutoff criterion for T remains open. [Held-out plan](../../plans/heldout.md) · [Direction decision](../../selection/policy.py) · [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)

## Replay

From the repository root run

~~~sh
set -e
set -o pipefail
review=artifacts/tc-followup/reviews/risk
source_bundle=artifacts/tc-followup/reviews/boundary-game
shasum -a 256 -c "$review/inputs.sha256"
(cd "$source_bundle" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$source_bundle/check.py" | cmp - "$source_bundle/check.txt"
python3.11 -B "$review/check.py" | cmp - "$review/check.txt"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
~~~

Both transcripts matched under Python 3.11.15 with assertions enabled. The distributional limit and adaptive upper bounds were checked analytically.
