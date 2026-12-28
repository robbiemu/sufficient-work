# How much freedom does nearest-word rounding need?

A comparison map computed **before optimizing the product errors** can certify every pattern of nearest choices. In the measured two-word problem, permitting a suitable linear family of rank-one perturbations suffices for all 168 tiled projections. Restricting the affected coordinates can destroy the entire efficient frontier of the free row problem. We found 14 such projections.

[Protocol](../plans/shear.md) · [Threshold proof](../shared/theory/shear.md) · [Arithmetic hypotheses](../shared/theory/shear-bounds.md) · [Original data](shear.json) · [Support diagnosis](support.json) · [Least rank and constrained losses](linear.json)

## What a successful precheck implies

Take the [two W4 reconstructions](../shared/solver.md) of the original weights, one pair per row or tile, and the fixed A8 activations. For each allowed change $G=I+Z$ require $Z^2=0$ and $ZB=0$ on the two concatenated batches. Then $G^{-1}=I-Z$ fixes the activations. Round $AG$ to the nearer **frozen block** with ties to recipe 0. There is no scale refitting on $AG$. The transmitted words and errors remain those of the menu problem. One can choose a different change per desired pattern. There is no transform side channel. This presupposes joint knowledge of the calibrated pair.

On a fixed real linear space of allowed changes let $H_i$ be word 1 minus word 0, filled with zeros outside its block. Define $d_i$ as half the original squared-distance difference, word 1 minus word 0, and $(TZ)_i=\langle AZ,H_i\rangle$. Choose 1 exactly when $(TZ)_i>d_i$. Full row rank is necessary and sufficient to realize every pattern. A left null vector forces a constant weighted sum that cannot have both opposite requested signs. With full rank write $K=TT^*$, $h=K^{-1}d$. The exact critical Frobenius radius is
$$
 R_*=\sqrt{d^\top h}.
$$
The least-norm lift $T^*h$ puts every comparison at equality. A small signed displacement from it realizes any desired strict mask at any radius $R>R_*$. Below this radius at least one pattern is impossible. At equality strict coverage fails. Allowing priority ties gives every pattern there exactly when every component of $h$ is negative. In the one-dimensional comparison $T=1,d=-1,R=1$, the point $-1$ ties and selects zero while 0 selects one. Reversing the sign of $d$ makes bit 1 unattainable at that radius.

The registered rectangular changes use the first $\lfloor(k-64)/2\rfloor$ coordinates on the left of a cross block. The remaining width leaves many directions perpendicular to 64 activation columns. Conditional on the [binary64 enclosure assumptions](../reviews/shear-numeric/review.md), the strict counts below have no unresolved comparisons.

| Frobenius cap | Tile projections, out of 168 | Row projections, out of 168 |
|---:|---:|---:|
| 1/4 | 1 | 0 |
| 1/2 | 40 | 38 |
| 1 | 89 | 50 |
| 2 | 133 | 120 |
| 4, 8 or 16 | 168 | 168 |

The largest upper bounds are 2.371046339 and 2.665906850 respectively. Midpoint construction checked 4,752 tiles and 304,128 rows without a recorded tie or wrong sign. Exact annihilation belongs to the proof. The implemented activation residual was below $5.02\cdot10^{-14}$. The [independent data check](../reviews/shear-data/review.md) verifies implications of the scalar receipts. It assumes the recorded raw quantities, ordinary binary64 products and sums or fused operations, and the other stated numerical hypotheses.

## Least rank within a linear family

The [rank theorem](../shared/theory/linear-rank.md) uses the square-zero space bound of [Sweet and MacDougall](https://doi.org/10.1016/j.laa.2009.03.048) and supplies an argument for the needed bound. For $g$ comparisons and $b=\operatorname{rank}B$ define $s_*$ as the least integer with
$$
  s\le\min(\lfloor k/2\rfloor,k-b),\qquad s(k-s)\ge g.
$$
If none exists universal coverage by such a linear space is impossible. Otherwise this lower bound is sharp whenever a frame $V$ with $B^\top V=0$ of width $s_*$ has independent flattened responses $P^\top A^\top H_iV$, where $P$ spans $\ker V^\top$. The changes $PMV^\top$ prove sufficiency. The rank refers to the **largest perturbation rank over one common linear family**. A single pattern, a nonlinear union, or a joint rank and norm cap would require a different conclusion.

For $m=4864,k=896$, independent row choices need 4,864 responses. Rank five allows only 4,455. Six allows 5,340. The dimension precheck is natural on narrow calibration batches, yet the actual response test remains essential because the two words depend on the weights.

* The initial short suffix of $64+s$ coordinates gave **167/168** tiled and **147/168** row successes. [Exact elimination at position 87](../plans/deficiency.md) found suffix ranks 10 and 11 where the full-width input has rank 64. The replacement bases yield nonzero response residues 5928 and 52689. This gives 168 tiled and 148 row successes on the same support.
* Two additional minors, at 0 and 1, give **150/168** short row successes. For each of the other 18 projections, at least one row has zero difference of words on the right coordinates. No change within that rectangle, regardless of rank or size, can flip its comparison.
* The [changed rectangle](../plans/obstruction.md) helped 11 of those 18. The rectangles need not contain one another. Seven retain an obstruction even there. [Dense frames](../plans/linear-rank.md) passed for all seven. With these separately reported extensions the least rank is one for all tile problems, and one, two or six on 72, 48 or 48 row problems respectively. [Rank audit](../reviews/prank/review.md) · [Remaining cases](../reviews/forced/review.md)

## A support limit that changes the optimum

All 34 frozen rows across the 18 projections have fixed bits. The remaining comparisons admit a full minor, so the constrained problem is **exactly** the unrestricted additive problem with those bits fixed. The [fixed-loss proof](../shared/theory/forced.md) compares against the menu allowing every binary mask. Merely allowing a larger support need not suffice for arbitrary factors.

There are 21 frozen choices strictly worse on both products, 12 jointly best, and one trade. A single jointly worse bit excludes every free Pareto point because flipping it improves both errors. The first blocked row proves this on 13 projections. Considering all rows adds projection 66, where row 96 is jointly best and 354, 745 and 836 are jointly worse. Positions 27, 90, 111 and 137 keep their free frontiers.

On 17 projections shifting the free curve by the fixed penalties suffices. Projection 83 requires a fresh restricted curve because row 620 trades. The [retained computation](../shared/shears/fixed-loss.json) gives 4,563 points and 110 hull vertices. Releasing the trade and the six jointly worse rows recovers both original hashes with 4,565 points and 111 hull vertices. The [independent check](../reviews/forced/review.md) includes an example where recovering those hashes alone would miss a restricted point. Completeness also needs the recurrence and recorded completion.

```sh
python3.11 -B ../shared/fixed_query.py 83 middle
python3.11 -B ../shared/fixed_query.py 66 first --mean
```

The [interface](../shared/fixed_query.py) returns a bracket if an interior hard query requires reconstructing an earlier completed row curve. Its explicit reconstruction option is for a suitable measurement host. Neither these proofs nor the seven dense frames complete the seven original capped row optimizations.

## Charges

The recorded tiled, row and short-rank phases took 77.726, 337.373 and 166.598 seconds including their setup groups. They charge forming both words, input and code checks, rank or norm calculations and any recorded materializations. Additional basis and obstruction runs recorded 0.947 and 50.429 seconds of wall time. The final frame and fixed-row runs recorded 19.005 and 27.473 seconds including setup. The [receipts](linear.json) break out reading, encoding, rank, forcing and reduced solving. [Worker totals](resources.md) include guarded stops. These charges add to original acquisition and whichever loss solver is needed. An existence test alone does not realize a speedup or pay for constructing the desired transformed weights.
