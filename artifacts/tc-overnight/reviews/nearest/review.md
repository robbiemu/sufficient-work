# Independent review of Euclidean rounding with a reused weight

**Verdict.** The [rounding theorem and sharp family](../../shared/theory/nearest-rounding.md) and the [cell reductions](../../shared/theory/nearest-cells.md) hold under their stated deterministic models. For two independent requests, $M\le k-1$ weight words suffice to realize every triple strictly. At $M=k$ the given family exhibits a gap, even with free axes. Both supplied transcripts reproduced exactly. I found no counterexample to the claims. The reductions with ties require favorable choice or a fixed priority within each book. The strict recovery theorem and the frontier values in the sharp family work for every nearest tie rule.

This review covers base `40977a929f31b931c4372f2c9e1d462c6d3c5b1b` with the separate evidence revisions in [inputs.sha256](inputs.sha256). The two note hashes begin `5c833a0d90dc` and `06c295b0e4d4`. The claims concern one invertible square source weight, two known vector inputs, one unrestricted invertible encoder basis, finite public books with distinct words, and one shared decoded weight. Private books may depend on its index. The full orthogonal group includes reflections.

## Why the width threshold holds

At fixed axes and signs the encoder can choose any invertible $X$ because $G=A^{-1}L^\top X$. Independent targets require independent preimages. Each prescribed private word has a strict neighborhood, even for coincident centers across tasks. The rank condition on $H\mapsto HP_Y$ is open and dense among pairs $Y$ if it holds somewhere. Clearing the Gram denominator in a nonvanishing minor gives a nonzero polynomial. The projected basis of weight differences is then independent, so adjustments that annihilate $Y$ can set all inner products with $X-U$ to zero. Each competitor loses by precisely its squared distance from $U$. Interpolation toward any invertible extension keeps $XY=D$ and preserves strictness near the starting point. The determinant has only finitely many roots on this line.

Write $p$ for the dimension of the span of weight differences, so $p\le M-1$. One evaluation per surviving kernel dimension suffices for $p\le k-2$. At $p=k-1$ and $k\ge3$ a first cut of rank two suffices. If every evaluation has rank at most one, a rank-two-or-higher member would force all other members to be its multiples. Compare two independent images and their sum, then add a kernel vector to each argument. This contradicts $p\ge2$. Two rank-one members with different image lines would also give a rank-two evaluation outside the union of their kernels. This proves the common-line characterization, including its converse by dimension. In width two the test itself passes only at $p=0$. Failure of this sufficient test need not create a gap. With singleton private books and invertible weights, $X=U$ works for every candidate.

The same argument with $r$ independent requests uses a $(k-r)$-plane. For proportional requests the preimages must obey the signed proportionality, including actual tie membership. With one weight and a nonzero first target, any qualifying nonzero first preimage extends to an isomorphism. The one-column genericity proof for more weights uses interior in the ambient private space and a passing $(k-1)$-plane.

The constructive version is sound. Coordinate probes and their pairwise sums detect every nonzero quadratic minor by polarization. At the reference plane the stacked rows are independent because a combination of the weight rows in the span of $XY=D$ vanishes on that plane. At most $2k$ rows vary along the first line, so $2k+1$ distinct trials suffice. The determinant needs only $k+1$. The factors of four in the radii preserve at least half each original strict margin. Reducing differences relative to one word and using $O(k)$ stacked rows in $k^2$ unknowns gives the stated operation bound. This counts real arithmetic and comparisons after fixing the candidate and axes. It excludes bit growth and optimization over candidates.

For example, let $k=3$ and use the four singular words $\operatorname{diag}(a,b,0)$ for $a,b\in\{0,1\}$. Both private books contain zero and $\pm2e_j$ for all $j$. Two independent differences are detected on $e_1+e_2$. With $y_1=(e_1-e_2)/2$, $y_2=e_3/2$ and targets $e_1,e_2$, take
$$
X=\begin{pmatrix}a&a-2&0\\ b&b&2\\1&1&0\end{pmatrix}.
$$
Its determinant is $-4$. Both inputs strictly choose zero, and the first two diagonal entries uniquely select the desired weight. This also checks a redundant difference beyond a basis.

## Distortion and the sharp family

For invertible decoded words the [output-metric law](../../shared/theory/vector-rays.md) gives the global relaxed value because each private replacement can only lower its own loss. In the aligned example the first radial gap is $1/4$ and the second exceeds $1/4$. In the [two-column example](../../shared/theory/shared_vector_grams.md) direct multiplication gives $XY=D$ and error $1/5$. The two distinct output directions have absolute determinant $4/5$, so the squared nuclear norm is bounded by $9/5$ times the sum of squared column lengths. Optimizing that sum gives the matching lower bound. Doubling the weight preserves both lower bounds and the proposed $X$ still strictly chooses $U$. The free ray scales in the column example are real side information.

In the sharp family, comparing both signs of each private displacement gives the stated last-coordinate and mixed-coordinate slabs. Hence $|\rho|\le\delta/19$ and each horizontal component of $h=y_1-\rho y_2$ is at least $1-3\delta/20-(1+3\delta/20)\delta/19>0$. Thus the one-sided bounds on row one of $X$ apply in the correct direction. Their combined coefficient is $1+qt/2=1+\delta/4$. Replacing each positive power of $\delta$ by $\delta$ gives the coefficient $45/76<3/5$ in (2).

For identity axes and positive signs below $t^2$, task two forces $U,v_2$ and (2) excludes $v_1$. At $X=U$ the $q$ closest words are exactly the positive mixed neighbors with equal first loss. At $b=t^2$ the upper triangular witness sends both centers correctly and strictly prefers $W_1$. Its first loss is the global candidate floor. With free axes, the reverse triangle inequality excludes task-two neighbors up to $t^2$, and $S-R=t(2+t)/(S+R)$ places $b_*$ strictly between zero and $t^2$. Below $b_*$ using the first center forces the first target to move at least $2\delta/5$ in coordinate one relative to $a v_1$. Dividing its squared displacement by $a\le2$ gives the stated excess $2\delta^2/25$. A first neighbor has radial gap at least $8q$.

In the plane a turn $\theta$ of the second target gives the first angles $\theta,\theta-2\eta$ modulo $\pi$. The bound $2\eta+\phi_R\le(2+\pi/4)/g<3/g$ excludes both positive representatives by (2). The negative representative farthest from the negative horizontal axis gives the first branch of (4). At $b_*$ the weight $W_1$ becomes possible. The separation mismatch is $\Delta$, and the permitted second angle increases from zero to $\Delta$ by $t^2$. Rotating both targets by $-(\Delta-\phi_S)$ realizes the remaining mismatch with $X_{11}>1+t/2$. The loss stays below $\delta^2$ and reaches the radial optimum at $t^2$. The unbounded ratio varies the public books with $\delta$ and uses a shrinking interval of positive budgets.

## Feasibility and boundary checks

For fixed preimages, linear feasibility follows from the theorem of alternatives after normalizing the nonnegative multipliers. The multiplier set is a closed subset of the simplex. Its finitely many vertices permit one common positive slack on the strict rows whenever each required vertex test is strict. A zero combination of the full differences leaves a positive weighted squared distance and cannot certify failure. With weak ties the determinant can vanish throughout the feasible affine hull. Otherwise a relatively open part of that hull meets its nonzero set.

For example, prescribe $Xe_1=2e_1$, $Xe_2=e_2$. Compare $U=\operatorname{diag}(1,1,m)$ against $\operatorname{diag}(2,1,m\pm1)$. The two margins are $\pm2(X_{33}-m)$. Weak feasibility forces $X_{33}=m$ and both ties. Since $\det X=2m$ on that face, $m=0$ forbids every extension and $m=2$ allows a favorable one.

**Common-line case.** The scalar functional $x=X^\top a$ contains all varying weight information. For $x\ne0$ the prescribed map between preimages and targets matches the kernels of the two functionals on their respective spans. Extending on the kernels and then adding one vector of functional value one completes an isomorphism. This also works with one nonzero target and a proportional second target, including ratio zero. When both vanish only the private memberships at zero matter because invertible matrices are dense near the selected weight.

Weakening strict inequalities gives the closure after testing nonemptiness, by interpolation toward an allowed point. At an exposed endpoint, testing the original strict signs on the face is essential. If feasible they hold on its relative interior, so the face generators give its span. At an interior level the section of a full-dimensional cell spans either the whole space or $x^\perp$ at zero. Two nonzero section spans suffice precisely when their sum has dimension at least two. In width two the two levels cannot both vanish for independent targets. For one lower-dimensional proportional intersection the interior section loses one dimension. A singleton zero section occurs there only for a line through zero at level zero. These observations justify the finite linear branches, including lineality and priority ties.

For free axes in width at least three, the residual target Gram is $H-hh^\top$. The spherical triangle inequality bounds the absolute difference of residual separations by the sum of the paired angles. Splitting that difference within both allowances realizes the residual Gram in a plane while improving or preserving both paired dot products. Zero residuals leave at most one relevant pair to align. The section constraints are preserved because $h$ and the signed target Gram are preserved. Fixed diagonals bound the weak Gram program. The positive-margin test must include the second budget before interpolation, and both budgets when testing attainment.

The Gram result is exact for **upper bounds**. Take $a=e_3$, $h=(1,-1)$ and decodes $e_1,e_2$ in width three. Abstract targets $e_4\pm e_3$ give losses $(3,3)$. At this fixed $h$ the actual residuals must be the same unit vector in the first two coordinates, so exact equality would make it perpendicular to both axes. Choosing $(3/5,4/5)$ gives $(9/5,7/5)$. Singleton private books and $X=U=I$ realize this example with the actual targets and competitor $I+e_3e_1^\top$.

**Planar case.** The invertible auxiliary $D$ handles rank two, one and zero. Multiplication by $|\det Y|$ preserves strict signs. Homogenization uses $w>0$ and $\sigma u>0$ and gives $\det T=uw$. For an extremum on the closed box intersection, the active row span contains the gradient because tangent directions of the minimal face allow both signs of variation. On each resulting affine stationary system the quadratic is constant by the average-gradient identity. Without a sign change every zero is an extremum. Its stationary system must meet the original partly open set to certify a legal zero. Opposite signs on the closure persist upon moving slightly toward an allowed point, so a segment gives a legal zero. For free axes the positive half-angle denominator, separate check at $\pi$, both orthogonal components, and flags at isolated roots handle open endpoints. The bounded number of variables bounds the number of elimination stages. The polynomial count concerns arithmetic predicates and leaves coefficient sizes and root isolation costs separate.

## A tie-sensitive regression

This planar common-line example lies in the scope of both reductions. Set $A=I$, $c_1=2e_1$, $c_2=e_2$, $b=1$, fixed positive signs and free axes. Start with $U=\operatorname{diag}(1,120)$ and add four competitors by shifting row one by $\pm(1/10,0)$ or $\pm(0,9/10)$. Only the positive horizontal competitor has priority over $U$. At $U$ take the first private book to be $e_1$ with highest priority and its translates by $\pm(0,1/12)$ and $\pm(1/12,1/12)$. The second book is the singleton zero. At every competitor use singleton books $e_1,e_2$ respectively.

Task two forces $U$ by lengths. Every first neighbor costs at least $64$. Write $x$ for row one of $X$ and $y$ for the first preimage. For the center one needs
$$
19/20\le x_1<21/20,\quad |x_2|\le9/20,\qquad
|y_2|\le1/24,\quad |y_1+y_2-1|\le1/12.
$$
Since $7/8\le y_1\le9/8$, we have $h=x^\top y<(21/20)(9/8)+(9/20)(1/24)=6/5$ and $D_1=5-2h>13/5$. With favorable ties the upper endpoint is realized by $x=(21/20,-9/20)$ and $y=(9/8,-1/24)$.

For a single construction covering the endpoint and a sequence, fix this $y$ and take $r=1/2$ or $r=1/2+2^{-j}$ for $j\ge5$. Set
$$
d_1=\frac{(2(1-r^2),4r)}{1+r^2},\qquad
X=\begin{pmatrix}
\frac89((d_1)_1-3/160)&-9/20\\
0&-24(d_1)_2
\end{pmatrix}.
$$
Use the positive quarter-turn of $d_1/2$ for $d_2$. Then $Xy=d_1$, $X$ is invertible and $D_2=1$. The first target coordinate decreases with $r$ on this interval. The value of $x_1$ at $r=17/32$ exceeds $19/20$. Thus the left cell allows the entire sequence, and at $r=1/2$ the higher priority competitor wins. The infimum $13/5$ is attained under favorable ties and unattained under the stated priority. The [independent check](check.py) verifies sixteen sequence points and the endpoint.

## Reproduction and scope

Run from the project root using Python 3.11 with assertions enabled. This review used Python 3.11.15 and the standard library.

```sh
set -eo pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
review=artifacts/tc-overnight/reviews/nearest
src=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$review/inputs.sha256"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$src/check_nearest.py" | diff -u "$src/check_nearest.txt" -
python3.11 -B "$src/check_nearest_cells.py" | diff -u "$src/check_nearest_cells.txt" -
python3.11 -B "$review/check.py" | diff -u "$review/check.txt" -
```

The supplied checks reproduce the two repairs, 61 strict witnesses, 8,560 candidate triples, 21,824 corner pairs, and five curve witnesses at each of four parameters. The cell replay exercises 23 constructive cases, 306 box tests, 162 Gram comparisons and 207 planar lifts. It imports helpers from the first replay and assumes independent listed differences in its recovery routine. The proof supplies the prior basis reduction. The [independent transcript](check.txt) covers 9,508 candidate triples across 16 instances and 496 lifts with a full-rank difference, including 20 weight ties. These are exact samples. No general semidefinite or root-isolation solver was implemented, and no timings were assessed.

This supports a deterministic vector case of [GaugeFloors](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The [C4 scalar](../../../../records/c6996cc8-c36b-422c-881b-dab42beecb1e.md) and [C4a ternary matrix](../../../../records/5000eda7-4ed3-44b1-927f-15741c4fd991.md) criteria impose different grids and transform comparisons. The results establish a restricted case and do not settle any of these three questions. Fixed-field counts cover public finite choices, including selectable signs and axes. Free real axes carry uncharged decoder information. This gives no deployment guarantee for unknown requests, [the fixed-transform calibration trial](../../plans/shared.md), or randomized and overload regimes. A remaining question is which higher-width weight books beyond a common image line allow the [general budget test](../../shared/theory/gauge-frontier.md) to be reduced to comparably explicit cell conditions.
