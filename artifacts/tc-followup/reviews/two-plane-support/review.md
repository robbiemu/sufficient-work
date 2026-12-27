# Two-plane prices and deterministic contacts

**Supported under the stated assumptions.** This internal Codex review checks the [two-plane proof](../../axes/superlevels/README.md) at `1488c14cbe67` and the [quadratic test](../../axes/superlevels/quadratic.md) at `29d1ae2f6950`. The [manifest](inputs.sha256) pins both and the prior proofs. The [weighted target](../../plans/weighted-planes.md) holds for two reducing planes with arbitrary positive scales and no extra active directions. The general-rank test gives the claimed fraction and sufficient condition.

## Integral and attainment

I rechecked the [rank-two estimate](../../../tc-overnight/shared/theory/same-order.md#a-rank-two-estimate). The [plane compression](../../../tc-overnight/shared/theory/nuclear-axes.md#a-plane-can-be-put-on-two-axes-without-increasing-any-entrywise-norm) acts on all rows at once. A third candidate pivot of leverage $t>1/2$ has off-diagonals at most $1-t$, ruling out dominance. The remaining two interval families intersect pairwise by the angle triangle inequality. In the compressed calculation $m\pm h=az^{\pm1}$, and the positive row products sum to at least $h$. This pays $(z^2-1)/(1+\sqrt{1+z^2})\ge2d(z-1)$. In the residual estimate (4) the gap after division by $\sqrt2(z-1)$ for $z>1$ is at least $[(2-4d)z^2+z-1]/[2z^2(z+1)]>0$. At $z=1$ the residual vanishes. Rescaling gives the two superlevel charges even when the top interval has length zero.

For a line, the capped charge either covers any single fold or moves the line to a coordinate through its uncapped angle. For two planes, the [row lemma](../principal-angles/row-geometry.md) applies to the cheaper image whenever its charge is at most half the target. The [transport bound](../principal-angles/review.md#perturbing-and-folding-the-angles) pairs ordinary angles first, so crossing the fold or encountering repeated angles costs no extra assumption. For shortening $\delta$ the most unequal residual pair has maximum $\min(y,x+y-\delta)$ and sum $x+y-\delta$. This proves (2). The superlevel cross-Gram is a submatrix of the paired diagonal, so integrating charges exactly the common lengths $\min(a_i,b_i)$ times the folds' costs.

For the [free-axis model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula), integer outputs with the conditional product means give the entrywise lower bound in each mode. The operator norm cap of one keeps all active input rows in range. A single kernel scaling works for both inputs under the partial-identity lift. Thus adjacent ternary rounding attains each whole-plane point using one shared weight, $2k(m+n_1+n_2)$ scalar bits and free real transforms. With one mode bit, successive mixtures attain the polygon because the slopes $-a_i/b_i$ are nondecreasing after sorting.

## Positive-price equality

Two positive folds and positive scales give a nonempty full-image interval. Equality there forces $\delta=0$ or $x$, since strict concavity excludes interior splits and $\delta=y$ requires $x=y$ by the cheaper-image ordering. At $\delta=0$ the other task's projected singular columns are orthogonal within each row block, charging its entire weighted sum. If $\delta=x>0$ each image exhausts its allowance $x$ or $y$. Strict subadditivity leaves one moving angle per image. Strict diagonal concavity puts its deficit and mass on one row each. At $\pi/4$ the two half-mass rows supply exactly this tilt.

Overlapping tilted pairs fit in a component on at most three rows. A rank-two subspace there has corank at most one, and a line has rank one, so only one positive fold is possible. Separate pairs therefore each meet the other image's coordinate. Positive principal cosines give a unique polar identification. Only equal ordinary angles allow mixing paired directions. Equality of the row root-mean-square bounds forces both scale lists constant on each mixed column. Hence every deterministic contact at price $\lambda>0$ assigns each plane to a task paying $\min(a_i,\lambda b_i)w_i$, even when axes are nonunique.

For example, repeat $(c,s)=(4,3)/5$ with $a=b=(1,1/2)$ at price one. The four contact budgets are $0,1/5,2/5,3/5$. Mixing gives equal excesses $3/10$. A simultaneous $45^\circ$ basis change at the one-tilt-per-image configuration already costs at least $6\sqrt{10}/5-3>3/5$ in total by row lengths.

Compactness of the outer frames suffices for strict separation elsewhere on the decreasing polygon. Even varying dimensions can be reduced for this argument. Write nonzero rows of a common output frame of rank $r\le4$ as $\sqrt{p_j}h_j$ with $p_j>0$ and unit $h_j$. Each entrywise cost is a concave sum $\sum c_j\sqrt{p_j}$. Above $r(r+1)/2+2$ rows, vary $p$ in a nonzero direction preserving $\sum p_j h_jh_j^\top=I$ and annihilating both cost derivatives. Trace forces both signs. Move to a first zero. Concavity prevents either cost increasing, and the support bound is unchanged. Iterate and pad to twelve rows. Similarly each private rank-two frame needs at most four rows. If a deterministic sequence approached the randomized value, some limiting entrywise pair would saturate the same positive price at that budget and hence be a whole-plane point.

## Quadratic test and boundary

The projected squared lengths sum to at most one, so Cauchy applies separately to the two tasks even when the larger scale switches sides. At $A=1+s$, in the negative sector the subtracted term equals $(1+x)(c-s+sz)/(1-x)$. Both factors increase with $x$ wherever the product is positive and at $x=s$ the value is $1+s$. In the positive sector with $y<0$, the bracket is at least $s(A-1-s)$. Testing $(s,-c)$ gives overrun $s(1-s)(1+s-A)$ for the unique candidate of full trace. At equal scales, reflection preserves trace, and the contacts $S^2,1$ bracket $1/2$. The best trace ratio after subtracting two is $2/(1+C+S)\ge2(\sqrt2-1)$. Interpolation gives the claimed bound. These sharpness statements concern individual quadratic forms.

Before padding, the integrated row lengths are $(9/16)5+(7/16)(16/5)=337/80$, exceeding the entrywise sum by $1/40$. For seven contrasts let $k_j$ count those in each block. The padded gap is
$$
 \frac1{40}+\frac{\sum_{j=1}^4\sqrt{1+4k_j}-4-14}{1024}.
$$
Integer square-root lower bounds give at least $83/5120$ over all 792 choices. The [independent replay](check.py) also checks 3,000 sparse pairs via determinants and 1,984 rational scalar tests. The submitted transcript matched exactly. The deterministic curve between contacts and the full higher-rank support price remain open here, within the broader [GaugeFloors criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).

Run from the repository root with Python 3.11.15.

```sh
set -e -o pipefail
D=artifacts/tc-followup/reviews/two-plane-support
S=artifacts/tc-followup/axes/superlevels
shasum -a 256 -c "$D/inputs.sha256"
shasum -a 256 -c "$S/inputs.sha256"
(cd "$S" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$S/check.py" | diff -u "$S/check.txt" -
python3.11 -B "$D/check.py" | diff -u "$D/check.txt" -
(cd "$D" && shasum -a 256 -c SHA256SUMS)
```
