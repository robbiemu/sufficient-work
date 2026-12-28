# Review of the fixed-set completion test

The one-scalar formula gives the exact worst cosine **margin** for two fixed sets when the unobserved row vectors can vary jointly subject only to their individual length intervals, in a common space of dimension at least two. The saved positive certificates and adverse completions all check. An additional completion settles the one held case where the saved full-observation box test abstained. Its full singleton ranking agrees at all 64 positions with the recorded ranking. [Theorem](../../probes/completion.md) · [Independent replay](check.txt) · [New witness](box-witness.txt)

On the 24 held panels, two losses give 48 comparisons for each query. The tables below count **guaranteed / admits an adverse completion / undecided**. The target is defined centered updates with cosine at least $4/5$. The candidate weights here are $3/4$ on winners and $-1/4$ elsewhere, which scales both updates by the same positive factor. [Held attention design](../../plans/attention.md) · [Original numerical result](../../selection/results/paid.json)

| Paid observations and decision | Singleton | Four-query average |
| --- | ---: | ---: |
| Exact full candidate norms, candidate–bank dots and bank Gram | 43 / 5 / 0 | 44 / 4 / 0 |
| Full observations with $e=1/1024$, saved rule | 42 / 5 / 1 | 44 / 4 / 0 |
| Same full box after testing the remaining case | **42 / 6 / 0** | **44 / 4 / 0** |
| Exact proxy block and exact remainder observations | 48 / 0 / 0 | 47 / 1 / 0 |
| Exact proxy block and remainder observations with $e=1/1024$ | 48 / 0 / 0 | 47 / 1 / 0 |

The measured intact Gram meets the target on **48/48** singleton requests and **47/48** averages. Its sole failure is `openbook7-text-attention-average`. An adverse completion shows that the observations permit failure. For example, the six full-box singleton obstructions all occur on measured successes. An independent reconstruction of the earlier projected-sum and residual-difference screen gave exactly the same full-only pass sets at each tolerance. The last two rows use the proxy block comprising the readout and attention groups of blocks 4 and 5. They require exact update moments on that block. The error radii for the remaining coordinates are defined from the **separately summed remainder**. Subtracting an exact block from observations with full-scale error bounds can leave larger radii. [Numerical contracts](../../span/README.md) · [Comparison implementation](../../selection/paid.py)

## The remaining singleton case

For `openbook3-text-attention-single` let $S$ and $F$ be the reported proxy and full selections. Only row 62 belongs to $S\setminus F$ and only row 2 to $F\setminus S$. Keep the recorded squared norms $n_i$ and query Gram $H$. For query columns $j=0,2$ subtract

$$
t_{ij}=\left\lfloor \frac{3}{4096}\sqrt{n_iH_{jj}}\right\rfloor
$$

from $D_{ij}$ on $S\cup F$ and add it elsewhere. Keep columns 1 and 3. Each change lies within three quarters of the allowed error. Exact signed-square keys give the original full singleton order, with no ties.

The changed rows have positive squared length after projection off the bank, $n_i-D'_iH^{-1}(D'_i)^\top>92647$ in every case. In a residual plane put row 62 along one axis and row 2 opposite. The interval of attainable lengths of the common weighted sum contains $[0,26874]$. Choose that sum along the same axis with signed length 116. Writing $v,w$ for the two switched lengths, the residual updates are $116+(3v+w)/4$ and $116-(v+3w)/4$. Adding their bank projections and rounding the final cosine upward gives

$$
\cos(x,y)\ \le\ \frac{799455639}{10^9}\ <\ \frac45.
$$

The construction fits in the four-dimensional bank span and two residual dimensions. To construct the individual common rows, compute the reachable intervals of all prefixes of their weighted lengths. Work backward from length 116. At each step choose a predecessor in its prefix interval that forms a triangle with the current length and the last segment, then orient that triangle in the plane. The script computes the selections from the pinned input, checks all moment perturbations and uses integer square roots for its outward bounds. It applies to the full-only box with the supplied proxy selection. Imposing the known proxy block changes the observation class. [Standalone witness](box_witness.py) · [Witness output](box-witness.txt)

## Symbolic checks

For exact moments, a Gram factor of $H\succeq0$ realizes the query bank. The linear equations for row $i$ are solvable precisely when $d_i$ lies in its image. All their solutions give the same bank projection and squared norm $d_i^\top H^+d_i$. The remaining norm can be assigned in an orthogonal direction if there is sufficient ambient dimension. A second known block requires subtracting its contributions to the norms, dots and query Gram before fitting the remaining bank. A normalized ranking also requires positive norms for the scored rows and the particular bank combination. These hold for both tested queries.

For a group of independent signed segments the reachable length interval follows by vector addition in a plane. Its inner radius is the largest excess of one minimum length over the sum of the other maxima, clipped below at zero. Consequently the zero-direction check for each complete update is exact in dimension at least two. On a line, three terms of unit magnitude can have minimum signed-sum magnitude one even though the planar interval contains zero. A pass remains sufficient in lower dimension.

For the outer optimization let $G$ be the Gram of the three group sums. In three residual dimensions the PSD condition and the three diagonal intervals are sufficient, since the disjoint groups can realize their sums independently. These constraints give a compact convex set. For $X=\|x\|^2$, $Y=\|y\|^2$, $Z=x^\top y$, the margin $2Z-2\rho\sqrt{XY}$ is convex and smooth on this set after the zero checks. At its minimizer the supporting linear functional is precisely $2Z-\rho(\lambda X+Y/\lambda)$ for $\lambda=\sqrt{Y/X}$. AM–GM makes each fixed-scalar expression a lower bound and gives equality at this point. As $\lambda$ approaches zero or infinity the value at any fixed admissible point tends to $-\infty$, ensuring an interior maximizer. Lowering $v^\top w$ at fixed lengths and fixed dots with $u$ weakly increases $X,Y$ and decreases $Z$. Opposing the perpendicular components of $v,w$ implements this reduction in a plane and preserves a true minimum. [Earlier planar reduction](../../../tc-overnight/t/theory/normalized-direction.md)

For the inner problem the coefficients of both switching-group squared lengths are strictly negative. Replacing an interior point by one of two antipodal points at its outer radius can only improve the inner minimum. After optimizing $u$'s orientation, the term to minimize is $As^2+2DVWt-2sz$. When $BCVW\ne0$ an independent elimination minimizes over $s$ first. The remaining function of $z$ is quadratic on pieces with possible breaks at $AL,AU$. Its stationary candidates on pinned-length pieces are $LBC/D,UBC/D$. The interior-length piece has no positive stationary point since $AD-BC>0$. Testing the feasible candidates and endpoints matched the statement in 2,100 rational cases, including 420 with $A=0$, 168 with $BC=0$ and 35 with an interior angle. With $L=U=V=W=1$, $a=3/4,b=1/4,\rho=3/5,\lambda=1$, the minimizing cosine between the switching sums is $-281/289$. Forcing them antiparallel raises the inner value by $4/85$. [Exact checks](geometry.py) · [Transcript](geometry.txt)

At an optimal angle the square root $z$ is either an endpoint absolute value or $sBC/D$. The clipping formulas then give a bounded number of rational pieces of bounded degree in $\lambda$. For algebraic aggregate inputs the endpoints, derivative roots and samples of constant pieces suffice. The bit complexity can depend on the degrees and heights of the aggregate coefficients. The paid implementation supplies rigorous signs from rational trials and feasible witnesses without computing every global maximizing scalar.

At a maximizing scalar the adverse witness must attain the ratio $Y=\lambda^2X$. A true minimizing Gram does so by equality in AM–GM. The four-row planar example with target $147/200$ demonstrates why this matters. At $\lambda=1$ the same linearized value occurs for an adverse perpendicular realization of cosine $11/15$ and a passing collinear realization of cosine $55/\sqrt{5589}$. The proof handles this tie. In the theorem's separate example with visible magnitude 3, the *residual* midpoint vanishes. The full midpoint has visible coordinate 3, and the stated boundary cosine $8/10$ is correct. [Examples](../../probes/completion.md) · [Independent calculations](geometry.py)

## Affine support with errors

Let $\alpha=1-\rho\lambda$, $\beta=1-\rho/\lambda$, $A=\alpha+\beta$ and $K=1-\rho^2$. For $1/2<\lambda<2$ at $\rho=4/5$, $A>0$ and direct expansion gives

$$
A(2Z-\rho(\lambda X+Y/\lambda))
=\|\alpha x+\beta y\|^2-K\|x-y\|^2.
$$

In the uncertain block write $g_i$ for a row, $Q$ for its true bank and $w_i$ for its fixed rounded fit. Put $c_i,d_i$ for the two selection weights, $s_i=\alpha c_i+\beta d_i$, $\delta_i=c_i-d_i$, $u=\sum s_iw_i$ and $v=\sum\delta_iw_i$. A lower bound on the first squared norm follows by expanding $\|\sum s_i g_i-Qu\|^2\ge0$. For the difference only switched rows enter and $|\delta_i|=1$ there. The chosen positive weights obey $\sum_{\delta_i\ne0}1/\mu_i\le1$ by rounding $\mu_i$ upward. Weighted Cauchy–Schwarz therefore gives

$$
\left\|\sum_i\delta_i(g_i-Qw_i)\right\|^2
\le \sum_{\delta_i\ne0}\mu_i\|g_i-Qw_i\|^2 .
$$

Expanding the square on the left supplies the cross term with $Qv$ and the $\|Qv\|^2$ correction. Combining both bounds gives an affine expression in the *true* norms, dots and bank entries. Each moment's total coefficient pays its absolute value times its error radius. Symmetry of the query Gram permits the same sign on both off-diagonal entries. The exact known-block contribution adds directly. A strictly positive lower bound forces both directions to exist and gives a strict cosine pass.

I evaluated the center via the two square inequalities and then priced the resulting coefficients. Every stored positive bound matched its displayed binary64 value. The exact center tests used independently reconstructed projected moments and the free-center formula. Its common-sum cap was inactive on all 192 held comparisons across the two information classes. Every saved adverse center witness passed an independent common-polygon check and a strict outward cosine inequality. Each such center is admissible in its corresponding error box. Synthetic checks also covered singular banks and perturbed moments with actual rational gradients. An inconsistent **center** can cause the implementation to abstain on a feasible box. [Certificate code](../../probes/screen.py) · [Independent data check](check.py) · [Synthetic checks](geometry.txt)

## Evidence and scope

I reassembled the 48 held files from the archived upper triangles, verified their pinned digests, and proved positive definiteness of all 144 full, proxy and remainder $68\times68$ matrices by fraction-free leading principal minors. For a query dot sum $q_i$, rankings use descending $q_i|q_i|/n_i$ and then ascending row ID. The held full and proxy orders each had zero ties. Exact threshold signs matched both the rounded aggregate Gram and the exact sum of separately rounded proxy and remainder Grams. The production run across all 256 records reproduced the archived JSON byte for byte using Python 3.11.15 and NumPy 2.3.5 with one BLAS thread. The independently assembled entries were also checked against the production aggregation. [Independent output](check.txt) · [Source replay](source-replay.txt) · [Inputs and revisions](inputs.sha256)

These are paid, fixed-selection tests. Both winner sets are supplied. Retaining additional constraints on how an external proxy selected its winners can restrict full-only adversaries. The numerical observations refer to the saved gradient kernels, and the $1/1024$ accuracy assumption on true gradients needs separate calibration. A prospective cutoff test would have to identify which per-row full-score acquisitions it saves and charge ambiguous rows and setup. First-request savings and population success rates remain open. [T settlement criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)

## Reproduce

From the repository root, the independent checkers need only Python 3.11 with assertions enabled. The final source replay additionally needs NumPy 2.3.5. On the coordination host its import directory was `$HOME/.cache/uv/archive-v0/DfeU47SZjeN3ibpV`.

~~~sh
set -e -o pipefail
bundle=artifacts/tc-followup/reviews/completion
shasum -a 256 -c "$bundle/inputs.sha256"
(cd "$bundle" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$bundle/geometry.py" | cmp - "$bundle/geometry.txt"
python3.11 -B "$bundle/box_witness.py" | cmp - "$bundle/box-witness.txt"
python3.11 -B "$bundle/check.py" | cmp - "$bundle/check.txt"
env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    PYTHONPATH="$HOME/.cache/uv/archive-v0/DfeU47SZjeN3ibpV" \
    python3.11 -B "$bundle/replay_source.py" | cmp - "$bundle/source-replay.txt"
~~~
