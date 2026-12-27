# Independent review of the small-angle row bound

**Supported under the stated assumptions.** This internal Codex AI review covers the [small-angle proof](../../axes/flat-rows/small-angles/README.md) at SHA-256
`4aa00d508978d7fe95968b216d09707b023db79c9f1c95ff63d3db4e9590a5c9`,
with [source manifest](../../axes/flat-rows/small-angles/SHA256SUMS)
`a20582abd2cf87f38bd762b90192196aa07cc66b104f3de861fd64d56680d85f`.
The transcript matched exactly. The [input hashes](inputs.sha256) identify the supporting material. A [separate argument](common-coordinates.md) proposes a larger range and awaits independent review.

For real subspaces of arbitrary ranks, at every orthonormal choice of axes, the row excesses $D(S)+D(T)$ cover the sum of $\cos\theta+\sin\theta-1$ over paired principal angles when **all ordinary cosines are at least $12/13$**. This proves the stated case of [weighted support (P)](../../plans/weighted-planes.md) for spectra with at most one larger positive singular value per product.

## Secants and ranks

Let $m=\dim S\le\dim T$, $s=5/13$, $c=12/13$, $a=\arcsin s$, $r=6/13$, $b=4/13$. Each projection length $u$ contributes $u-u^2$ to $D$, since the squares sum to the rank. For a coordinate space $H$ of dimension $k$, split a frame for $S$ into selected and unselected rows $A,B$. The nonzero singular values of $A$ are positive paired cosines. From $B^\top B=I-A^\top A$, the spectra of $I-AA^\top$ and $BB^\top$ agree on positive paired squared sines, with $(k-m)_+$ and $(m-k)_+$ extra ones respectively. Zero eigenvalues cost zero. This includes $k=0$, full $H$ and paired right angles to $H$.

For $H$ selected by $u\ge r$, the proposed secants have slopes $5/18$ and $2/11$, below the left derivatives at $s^2$. Concavity places each secant below the old curve up to its second point. The actual diagonals lie within those intervals, including a tie at $r$. The eigenvalues can extend to one. Averaging with squared entries of an orthogonal eigenbasis bounds the sum of the new diagonal costs from below by the spectral sum. The two terminal values $4/13,56/143$ fund $|k-m|b$. Adding the slopes gives $91/198$ on the paired tail, proving (1). Rank zero poses no issue because $u-u^2\ge0$.

The same split on a frame for $T$ gives two nuclear norms summing to $\dim T+F(H,T)$. Each row, viewed as a single-row matrix, has nuclear norm its Euclidean length. The triangle inequality proves $D(T)\ge F(H,T)$, also when $k$ exceeds both task ranks.

## Angles and the opposite endpoint

Write $g(u)=f(\min(u,a))$. Compression of $P_T$ to a hyperplane puts each new ordered angle between successive old angles, padding the larger frame with right angles. Deleting a dimension can therefore lose at most $b$ of the sum of $g$. Adding a dimension can lose at most $b$ on a fixed initial segment by the same telescoping inequality. This accounts for $|m-k|$ operations when using $n=\min(k,m)$ paired directions.

I checked the [angular transport argument](../principal-angles/review.md#perturbing-and-folding-the-angles) for the intervening single-vector moves. At unit speed the moving frame $V$ has derivative $z e_j^\top$ with $z$ unit and perpendicular to the frame. Each ordered angle is Lipschitz by the spherical distance bound and min-max. At differentiability times choose orthonormal eigenvectors $w_i$ of $V^\top P_T V$, diagonalizing its derivative within each repeated eigenspace. This gives the slopes there by projecting the perturbed eigenvector equation onto the cluster and passing to limiting orthonormal vectors. Endpoint angles have zero derivative almost everywhere on their level sets. For interior angles the vectors
$$
 h_i=\frac{P_T Vw_i/\cos\theta_i-\cos\theta_i Vw_i}{\sin\theta_i}
$$
are orthonormal, and $\dot\theta_i=-\langle h_i,z\rangle\langle e_j,w_i\rangle$. Cauchy–Schwarz bounds the sum of absolute slopes by one. Thus the change intervals have total length at most the move size $\delta$. Their interiors are disjoint by interlacing through the common hyperplane. Integrating the decreasing nonnegative derivative of $g$ on these intervals costs at most $g(\delta)$.

Among the first $i$ paired vectors of $H$ toward $S$, every unit combination has projection length at least $\cos\delta_i$ on $S$. Since every unit vector of $S$ is within $a$ of $T$, the $i$th angle $\beta_i$ of $H,T$ is at most $a+\delta_i$ by min-max. If the latter bound exceeds $\pi/2$, the trivial upper bound applies. This uses the smaller task rank for $S$.

The positive part of $g(\beta)-f(\beta)$ is zero up to $\pi/2-a$ and then increases. Substituting the upper bound on $\beta_i$ gives the proposed $E(\delta_i)$. The only transition to check in $x=\sin^2\delta$ is $[(c^2-s^2)^2,c^2]$, starting above $s^2$. There the negative square-root terms give convexity. The affine allowance $(91/198)(x-s^2)$ has nonnegative slack at the left endpoint and slack $41/2574$ at the right. Beyond it $E=b$ stays constant. This proves (3). Summing leaves only the first $n$ terms of $F(H,T)$, bounded by $D(T)$ since all remaining costs are nonnegative.

**A nonzero correction.** In eleven coordinates use the unit vectors
$$
 u=(3/5,(4/15)^{\times9},0),\qquad
 v=(16/65,(21/65)^{\times9},0).
$$
Take $S=\langle u\rangle$, $T=\langle v,e_{11}\rangle$. The cosine is $12/13$. Only the first axis is selected. The cosine-sine pair for $H,T$ is $(16,63)/65$, so $f(\beta)=14/65$ and $g(\beta)-f(\beta)=6/65$. The paired row bound $347/650$ covers $4/13+6/65$. At the larger angle with pair $(15,8)/17$ the original selected rank test forces $r\ge10/17$. The unselected terminal value decreases with $r$ and is then at most $7/34<6/17$. This obstruction concerns those two rank tests.

## Shared factor and extent of the conclusion

I used the [leading-line estimate](../../axes/polar-support/README.md#consequence-for-the-two-products) under its [reviewed hypotheses](../leading-charge/review.md). For a constant positive tail $h$ and possible larger value $A$, clipping leaves left Gram $h^2P_S$. The resulting entrywise excess bound is $hD(S)+(A-h)f(\eta)$ with $\eta$ the leading line's distance to its nearest axis capped at $\pi/4$. At a level where a line remains, the cap alone covers one fold if reached. Otherwise move the line to that axis. The other image pays the new fold by the frame split, and subadditivity of the capped $f$ pays the change. Move both in the two-line case. The present row theorem is needed only when both images are full.

On the given orthogonal reducing planes, the cross-frame after taking superlevels has each paired positive cosine exactly while both scales survive. Thus at second price $\lambda>0$ each plane contributes $\min(a_i,\lambda b_i)f(\theta_i)$. Pricing scales the entrywise excess linearly. The operator bound of one is imposed on each unpriced product. At zero price the support lower bound is immediate.

In the [ternary model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula), each integral output entry $Z$ satisfies $\mathbb E Z^2\ge|\mathbb E Z|$ conditional on the mode, with the target as its conditional mean. This gives the entrywise bound above the separate nuclear-minus-squared-Frobenius floors. The two active lines span each reducing plane inside the shared weight image. Lifting an image basis and scaling a kernel basis gives a common deterministic partial identity with both inputs in range. Private singular columns and adjacent unbiased rounding attain either assignment on each plane. Decreasing $a_i/b_i$ gives the polygon order. Under an unconditional budget, one mode bit joins neighboring vertices beyond the $2k(m+n_1+n_2)$ scalar bits with supplied free transforms and one shared weight decode.

The independent replay integrates the rounding cells for all eight assignments in the submitted example. The separate floors are $1/2,11/16$ and support at second price $4/3$ is $16897/39975$. This establishes the conditional polygon for the stated subclass. Arbitrary spectra, deterministic interiors and the [full OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain open here.

## Reproduction

The [new check](check.py) uses Python 3.11.15 and exact arithmetic over the rationals and $\mathbb Q(\sqrt3)$. It checks the examples, constants and finite boundary cases. The proofs above are analytic. Run from the checkout root.

~~~sh
set -e -o pipefail
p=artifacts/tc-followup/axes/flat-rows/small-angles
d=artifacts/tc-followup/reviews/small-angles
for directory in "$p" "$d"
do
  shasum -a 256 -c "$directory/inputs.sha256"
  (cd "$directory" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$directory/check.py" | diff -u "$directory/check.txt" -
done
~~~
