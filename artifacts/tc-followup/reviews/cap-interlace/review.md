# Independent check of the capped coordinate bound

**Supported with the stated repair.** I checked the [row-cost review](../row-cost/review.md) at SHA-256
`ce221f3fe603a75a8fad8f4eba1f4c9158bdc94349ad3613db4a5cd6f3457e0e`
and the [underlying argument](../../axes/row-cost/notes.md) against [the weighted support target](../../plans/weighted-planes.md). This is an internal Codex AI review. The [input manifest](inputs.sha256) fixes the revisions. A [separate argument](graph.md) explores partial overlap and still needs independent review.

## Coordinates and angle changes

Write $D(S)=\sum_j\sqrt{(P_S)_{jj}}-\dim S$, $f(x)=\cos x+\sin x-1$ on $[0,\pi/4]$ and $g(x)=f(\min(x,\pi/4))$. For positive rank $m$, the largest $m$ diagonals include only positive values by trace and the cap one. Choose their coordinate span $Q$ with any tie breaking and call their minimum $\tau$. On the selected rows the deficits lie in $[0,1-\tau]$ and on the others the masses lie in $[0,\tau]$. Extend the respective concave costs $\sqrt{1-x}-1+x$ and $\sqrt x-x$ by their endpoint tangents. The final slopes $1-1/(2\sqrt\tau)$ and its negative cancel. The sum is concave, nondecreasing and dominates the original sum, hence dominates $g(\arcsin\sqrt x)$ even past $1/2$. Each diagonal block is obtained by averaging its eigenvalues with squared orthogonal entries. The two blocks have the same nonzero eigenvalues $\sin^2\delta_i$ by the [frame identity](../principal-angles/row-geometry.md), where $\delta_i$ are the ordinary angles to $Q$. Jensen gives $D(S)\ge\sum_i g(\delta_i)$. At $\tau=1$ the space is coordinate. Rank zero is vacuous.

For equal ranks and identical selected sets, sum $g$ of the ordinary angles between the moving spaces. For disjoint sets sum $g$ of their complements. These sums start at zero and dominate the sum $F$ of $f$ on the folds. During one principal rotation of size $\delta$, the ordered angles before and after interlace the compression to the common fixed hyperplane. Corresponding changes therefore span disjoint interiors, with total length at most $\delta$ by [angle transport](../principal-angles/review.md#perturbing-and-folding-the-angles). The absolute derivative is monotone toward one endpoint. Integrating over those intervals costs at most $g(\delta)$ including ties. This proves $D(S)+D(T)\ge F(S,T)$ in the two stated cases.

With partial overlap the reviewed example compresses to diagonal entries $1/2$ and off-diagonal $\cos(\delta)/2$. Its folds cost $12/25$ against a move charge $238/625$. The counterexample concerns that move charge. Here $T$ itself is coordinate, so the row-block bound still suffices.

## Row repair and relaxation

At $(c,s)=(15,112)/113$ the endpoint $x=3/4,\ y=c/x$ misses $x+y\ge s$. The extra-row objection is attainable. Project one axis onto the plane as $(x,(y-cx)/s)$ for $x=y=2/5$, then complete its squared length $t=113/400$ with a perpendicular component. The raw slack is $-2902/319225$.

The repaired slack for $z=x+y$ is
$$
 z(1+c+s-z)-s(1+c)t+2(xy-c)_+ .
$$
On $[s\sqrt t,1+c]$ the first term covers $s(1+c)t$ at both ends, so concavity suffices. Above $1+c$, the inequality $(1-x)(1-y)\ge0$ gives $xy\ge c$. Set $t=1$ for a lower bound. The resulting concave quadratic has vertex values $0,0,s(1-c)$ on the stated triangle. Thus even zero or surplus rows work. Removing the span of $k$ oversized terms from the left of the cross-Gram retains at least $(h-k)_+c$ in nuclear norm. This recovers the capped sum and the common-angle row price. At coincident or perpendicular lines the target charge is zero. The nested example also checks out since $2(160+156)/169<(126/65)^2$. Integrating this row certificate over varying minima can overcharge.

For the relaxed plane price, the shifted tangent variables have fixed product and ratio dropping from $1+s$ to $1$ up to the bisector. The interior minimum requires ratio $a/b$, yielding the stated square saving and $267/100$ example. I checked the three moments of the attaining measure and the minorant on both sign regions. Opposite nonzero signs give strict slack since $(1-s)/c<c$. At the separation threshold the extra permissible perpendicular line has zero mass by the mixed moment. An interior minimizer forces more than unit mass on the two perpendicular lines. Jensen equality would thus require more than $h$ orthogonal axes vanishing on one task or the other on $h$ active planes. The diagonal pairing is invertible since $0<c_i<1$. This excludes equality. For fixed plane data the proposed frame reduction preserves the identity, has both signs by trace and has concave row cost along the variation. The compact bound of $h(2h+1)$ rows follows, giving strictness uniformly over finite ambient dimensions.

## What this establishes

The [rank-two estimate](../../../tc-overnight/shared/theory/same-order.md#a-rank-two-estimate) applies simultaneously to all rows by [private compression](../../../tc-overnight/shared/theory/nuclear-axes.md#a-plane-can-be-put-on-two-axes-without-increasing-any-entrywise-norm). Its positive-product slack is at least $2d(z-1)$ in the source notation. The residual comparison reduces to $(2-4d)z^2+z-1>0$ for $z>1$ and vanishes at one. At repeated scales the top-line interval disappears. For folds $q\le p$, taking the cheaper image charge below the average allows total shortening $\delta\le p$ by the [small row lemma](../principal-angles/row-geometry.md). Concavity puts shortening on $q$ first. Adding $f(\delta)$ to the remaining cost covers $f(q)+f(p)$ on both $[0,q]$ and $[q,p]$. A capped line pays one fold. At every threshold only the jointly present singular pairs contribute, proving (P) in rank two.

The conditional polygon requires the [free-transform model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula) with one reused weight, in-range adjacent ternary rounding and product means in every mode. The operator bound applies **before** objective pricing. Integer outputs give the converse. The active planes lie in the weight image, so extension through that image permits one common partial identity and a finite kernel scaling. Sorting by decreasing $a_i/b_i$ gives the vertices, and one mode bit beyond $2k(m+n_1+n_2)$ scalar bits joins neighbors. This settles the conditional support problem for two planes. In higher rank the selected-set conditions depend on the actual common axes. The [older least-scale theorem](../../../tc-overnight/shared/theory/nonflat-spectra.md) already pays the entrywise common-minimum target. The row estimate strengthens the norm used there. General weighted support, deterministic interiors and [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain open here.

## Replay

Both supplied transcripts matched byte for byte under Python 3.11.15. The [new rational checks](check.py) verify the extra row, overlap and the examples in the separate note. Run from the repository root.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/reviews/cap-interlace
shasum -a 256 -c "$d/inputs.sha256"
for p in artifacts/tc-followup/{axes,reviews}/row-cost "$d"
do
  (cd "$p" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$p/check.py" | diff -u "$p/check.txt" -
done
~~~
