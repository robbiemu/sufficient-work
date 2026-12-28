# Independent review of the paired-plane budget laws

I support the three proofs at manifest SHA-256 `84d4974398f5a11ff190e1de2e21853e0c566045846c9211e800b4683176eff0`. For two rank-two products with equal positive folds and the larger singular directions on the same reducing plane, a single comparison decides whether larger-first is optimal at every budget. Equal ordinary angles through $\arctan(3/4)$ admit a full deterministic answer for both ratios at least two. The row and terminal estimates also give a full example with two different folds. This is an internal AI review. [Pinned evidence](../principal-angles/SHA256SUMS)

The model assumes operator norms at most one, free real transforms, adjacent in-range ternary rounding, one shared weight decode and unbiased products. The active planes lie in the shared factor's image. Extending the output axes through that image allows one partial-identity lift. Private rotations separate the singular columns at any compatible width. Conditional mixtures use one mode bit and two supplied transform sets. [Model and lift](../../../tc-overnight/shared/theory/nuclear-axes.md#model)

## What decides the order

Write $A,r$ for the two ratios, $p$ for the common fold, $w=f(p)$, $F(y)=f(p-f^{-1}(y))$ and $g=w-F$, with $f(x)=\cos x+\sin x-1$. Costs are excesses above each nuclear floor divided by the smaller singular value. The rank-two bound charges the row excess $d_t$ plus $(a_t-1)b_t$ for the leading line. If $d_t<b_t$, the high coordinate rows force opposite line and row charges of at least $F(d_t)$ and $w+F(d_t)$, respectively. A plane split then dominates that pair. This justifies using $d_t\ge b_t$ on both sides. [Saved rank-two bound](../../../tc-overnight/shared/theory/same-order.md)

At $B\le w$, the feasible triangle gives maximum saving $\max\{g(B),A g(B/r)\}$. At $B=w$ this requires $A g(w/r)\ge w$ for larger-first. For sufficiency, the nonnegative series for $g$ makes the interior second derivative of $\log g(e^v)$ a variance. For $t=F(w-z)$, $c=\cos p$ and $s=\sin p$, the ellipse becomes

$$
 z+2st+2c(c-s)t/z+t^2/z=2c.
$$

The left side increases with $t$ and has convex sublevel sets in log coordinates. Thus $g(y)/g(y/r)$ increases weakly in $y$ and $F(w-\gamma z)/F(w-z)$ increases weakly in $z$ for $r\ge1$, $0<\gamma<1$. Continuity covers $p=\pi/4$. Piecewise convexity reduces the middle saving to the endpoints and the row-cost knots $w,2w$. The first ratio bounds the zero endpoint, the second bounds the $w$ knot, and $A g(w/r)\ge w$ funds the extra unit at $2w$. Since $A\ge r$, inversion gives the terminal arc. Swapping the tasks gives the smaller-first test. Positive prices give the lower bound $w[\min(\lambda_1,\lambda_2)+\min(\lambda_1 A,\lambda_2r)]$, attained by the endpoint modes. The saved outer arcs assumed $A=r\ge2$ and the randomized result assumed $A=r$. [Order proof](../principal-angles/same-order.md)

At $p=\arctan(3/4)$, take $r=13/10$. A rotation with cosine and sine $(12,5)/13$ spends $w=2/5$ on the larger plane and saves $A(12/65)$. At $A=13/6$ both orders cost $13/15$. The two-mode mixture costs $3/5$ at that same budget. At $A=2$ the larger-first and smaller-first costs are $54/65$ and $52/65$, respectively. [Exact replay](check.py)

## The acute middle interval

The saved proof covered arbitrary ratios of at least two through $\pi/6$ and equal ratios through $\arctan(3/4)$. The extension uses the same conditional single-task estimate. Its rational interval certificate reproduced both covers. When the two projected frames are paired at equal ordinary angle $p$, their cross matrix is $\cos p$ times an orthogonal matrix. Its diagonal entries therefore have equal absolute values. [Saved proof and certificate](../../../tc-overnight/shared/theory/same-middle.md) · [Extension](../principal-angles/acute.md)

For an independent margin, set $l=1/A\le h=1/r\le1/2$, $\delta=\pi/2-2p$ and $K(y)=y+F(y)-w$. The maximum of $\min\{K(b),K(b-hw)\}$ occurs at $b_*=F(b_*-hw)$ by involution and the increase and decrease of $K$ around its maximum. With $t=p/2-f^{-1}(b_*-hw)$, the identities at the crossing give $\sin t=hw/(2f'(p/2))$. Since $2(1-\cos t)\ge\sin^2t$,

$$
 K(b_*)\le K_{\max}
 -\frac{(1+f(p/2))w^2}{4 f'(p/2)^2}h^2
 <13/100-3h^2/40.
$$

Indeed $p\ge\pi/6$ gives $1+f(p/2)>6/5$, $w>9/25$ and $f'(p/2)^2\le1/2$. Also $f(\delta)\ge6/25$ and $w-f(\delta)\le4/25$. For $l\le5/11$ the first candidate alone leaves margin above $1/1100$. For $l\ge5/11$, adding the shift $(h-l)w$ and subtracting the available $(1-l)f(\delta)$ leaves at most

$$
 13/100-3h^2/40-(1-h)6/25+(h-5/11)4/25.
$$

This increases up to $h=1/2$, where it equals $-13/8800$. These comparisons cover the full remaining range.

**A mixed-angle interior case.** With standard axes $e_i$, take first lines $e_1,e_3$ and second lines $u=(4,3,0,0)/5$, $v=(0,0,3,4)/5$. Both leading lines have the common nearest output coordinate $e=(12,4,0,1)/\sqrt{161}$. Their distances satisfy $\cos(\eta_1+\eta_2)=127/161>3/5$. Orthogonally removing the projected $e$ leaves lines $e_3$ and $(-u+15v)/\sqrt{226}$. Their cosine $9/\sqrt{226}$ is below $3/5$, so their fold is strictly below $p$. The replay completes $e$ to a basis and checks $w<E_t<a_t w$ and $d_t\ge b_t$ for $A=9,r=10$. Both order tests fail. This locates the equal-ordinary-angle hypothesis in the acute reduction. The optimal mixed-angle frontier in this regime remains a separate question. [Basis and exact inequalities](check.py)

## Rows and different folds

For a rank-$m$ projector let $k$ count diagonals above $1/2$. The endpoint chords for the high deficits and low masses give $d(S)\ge(\sqrt2-1)|m-k|$. Below the cutoff, $k=m$ and the total high deficit is at most $1/2$. The complementary row blocks share the same positive squared sines. Concavity on their diagonals then gives the stated angle-sum estimate. At the cutoff, $k=m-1$ permits exactly two half-mass rows on the remaining line. The strict high-row rule excludes $k=m+1$. The cutoff is sharp from above. The line $(n,n,1)$ has every diagonal below $1/2$, while its excess $(2n+1)/\sqrt{2n^2+1}-1$ tends to $\sqrt2-1$. Weighting the row inequality by the directional mean of the normalized singular values, which is at least one, gives the claimed general-spectrum converse. [Row proof](../principal-angles/row-geometry.md)

Moving to the coordinate space shortens the folds in total by at most the sum of ordinary angles of the move. This gives the two unit charges for either ordinary orientation of each equal fold. For $0<q<P\le\pi/4$ with the heavy scales on $q$, put $v=f(q)$ and $W=f(P)$. Concavity puts the first shortening on $q$. After $q$ is used, the charge is at least $f(P+q-f^{-1}(d_2))$. This proves the first arc through $B=rv$ under $rv<f(\min(q+P,\pi/4))$ and $A g_q(v/r)\ge v+W$, where $g_q$ uses fold $q$. [Row proof](../principal-angles/row-geometry.md#two-different-folds-and-larger-scales-on-the-smaller-fold) · [Angle perturbation](../principal-angles/review.md#perturbing-and-folding-the-angles)

In the $A=14,r=3/2$ example, the saved terminal test allows the other task-2 ratio to exceed one. Its starting determinant is $99/10000$ and both diagonal slopes are positive, joining the arcs at $B=9/25$. Complement just the heavy ordinary angle and the terminal matrix's second diagonal becomes $-9/50$ at $z=1/3$. The first-interval certificate still applies to that orientation. [Terminal test](../../../tc-overnight/shared/theory/weighted-dual.md#a-test-for-the-last-interval-with-any-number-of-planes)

## Reproduction and settlement

Python 3.11.15 reproduced both submitted example transcripts and the saved scalar certificate byte for byte. The independent standard-library replay checked 500 rational common and private rotation configurations using the ellipse inequality in both excesses. It covers extra output and private coordinates, conditional supporting prices, the two strict angle obstructions and the exact examples above. [Input manifest](inputs.sha256) · [Replay output](check.txt)

    set -eu -o pipefail
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
    prior=artifacts/tc-followup/reviews/principal-angles
    audit=artifacts/tc-followup/reviews/plane-challenge
    theory=artifacts/tc-overnight/shared/theory
    shasum -a 256 -c "$audit/inputs.sha256"
    (cd "$prior" && shasum -a 256 -c SHA256SUMS)
    python3.11 -B "$prior/check.py" | diff -u "$prior/check.txt" -
    python3.11 -B "$prior/unequal_check.py" | diff -u "$prior/unequal_check.txt" -
    python3.11 -B "$theory/certify_same_middle.py" | diff -u "$theory/certify_same_middle.txt" -
    python3.11 -B "$audit/check.py" | diff -u "$audit/check.txt" -
    (cd "$audit" && shasum -a 256 -c SHA256SUMS)

The results identify exact deterministic costs and conditional mixtures for the stated scalar model. Sharp unequal-fold priority criteria, other spectra, positive finite-rate vector and nested-lattice distortion, overload, and rates charging the transforms remain open at the scope of this review. [Open Problem 4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)
