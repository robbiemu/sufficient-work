# When the joint image suffices at rank width

For the [conditional ternary model](../../../tc-overnight/shared/theory/nuclear-axes.md#model) there are two further ways to attain the entrywise lower bound at the supplied inner width. The first uses a totally unimodular basis of the oriented image or row space. The second uses random draws of both factors and covers **every orientation** if the joint operator norm is small enough. Both work down to width equal to joint rank.

This follows the [deterministic operand plan](../../plans/deterministic-words.md). The [earlier width review](../../reviews/frame-width/review.md#a-sharper-boundary-for-the-example) already gave the width-14 simplex construction at the second floor. It is an instance of the first test. Scaling the pair by $1/16$ gives an all-budget example of the second test.

## Contract and orbit

Write $B=[B_1\ B_2]$, $n=n_1+n_2$, $C_i=AB_i$, $C=AB$ and $\|C_i\|_{\rm op}\le1$. The supplied shapes are $m\times k$ and $k\times n$. Fix orthogonal axes $L,R_i$ before rounding and form
$$
 A'=LA,\qquad B'=B\,\operatorname{diag}(R_1^\top,R_2^\top),\qquad
 T=A'B'=[T_1\ T_2].
$$
A single real invertible gauge $G$ gives centers $X=A'G$, $Y=G^{-1}B'$ in $[-1,1]$. Each scalar rounds to its floor or ceiling with the correct mean. The sender sees both inputs. Couplings are arbitrary subject to $\mathbb E[UV]=T$ for the decoded factors, using the same $U$ twice. All guarantees hold conditional on the fixed design. The axes and gauge are free real side information. Every field, including constants and padding, costs two bits, totaling $2k(m+n)$. Choosing transforms, coordinating draws and applying the transforms require separate work.

Since $Z^2\ge |Z|$ on integers,
$$
 D_i=\mathbb E\|UV_i-T_i\|_F^2\ \ge\ F_i(T)=\|T_i\|_{1,e}-\|C_i\|_F^2 ,
$$
where $\|\cdot\|_{1,e}$ sums absolute entries. Given the product means, equality in both tasks holds exactly when each output entry lies between the floor and ceiling of its target almost surely. In particular every target zero must stay zero.

Put $(a,b,r)=(\operatorname{rank}A,\operatorname{rank}B,\operatorname{rank}T)$. The [rectangular orbit](../../../../drafts/gauge-floors.tex) requires exactly
$$
 XY=T,\qquad \operatorname{im}X=\operatorname{im}A',\qquad
 \operatorname{row}Y=\operatorname{row}B'.                         \tag{1}
$$
Necessity is immediate. Conversely $Yv\mapsto B'v$ is an isomorphism by equality of kernels. It intertwines $X,A'$ and thus identifies the intersections of the respective images of $Y,B'$ with $\ker X,\ker A'$. Extend the restriction to an isomorphism of the full kernels. The two maps agree on the overlap. On the remaining $a-r$ directions match lifts through $X,A'$ of the same basis complementary to $\operatorname{im}T$ in $\operatorname{im}A'$. This gives $G$ with $GY=B'$ and $A'G=X$.

Any rank-$r$ factorization through $r$ slots already spans both spaces of $T$. Append $a-r$ orthonormal image complements with zero input and $b-r$ orthonormal row complements with zero weight to satisfy (1). This fits since $b-r=\dim(\operatorname{im}B'\cap\ker A')\le k-a$. Round the complements adjacently and pad with zeros. Every added product vanishes identically. This also handles $r=0$.

## A basis criterion in the specified coordinates

A matrix is totally unimodular (TU) if every square minor is $0$ or $\pm1$. For a $d$-space $S\subseteq\mathbb R^m$ the following are equivalent.

1. $S$ has a TU column basis.
2. All nonzero maximal minors of any column basis of $S$ have the same absolute value.
3. Every $t\in S\cap[-1,1]^m$ is the mean of integer draws in $S$ between $\lfloor t\rfloor$ and $\lceil t\rceil$ coordinatewise.

A change of basis multiplies all maximal minors by one common determinant, proving $1\Rightarrow2$. For a basis $H$ choose any invertible row submatrix $H_P$ of order $d$ and put $F=H H_P^{-1}$. Then $F_P=I_d$. Under 2, all maximal minors of $F$ are $0,\pm1$. In row order $F=[I_d;D]$, every square minor of $D$ extends to a maximal minor by adding the complementary identity rows. All other minors reduce by expanding identity rows. Hence $F$ is TU. Using $[-D^\top;I]$ shows that $S$ qualifies exactly when $S^\perp$ does. In particular a hyperplane qualifies exactly when its normal has equal nonzero coordinate magnitudes.

**Rounding proof.** For $t=Fy$, take $y=t_P$. The polytope
$$
 \lfloor y\rfloor\le z\le\lceil y\rceil,\qquad
 \lfloor t\rfloor\le Fz\le\lceil t\rceil
$$
contains $y$. Adding signed copies and unit rows preserves TU by determinant expansion. Each vertex solves $d$ independent tight equations of determinant $\pm1$ and integral right side, so is integral. The bounded polytope expresses $y$ as a mixture of vertices. Indeed one can move in a null direction of the active rows to the two endpoints, split the mean and recurse with increasing active rank. Drawing $z$ from that mixture proves 3 via $Fz$. This uses the classical [Hoffman–Kruskal integrality argument](https://www.jstor.org/stable/j.ctt1b9x27g).

**Converse at arbitrarily small scales.** If 2 fails, take $P$ maximizing $|\det H_P|$. All entries of $F$ have magnitude at most one by row replacement. Some column $v$ contains a nonintegral entry, since otherwise all maximal minors would be integers of magnitude at most one. Any member of $S$ supported inside $\operatorname{supp}v$ is a multiple of $v$ by its pivot coordinates. The only ternary such vector is zero. Hence $t=\epsilon v$, $0<\epsilon\le1$, fails 3. In fact any integer draw $Z\in S$ of mean $t$ incurs excess at least $\epsilon$. At each outcome the nonnegative integer
$$
 \sum_i \big(Z_i^2-\operatorname{sign}(t_i)Z_i\big)
$$
dominates $|Z_j|$ at the unit pivot $v_j=1$. For $|Z_j|\ge2$ its own term suffices. For $|Z_j|=1$ the sum cannot vanish by the support argument. Take expectations.

## Applying the criterion

Suppose $\operatorname{im}T\subseteq S\subseteq\operatorname{im}A'$ with $S$ as above. In $d$ slots take $X_0=F$ and $Y_0=T_{P,:}$. These centers are in range and $X_0Y_0=T$. Keep $F$ deterministic and apply the rounding proof to each column of $Y_0$. This attains both $F_i(T)$. Since $\operatorname{row}Y_0=\operatorname{row}T$, the completions in (1) now need just $a-d$ and $b-r$ slots. The entire weight is deterministic if $d=a$. When only $T$ is prescribed, $L$ may be adjusted on the orthogonal complement of the joint image to accommodate any such $S$ of dimension at most $a$ containing $\operatorname{im}T$.

Likewise $\operatorname{row}T\subseteq S\subseteq\operatorname{row}B'$ suffices by applying the argument to $T^\top$ and exchanging the factors. Only the entry bound is needed for this construction. The active inputs are deterministic. The completion counts are $a-r$ and $b-d$. This uses the **concatenated** row space. The transpose constructs one pair of decoded matrices in the given axes, split into tasks afterwards. It grants no rotation mixing private blocks.

**Exact universal statement.** Fix two $r$-spaces $S,W$ for the image and row space at $k=r$. Every target with these spaces and the stated norm limits can attain both entrywise bounds with at least one deterministic operand if and only if $S$ or $W$ satisfies the criterion. Here the operand on the input side means the entire concatenation. The deterministic side and gauge may depend on the target.

For necessity, if both fail, take bases $F,H$ normalized at pivots of maximum absolute determinant as above. Choose a permutation matrix $P_0$ matching one column of $H$ having a fractional entry to such a column of $F$. Then $T=\epsilon F P_0 H^\top$ has the prescribed spaces and satisfies both norm bounds for small $\epsilon>0$. At the corresponding pivot column and row it contains the two obstructing vectors scaled by $\epsilon$. A deterministic weight equals its center by unbiasedness, so every decoded column stays in $S$. A deterministic input similarly confines all decoded rows to $W$. Either choice forces positive excess. If the weight alone must be deterministic, the same argument with any pivot-normalized $H$ makes the criterion on $S$ necessary.

One specific target can be easier. If $S$ has a ternary basis with an identity pivot, even without TU, deterministic-weight attainment at $k=r$ is equivalent to each column $t$ lying in the convex hull of the integer vectors in $S$ between its floor and ceiling. Necessity follows from confinement to $S$. For sufficiency use that basis and read the input labels at the pivots of each sampled output. The pivot means and adjacent supports are then automatic.

## When both operands are random

There is a separate sufficient test with no restriction on the two spaces. Factor $T=XY$ through $r$ slots. Suppose each row of $|X|$ sums to at most one and
$$
 c_\ell+\max_j |Y_{\ell j}|\le1,\qquad c_\ell=\sum_i |X_{i\ell}|. \tag{2}
$$
Use a signed partial permutation for $U$, with edge $(i,\ell)$ present with probability $|X_{i\ell}|$ and sign from $X$. Such a law exists because the nonnegative matrices with row and column sums at most one have integral vertices. In the incidence matrix of these constraints negate one side of the bipartition. Any square minor has a column with at most one nonzero, enabling expansion, or all its columns sum to zero. Thus the same TU proof applies.

For each $(i,j)$ assign mass $|T_{ij}|$ among terms $X_{i\ell}Y_{\ell j}$ of the target sign, giving each a mass $h_{i\ell j}\le |X_{i\ell}Y_{\ell j}|$. This is possible by summing the signed terms. Assign zero throughout at target zero. Draw $V_{\ell j}$ as zero or the sign of $Y_{\ell j}$ with the following conditional activation probabilities.

* If slot $\ell$ is assigned to $i$, use $h_{i\ell j}/|X_{i\ell}|$.
* If unused, use $(|Y_{\ell j}|-\sum_i h_{i\ell j})/(1-c_\ell)$, omitting this case at $c_\ell=1$.

The second numerator is nonnegative by the individual caps and is at most $1-c_\ell$ by (2). These choices restore every input marginal. At most one term is active per output row, so each output entry has the desired sign with probability $|T_{ij}|$ and vanishes otherwise. Finish with (1). One can again transpose. This coupling permits dependence between factors.

**A uniform norm test.** For $r>0$ let $d$ be the smaller of the numbers of nonzero rows and columns of $T$. It suffices that
$$
                        4\sqrt d\,\|C\|_{\rm op}\le1.                \tag{3}
$$
Transpose if needed so the number of nonzero rows is $d$. For an orthonormal column basis $J$ of the row space use $X=2TJ$, $Y=J^\top/2$, so $XY=TJJ^\top=T$. Every column of $X$ has absolute sum at most $2\sqrt d\,\|T\|_{\rm op}$ and every row at most $2\sqrt r\,\|T\|_{\rm op}$. Both are at most $1/2$ and $\|T\|_{\rm op}=\|C\|_{\rm op}$. This proves (2).

With $d$ replaced by $\min(m,n)$ the test covers all axes. To price **every** second-loss ceiling $s$ it suffices to use $d=\min(p,w_1+w_2)$ from the [reviewed frame reduction](../../reviews/frame-width/review.md#converse-and-feasibility), since an optimizer of [the entrywise program (W1)](../finite-width.md#data-and-precheck) exists with at most these active widths. Below $N_2=\|C_2\|_*-\|C_2\|_F^2$ the ceiling is impossible by the nuclear triangle inequality. Otherwise the deterministic-axis optimum is exactly $\min\{F_1(T):F_2(T)\le s\}$ over the allowed orientations under this uniform test. Feasibility follows by singular axes for task 2, and compactness gives a minimum. More generally at an individual budget one qualifying minimizer suffices. At a single qualifying orientation, its own pair is attained, with global optimality requiring a matching lower bound.

## Examples and boundary

**A cycle of differences.** Take $F$ with four identity rows followed by $e_i^\top-e_{i+1}^\top$ cyclically. Use $Y=[3I_4\ R]/16$ with $R$ the cyclic right shifts of $(2,1,0,-1)$. At $T=FY$ both tasks have rank four, $\|T\|_F^2=45/64$, and all three [prior width tests](../finite-width.md#data-and-precheck) fail at $k=4$ since $p=w_1+w_2=8$. Keep $F$ deterministic. Round each potential $y$ to $\lfloor y+u\rfloor$ for one common uniform $u\in[0,1)$. Each difference then rounds adjacently too. The pair in these axes is $(117/64,71/32)$ at 128 bits.

**A four-row failure.** Let $H$ have rows $(1,0),(0,1),(1,1),(1,-1)$ and $T=tHH^\top$ with the first two columns in task 1. Use $m=n=4,k=2$ and $0<t\le1/12$. Both spaces fail the criterion by minors of magnitude one and two. The centers $X=H/6,\ Y=6tH^\top$ satisfy (2). For $t=1/24$ condition (3) holds at equality since $H^\top H=3I$. At $t=1/12$ (3) fails. The attainable pair throughout is
$$
                     (6t-6t^2,\ 8t-12t^2).
$$
With either operand deterministic, the exact second cost in these axes increases by $4t$ even with the first budget unrestricted. For deterministic weight each decoded column is $(p,q,p+q,p-q)$ with integer $p,q$, hence squared length $3(p^2+q^2)$. In task 2 the pivot means have magnitude $t$ each, so the two columns cost at least $12t$ before subtracting the squared target norm. For deterministic inputs the same relation holds across each row, and the last two entries have squared sum $2(p^2+q^2)$. The absolute pivot means across rows sum to $6t$, giving the same bound. Ordinary adjacent rounding with factors $H,tH^\top$ or their exchanged transposes attains both this bound and the first cost. All policies charge 32 bits. At $t=1/24$, the fixed-axis ceiling $5/16$ is feasible with both operands random, whereas either deterministic restriction needs at least $23/48$.

**The simplex at width 14.** Use the [original products](../two-product-obstruction.md#one-budget-and-two-products) multiplied by $\lambda$ with $0<\lambda\le1$. Their joint image is $\mathbb R^{10}\oplus\mathbf1^\perp$ in 15 rows. A TU basis is $\operatorname{diag}(I_{10},[e_1-e_5,\ldots,e_4-e_5])$, with the first fourteen rows pivoting. This realizes the original orientation at every admissible width for any supplied pair with these products. In particular at $k=14$ the two exterior ranks must equal 14. The last row is minus the sum of the preceding four. Rounding all four incidence rows with a common Bernoulli of mean $\lambda/128$ keeps both signs of every edge paired.

At the second floor the exact pair is
$$
 \left(\frac{165\lambda}{32}-\frac{10245\lambda^2}{4096},
       \frac{55\lambda}{16}-\frac{385\lambda^2}{256}\right).
$$
Indeed reaching that floor forces the second target to have at most one nonzero per row and column by saturation of a nuclear dual contraction. Its distinct positive singular values pin ten left axes. The [reviewed simplex minimum](../../reviews/simplex-price/review.md#prices-under-conditional-product-means) bounds the first entrywise norm by $165/32$ from below at unit scale, requiring all five remaining axes. Scaling multiplies every entrywise cost by $\lambda$ and squared norms by $\lambda^2$. Rank excludes smaller width. The charge is $70k$ bits, giving 980 at width 14, 1050 with the original width-15 identity and 8120 at width 116. These compare different supplied factorizations. A gauge preserves width. The [earlier sufficient tests](../finite-width.md#example-and-boundary) all fail for $k=a=b=r=14$, as $p=15$, $w_1+w_2=20$, and the third threshold is 116.

At $\lambda=1$ this recovers $(10875/4096,495/256)$ at the second floor. This policy remains feasible at larger ceilings. Its optimality there does not follow. At $\lambda=1/16$ the joint squared operator norm before scaling is at most $1/4+5/128^2+100/256<1$. Thus (3) with $d=15$ gives the exact entrywise program at **every budget** for the scaled width-14 pair. Can one certify a qualifying minimizer at every intermediate ceiling of the unscaled pair?

## Replay and scope

The [exact checks](check.py) test both endpoints of the two-pivot coupling interval on a quarter grid for 81 normalized bases. A forbidden cell has probability affine in the coupling parameter, so the endpoints suffice. Further checks cover the cycle, its transpose, rectangular completions under a shear, partial sign cancellations in (3), the failure above and both simplex scales. They verify scalar means, product means, output support for the attaining laws and expected losses. The [transcript](check.txt) illustrates the proofs. This is a local result for [GaugeFloors](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). Priced transforms, clipping, streaming and averaged-only product guarantees are outside its scope.

Run from the checkout root with Python 3.11 and its standard library.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/axes/network-width
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~
