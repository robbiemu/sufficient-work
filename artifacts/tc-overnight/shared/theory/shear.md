# When can one change of basis realize every clipping choice?

**A precheck.** Start with two frozen candidate reconstructions for each group of weight rows. For each group form the difference of its two candidate words. Ask whether allowed linear perturbations of the weights can independently change their inner products with those differences. This is a rank test, before comparing any product errors. If it passes for the shears below, every pattern of strict nearest choices is attainable. With a size limit there is one more test, the minimum norm needed to put every group exactly on its bisector. That one number is the sharp threshold for **all** strict patterns.

This applies to a batch of narrow calibration inputs being served by much wider weights. For example, to fix 64 activation columns of width 896, the last 65 coordinates already supply a nonzero direction perpendicular to all of them. A rank-one change using this direction still has 831 adjustable entries. Even a 4,864-output expansion has only 76 comparisons when using 64-row groups. The dimension count makes the rank test plausible. It does not imply that the rank test passes.

## Contract

Use $A\in\mathbb R^{m\times k}$ and $B=[B_1\ B_2]\in\mathbb R^{k\times r}$. Disjoint output groups have two candidate weight blocks each, $U_{i0},U_{i1}$. Keep the other rows zero in each block for inner products. Each candidate is fixed **before** choosing the basis. For example, the [measurement](../../plans/shear.md) uses the two scale and saturation rules of the [W4A8 contract](../solver.md), applied to $A$. Alternative words can also come from a public fixed vector book. The joint encoder knows the entire batch. Decoder inputs are the selected weight blocks, shared across both products, and the usual compressed inputs $V_j=Q_j(B_j)$. No decoder input can depend on the basis except through these discrete fields. In the W4A8 case transmit $m(4k+16)+r(8k+16)$ bits including scales. Source-specific candidates are sent as actual words and scales. A decoder using an arbitrary supplied public book needs its storage and the index bits instead.

Let $\mathcal Z$ be a real linear space of matrices $Z$ with $ZB=0$, $Z^2=0$ for every member. At each group quantize $(AG)_i$ by Euclidean nearest distance to the two fixed blocks, preferring recipe 0 at equality. Use $G=I+Z$. Then $G^{-1}=I-Z$, $G^{-1}B=B$ and $AGG^{-1}B=AB$. Thus even ties in **activation** quantization stay unchanged. Decoded products are $UV_j$ and errors are $\|AB_j-UV_j\|_F^2$. Nothing here requires an inverse for $A$ or independent columns of $B$. Nothing authorizes rounding the entries of $AG$ to an unrestricted grid, refitting scales after the shear, or requiring nearest $UV_j$ instead of nearest factors.

One practical family uses two disjoint sets of coordinates, called left and right, of sizes $n,\ell$. Take the only nonzero block $Z_{LR}=F$ with $FB_R=0$. Here $B_R$ denotes the right rows of $B$. One may further require the rows of $F$ to be in a fixed $s$-dimensional subspace perpendicular to the columns of $B_R$. A basis matrix $V\in\mathbb R^{\ell\times s}$ then gives $F=MV^\top$ with $M\in\mathbb R^{n\times s}$. Such a shear has rank at most $s$ after subtracting the identity. When $s=1$ this reduces to one vector of adjustable coefficients. All bases may be chosen after seeing the calibration inputs but must be fixed before comparing patterns in this family. All uses of the word rank for the perturbation refer to $Z$.

## The threshold and the case of equality

Write $g\ge1$ for the number of groups. For $H_i=U_{i1}-U_{i0}$ put
$$
 d_i=\tfrac12\left(\|A_i-U_{i1}\|_F^2-\|A_i-U_{i0}\|_F^2\right),
 \qquad (TZ)_i=\langle A Z,H_i\rangle_F.
$$
Use the same group restriction in each norm. Recipe 1 wins exactly when $(TZ)_i>d_i$. Indeed the new squared-distance difference is $2(d_i-(TZ)_i)$. Let $T^*$ be the adjoint into $\mathcal Z$ with its Frobenius metric. Set $K=TT^*$.

**Theorem.** With no size bound, all $2^g$ strict patterns are possible if and only if $T$ has row rank $g$. This is also necessary if ties prefer 0. With full rank, set
$$
 h=K^{-1}d,\qquad Z_0=T^*h,\qquad R_*^2=d^\top h .
$$
With $\|Z\|_F\le R$, $R\ge0$, all strict patterns are possible exactly when $R>R_*$. With ties preferring 0, all patterns are possible also at $R=R_*$ **exactly when every component of $h$ is negative**. If $R<R_*$ some pattern is impossible with this tie rule.

**Proof.** If $T$ is deficient, choose $w\ne0$ with $w^\top T=0$. On the support of $w$, a pattern requesting the sign of $w$ in $TZ-d$ forces $w^\top(TZ-d)\ge0$. The opposite forces it to be nonpositive. At least one inequality is strict even with the prescribed ties. The left side is constant. Thus the patterns cannot both be issued. This argument also covers identical words.

For full rank, $Z_0$ puts all groups at equality and has minimum norm there by orthogonality to $\ker T$. For any desired signs $\sigma\in\{-1,1\}^g$, use
$$
 Z=T^*K^{-1}(d+\epsilon\sigma).
$$
For a sufficiently small $\epsilon>0$ this works with any larger radius, giving all signed half-gaps exactly $\epsilon$. With rational data, a rational radius and a rational basis of the allowed shear space, halve from one until within budget for a rational construction. More generally the minimum squared norm to change the margins from zero to $u$ is
$$
 R_*^2+2h^\top u+u^\top K^{-1}u. \tag{1}
$$
Require $u$ to have the sign of $h$ on its support. Even with equality allowed for bit 0 this costs at least $R_*^2$ and at equality forces $u=0$. Thus strict coverage fails at equality, and weak coverage can survive there only if there is just one such pattern and it is all zeros. This requires every $h_i<0$, including the exclusion of zero components. Conversely, in that case the all-zero choice is issued at $Z_0$. Every other pattern includes some 1. Give such a coordinate a positive margin and the others sufficiently small margins of their required signs, making $h^\top u<0$. Scaling $u$ down now suffices by (1). This includes all cases of the theorem. When $d=0$, only the all-zero pattern can be issued at radius zero.

**Conditioning.** For the rectangular block family let $a=\|F\|_2$. The spectral condition number of $I+Z$ is
$$
 \kappa_2(I+Z)=\left(\frac{\sqrt{4+a^2}+a}{2}\right)^2 .
$$
Orthogonal changes within the two halves reduce to two-by-two shears with the singular values of $F$. Each has determinant one and squared singular values of sum $2+a_i^2$. The largest pair gives the formula. Thus an $R$ cap implies the same bound with $R$ in place of $a$. At rank one this is sharp. More generally for any norm on $\mathcal Z$ with a closed ball, the full-rank threshold for strict coverage is the minimum of that norm on $TZ=d$. Indeed the image of the ball is compact convex and meets all strict orthants around $d$ exactly when $d$ is interior, by separation. Under surjectivity, a smaller-norm solution gives an interior point. Conversely an interior point $d\ne0$ permits a slightly larger multiple of $d$ in the image, hence a smaller-norm preimage for $d$. The zero-radius case is immediate. This also gives the strict coverage criterion under a direct condition-number cap via the operator norm for block shears. A Frobenius **failure** alone need not imply failure for a given condition number.

## Computing the test and using it at any budget

For the unrestricted block shear take $P$ to be orthogonal projection off the columns of $B_R$. For the restricted rectangle use projection onto the chosen subspace, $P=V(V^\top V)^{-1}V^\top$. Let $A_L$ denote the left columns of $A$. The adjoint columns are
$$
 C_i=(A_L^\top H_{i,R})P,\qquad K_{ij}=\langle C_i,C_j\rangle_F .
$$
Only the participating rows of each factor are needed. In particular for single rows this Gram matrix is the entrywise product
$$
 (A_L A_L^\top)\ \odot\ (H_R P H_R^\top),\qquad H=\sum_i H_i .
$$
For tiles sum the row coefficients and offsets, then form their Gram matrix, equivalently sum its row-pair blocks. For rank alone use the $g$ flattened matrices $A_L^\top H_{i,R}V$, without orthonormalization. The linear map on $M$ has exactly these rows. A nonzero rational minor certified by reduction modulo any prime with valid denominators suffices. No floating rank tolerance gives this conclusion.

With $s$ independent right vectors one needs $ns\ge g$. For a design reserving $r+s$ coordinates on the right, $s(k-r-s)\ge g$ is the first dimension test. A left-space degeneracy can still make the test fail. If the single-row test passes, summing its coefficients over any partition preserves independence. Any strict pattern on grouped rows is obtained by giving each member the same sign. One shearing proof can therefore serve many grouping policies.

Under strict coverage, compute the attainable cost pairs exactly as in the [all-budget proof](../solver.md). The decoder fields imply the lower bound obtained by allowing free choice of one recipe per group. For any feasible second-error budget take the last covered Pareto point on that staircase and realize its mask by the formula above. Below the second-error floor there is no feasible assignment. The same proof transfers an optimality certificate at a single budget even if the full staircase has not been computed. If randomization may choose a fresh shear for each realized mask, the corresponding expected-loss curve transfers too. One fixed basis and deterministic nearest tie resolution do not generate such a mixture.

A failed coverage test does not decide a specific budget. For the Frobenius ball there is a finite exact alternative on rational data. For each mask consider the weak half-spaces in $\mathcal Z$ for that mask and require strict signs where bit 1 wins. Test the linear constraints with these strict signs by linear programming, introducing a common margin $0\le\delta\le1$ on the strict rows. Require feasibility and positive maximum margin. With no strict rows use $\delta=1$ if weakly feasible. For the weak polyhedron take the unique minimum-norm point $z$. It is the projection of zero on the affine equalities of its active rows, since all sufficiently small motions parallel to them in either direction are allowed. Enumerate independent subsets of rows, including the empty set, compute each equality projection and retain the least-norm one satisfying all weak tests. This returns $z$. The mask is attainable if $\|z\|_F<R$, or at equality exactly when $z$ itself passes the strict tests. For a smaller norm interpolate slightly toward a linearly feasible strict point. Above the cap no other point suffices. The uniqueness claim follows from strict convexity of squared norm. For an unbounded shear omit the norm step. Sorting the surviving masks by the two errors gives the exact staircase, with the discarded masks and linear or projection tests supplying the converse. This algorithm can be exponential in the number of groups. Dropping partial masks just because of domination in error need not preserve coverage when the rounding conditions couple the groups.

**Cost.** The fixed factors and both candidate blocks cost $O(mk+kr)$ entries before any products are compared. A column basis of a full right block and projection of all rows take $O(\ell r^2+m\ell r)$ field operations after ignoring dependent columns. The row Gram uses $O(m^2(n+\ell))$ operations and $O(m^2)$ further storage. For tiles one can instead form $g$ normals in $O(mn\ell)$ and pay $O(g^2 n\ell)$ to form the smaller Gram. The dense test and solve on $K$ cost $O(g^3)$ operations. Once its factorization is retained, a solve, linear combination of tile normals and exact checks cost $O(g^2+g n\ell)$ per margin vector when the normals are retained. Add the cost of constructing $AG$, rounding, and verifying the output if actually materializing the transform. A rank-one witness only requires $O(m(n+\ell))$ operations to apply, besides reading the other coordinates. These are field-operation bounds. Bit growth, model input, staircase construction and output verification remain chargeable. This is an encoder constraint with no claimed reduction in deployment work.

## Example and limits

Take $A=[1,0]$, $B_1=e_1$, $B_2=2e_1$, and the two weights $[1,0]$ and $[2,1]$. With $Z_{12}=z$ as the only permitted entry, $(TZ)_1=z$ and $d_1=1$. Both strict patterns first become possible for $R>1$, since at $z=1$ only the first wins the tie. Reversing the book makes both patterns attainable already at $R=1$. Moving just the second word to $[2,0]$ makes $T=0$ despite $ns=g=1$. Then no shear can give the second word. A rank failure need not obstruct the optimum. In this last example the first weight already gives both targets exactly when the activations are decoded unchanged.

For an actual loss obstruction take $A=[1,0]$, $B_1=B_2=e_1$, private decoded input $e_1$, and weights $[0,0]$ and $[1,2]$. The second has zero error on both products, but wins only for $2z>3/2$. At $R=3/4$ even the budget of zero is infeasible. At every larger radius both errors can be zero. These examples compare a particular shear family to the free menu. Wider gauge choices, future unknown inputs, coded bases at the decoder and changing quantizer books are separate problems under [Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10).
