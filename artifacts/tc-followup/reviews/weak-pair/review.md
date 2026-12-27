# Exact attainment with a weak private block

**Supported at the corrected revision.** For the padded rank-54 source in the [lower-bound note](../../axes/weak-pair/README.md), attaining the entrywise first price at the second nuclear floor requires $k=\Omega(\sigma^{-1/2})$ after optimization over the common gauge and all three outer axes. At $\delta=2^{-80}$ every attaining design needs at least **4,218,057 channels**, charging at least **1,265,417,100 scalar bits**. This internal Codex proof audit checks source manifest SHA-256 `cf2329a9dcfa5d7ad5c550fd472cabea93826203855baf215f115502c7a06f82`. [Source manifest](../../axes/weak-pair/SHA256SUMS)

## Source and singular values

The statement uses one joint sender, an invertible inner change, a common orthogonal output map and separate orthogonal input maps. Each real map is supplied free and fixed before the draw. The same rounded weight serves both products. All fields use in-range adjacent ternary rounding. Every pair of distinct fields is independent, including pairs across operands and across slots. A width-$k$ sample costs $2k(55+50+45)=300k$ bits. [Model](../../../tc-overnight/shared/theory/nuclear-axes.md#model)

Write $P_n$ for projection onto the centered subspace in $\mathbb R^n$. The incidences give $DD^\top=10P_{10}$ and $E^\top E=5P_5$. The regular orientation centers each column of $E$. The second product spans the 45 top directions. The bottom block $D$ then supplies nine further directions. Thus both factors of the specified rank factorization have rank 54, which zero padding and invertible gauges preserve. The first product has rank 49 and the second has rank 45.

For an additional check of the weak scale, take a centered $v\in\mathbb R^5$ and $x=D^\top Ev$. The Gram of $C_1$ on the basis $(x,0),(0,v)$ has diagonal entries $a^2+10b^2,5\delta^2$ and off-diagonal entries $b\delta,50b\delta$. The basis vectors have squared lengths in ratio 50. The characteristic polynomial is

$$
 (a^2+10b^2-s)(5\delta^2-s)-50b^2\delta^2 .
$$

Its lower root lies between $5\delta^2/2$ and $5\delta^2$ for sufficiently small positive $\delta$, by evaluation at both endpoints. These blocks account for eight dimensions. The other strong directions give eigenvalues $a^2$ on $\ker D$ and $a^2+10b^2$ on $D^\top(P_{10}\mathbb R^{10}\ominus\operatorname{im}E)$. The constant weak direction is the kernel. The second product's smallest singular value is $1/64$. Hence the least positive singular value across both individual products has the claimed scale. Both operator norms are below one at the explicit amplitude.

## Which axes attain the program

Pair independence gives the correct product means. The integer-output and nuclear bounds at $D_2=N_2$ force matching support in task two. Simplicity of its 45 positive singular values fixes the 45 strong output axes and all its private axes up to signed relabeling.

The second floor is feasible at every $k\ge54$. Rotate the bottom centered space onto nine coordinate axes and use the resulting 54 active coordinate vectors as deterministic weights. The active input rows then copy the oriented products, whose entries are in range by the operator norm bounds. This is a rank factorization of the oriented joint product and is reachable from the supplied factorization. Independent input rounding attains $N_2=34845/4096$. The orientation program's first price at that ceiling is $P=45a(1-a)+90b(1-b)+20\delta(1-\delta)$.

Split the rows of the first private turn as $R,S$ and put $h=|R|_1-45$. A row with absolute sum $1+u$ has maximum magnitude at least $1/(1+u)$. For $u<1/3$ these magnitudes exceed $3/4$, so they occupy distinct columns. Their signed coordinate distances are at most $3u$. Assigning the remaining rows unused columns costs at most $2+u\le7u$ per row. After this relabeling the off-diagonal rectangle of $S$ has the same squared Frobenius norm as that of $R$, by orthogonality. For the last square block of $S$, summing $(1-s_i)^2\le1-s_i^2$ over its singular values bounds the squared distance to an orthogonal $Q$ by the same quantity. The absolute-sum bound for $S-[0\ Q]$ follows from $7\sqrt{500}<160$. With column bounds 5 and 7 on the rotated incidences, the coefficient of $h$ in (2) is at least $197/1024$ for $\delta\le2^{-12}$.

Let $z$ be the Frobenius distance to the nearest signed inclusion of the bottom centered space. Comparison at that inclusion loses at most $\sqrt{50}\sqrt5\,z<16z$ in the weak term. The strong incidence surplus grows at least linearly in $z$. Locally the off-support absolute sum has trivial kernel on the isometry tangent space. Indeed a map annihilating every off-support difference in row $i$ has that row proportional to coordinate $i$. The length derivative for edge $ij$ gives $\alpha_i+\alpha_j=0$ for every pair, forcing all coefficients to vanish. The exact replay finds rank 80 for the off-support constraints and rank 90 after the length constraints, in 90 variables. Compactness and the equality case of the simplex bound extend the local estimate globally. [Simplex inequality](../../axes/simplex-price.md) · [Earlier audit](../simplex-price/review.md)

The previous numerical appendix at `c4ef27cfb7ab4e9a39cfddd4e3b5bec6b24529db7298ea91c18040a680bddf04` counted 35 five-sets per edge. Fixing the endpoints leaves eight vertices from which to choose three, giving **56**. The corrected revision counts all 252 five-sets and uses the resulting constants throughout. For global surplus $\eta<2^{-12}$ each local surplus $e$ is at most $56\eta<1/64$. While at least six rows remain, lengths all at least $1/2$ would give total length at least $14/3$, contradicting the local cost bound. Deleting a shorter row changes the other coordinates of an edge in absolute sum by at most $3(2-\sqrt3)<0.81$ times the removed magnitude. Summing the changes costs at most $(1.81/0.19)e<10e$. The five-row stability estimate costs at most $4\sqrt2\,e/3<2e$ per edge. [Reflection](../../axes/compression.md#eliminate-one-coordinate-by-a-reflection) · [Five-row estimate](../../axes/dependence-gap/README.md#how-much-rotation-and-unwanted-output-can-be-hidden) · [Earlier check](../dependence-gap/review.md)

Two local candidates for an oriented edge are integer vectors within $1344\eta<1$ of each other, hence agree. Any two pairs of incident edges use at most five vertices and recover the same coordinate and sign at their common vertex. Each five-set uses distinct coordinates for distinct vertices, giving a global signed inclusion. The identity $DD^\top=10P_{10}$ yields $10z^2\le45(672\eta)^2$. For $\eta\ge2^{-12}$ the diameter bound $z\le6$ suffices. Both cases give $\eta\ge2^{-15}z$.

At $\delta=2^{-80}$ the coefficients of both $h$ and $z$ are strictly positive. Attainment forces $h=z=0$ and equality in the five-vertex simplex bound for the remaining private turn. Signed permutations restore both products and preserve the pairwise scalar law. Orthogonal extensions on unused constant directions may be dense. For example the reflection $I-2\mathbf1\mathbf1^\top/5$ fixes every weak input row.

## Collision count and compactness

In restored coordinates the joint product fills both factor spaces by rank. Thus each bottom weight column $x$ is centered. For a private row $(u,y,v)$, subtraction of the strong top rows and $DD^\top E=10E$ give

$$
  y=\frac{\delta}{10b}(u-v\operatorname{diag}(a/J_{jj}))D^\top E .
$$

Here $y$ is centered. The maximum absolute column sum of $D^\top E$ is 32. Since $|u_i|,|v_i|\le1$ and $a/J_{ii}\le32$, $M=120/b$ bounds $|y_i|/\delta$.

Normalized absolute coordinates of a centered vector carry mass at most $1/2$ each. On the weak support the two largest endpoint sums capture at most $3/2$ in total, since two distinct edges share at most one endpoint. The allowed fraction of $|xy|_1$ is at most $3/4$. For example take opposite weight entries on edges $01,02$ and opposite private entries on vertices $0,1$. Three of the four unit magnitudes land on allowed cells. Summing over channels, the target requires at least $20\delta$ of allowed magnitude, so at least $20\delta/3$ lies on the 30 forbidden cells.

At equality each forbidden output is zero almost surely. In a fixed slot the hit probability is $|x_i y_j|$ by independence of its two operands. Each hit needs another hit at the same output. The two private indicators in those distinct slots are independent, so their joint success probability is at most $M^2\delta^2$. Summing over ordered slot pairs and the 30 cells gives $k(k-1)\ge2/(9M^2\delta)$. For $\delta=2^{-80}$ the right side is $36028797018963968/2025$, strictly above $4218056\cdot4218055$ and at most $4218057\cdot4218056$.

The local collision cost is sharp in a simple two-slot law. Give four binary letters marginal $p=1/4$. Place mass $p^2$ on all four hits, $p(1-p)$ on each singleton and $(1-p)(1-3p)$ on no hits. All six pairs are independent. Taking the two slot products with opposite signs makes their sum zero surely while their expected total hits is $2p^2=1/8$.

At fixed width, rotations, in-range centers and the finite probability simplex admit convergent subsequences. Adjacent marginals and pair independence are closed. The limiting center product still has rank 54. Its two factors retain the required spaces since their ranks are at most 54. The collision proof therefore excludes equality of the infimum with $P$ at every width violating the bound. A conditional mixture reaching $N_2$ must reach that floor almost surely in its modes and inherits the same fixed-width gap.

## Scope and replay

The source restriction matters. Keep the identical two products and take the different source $A=I_{55}$ with the concatenated inputs equal to $C$. Its weight rank is 55. At the displayed axes independently rounding the inputs attains $P,N_2$ with width 55 for every sufficiently small positive $\delta$. The proved lower bound covers the entire invertible-gauge orbit of the padded rank-54 source. The exact first attaining width and the size of the strict loss gap below it remain open. A follow-up is to quantify that gap when the second ceiling permits a small surplus. The [OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) also includes paid transforms, clipping and codebook models.

Four upstream transcripts matched under Python 3.11.15. The independent exact replay checks the two-dimensional Gram blocks and ranks, all private row identities, strong and weak rotations, the tangent equations, gluing on a perturbed signed inclusion, and the two-slot law. [Checks](check.py) · [Transcript](check.txt) · [Inputs](inputs.sha256)

~~~sh
set -eo pipefail
x=artifacts/tc-followup
for d in "$x/axes/weak-pair" "$x/axes/dependence-gap" "$x/reviews/dependence-gap" "$x/reviews/simplex-price" "$x/reviews/weak-pair"
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
done
~~~
