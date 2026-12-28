# Pricing a menu of shared and private axes

A real singular basis can carry far more information than a ternary matrix. In the [in-range ternary calculation](../../tc-overnight/shared/theory/nuclear-axes.md#model) with two products and product-unbiased rounding, the scalar words have a fixed length but the axes are free. This note charges for them. It gives the leading cost for an entire commuting spectral family, including multiplicities and rank defects, and an [exact two-line law](paid-plane.md) at every finite fixed budget.

## Code contract and result

Let the real matrix $A$ of size $m\times k$ be public and fixed with rank $r$. For $i=1,2$, let $C_i=AB_i$ have $n_i$ columns, rank $q_i$ and operator norm at most one. Allow all private input matrices $B_i$ giving these products. Fix the **joint list** of pairs of eigenvalues of the two commuting output Grams on $\operatorname{im}A$. Count the multiplicity $h_j$ of each distinct pair, including $(0,0)$ if present. Allow all common eigenbases within that space and all private orientations. This specifies a family $\mathcal M$ of product pairs. A pair belongs to it precisely when its column spaces are contained in $\operatorname{im} A$ and its Grams admit these joint data.

A public table entry specifies a common output orthogonal matrix $L$ and two private orthogonal matrices $R_i$. The encoder sends the entry **before rounding**. It can use the observed source pair to choose it. For each chosen entry, require the same transformed in-range, shared-draw, adjacent-unbiased scalar and product-mean rules as before. The two decoded products are returned in the original coordinates. An inner map cancels from the decoded product and need not be sent. The contract does not require recovery of separate real input factors. Application and storage of the public table and computing an entry from the pair are separate costs. Exact real arithmetic for table entries is allowed.

Let
$$
 H(d)=d(d-1)/2,\qquad
 D=H(r)-\sum_j H(h_j)+\sum_{i=1}^2 [H(n_i)-H(n_i-q_i)] .
$$
For deterministic mode selection let $b(\epsilon)$ be the least fixed number of entry bits guaranteeing **both** expected squared Frobenius distortions within $\epsilon>0$ of their respective floors $\|C_i\|_*-\|C_i\|_F^2$ on every instance. For fixed dimensions and joint list,
$$
 \boxed{ b(\epsilon)=D\log_2(1/\epsilon)+O_{\mathcal M}(1) }\qquad(\epsilon\downarrow0). \tag{1}
$$
This is in addition to the fixed logical payload $2[mk+k(n_1+n_2)]$ bits, even though the constructed weight is deterministic. The same leading term holds for average-length prefix codes and average excess on the uniform orbit. Independent public randomness and conditional mixtures of axes are allowed for that lower bound. No axis information can be smuggled in by choosing the rotation *after* seeing the ternary draw. The result does not analyze arbitrary joint codecs.

## Why the coefficient is $D$

Within the fixed $r$-space choose representatives $M_i$ with the given diagonal left Grams. In each matrix, distinct active rows use distinct private coordinate columns with the prescribed positive row lengths. All pairs are obtained by the action of
$O(r)\times O(n_1)\times O(n_2)$. The common left rotations stabilizing both Grams are exactly the orthogonal blocks of sizes $h_j$. Each such rotation uniquely determines the necessary private actions on the active row spaces, since the nonzero lengths agree on each joint block. Each private orthogonal complement is arbitrary. The stabilizer thus has dimension $\sum_j H(h_j)+\sum_i H(n_i-q_i)$.

Here are details of the dimension argument and the metric estimates used below. The derivative of the orbit map at identity sends a triple of skew matrices to the pair $X M_i-M_i Y_i$. If this vanishes, taking the derivative of the two Grams shows that $X$ commutes with both diagonal Grams. The converse and all $Y_i$ follow by extending the induced active rotations just described. Thus the derivative has rank $D$ and, by translation and orthogonality, has that rank everywhere. The constant-rank theorem gives smooth image patches of dimension $D$ which on smaller closed patches are bi-Lipschitz in product Frobenius distance. For example, use $D$ independent image coordinates as chart variables and view the others as smooth graphs. Compactness of the acting group gives a finite cover. Consequently an $\eta$-net needs at most $C\eta^{-D}$ points and some patch contains at least $c\eta^{-D}$ mutually $\eta$-separated points for small $\eta$. The uniform orbit law is normalized induced $D$-dimensional volume, invariant under the transitive orthogonal action. Every ambient radius-$\eta$ ball has measure at most $C'\eta^D$, by the finite charts and their bounded graph Jacobians. For $D=0$ the compact orbit is finite and all claims have the evident counting interpretation.

## Upper bound and a decoder

Table each center of a sufficiently fine net. At a center choose its simultaneous singular bases, extended to put all of $\operatorname{im} A$ on the first $r$ axes. At these same rotations a neighboring product has
$$
 \|LC_iR_i^\top\|_{1,e}-\|C_i\|_*
 \le \sqrt{m n_i}\,\|C_i-C_i^{\rm center}\|_F.
$$
Indeed the nuclear norms are fixed by the joint list, and the entrywise 1-norm is Lipschitz in Frobenius norm with the displayed factor. Choose $\eta=\epsilon/\max_i\sqrt{mn_i}$ for positive sizes. The upper covering count gives (1) from above, including rounding to a whole number of bits.

For the encoder lift the first $r$ axes through $LA$ to columns of a common invertible inner change and complete with an enlarged basis of the kernel. The transformed weight is a rectangular partial identity. Its effective input rows are the first $r$ rows of $LC_iR_i^\top$, inside range by the singular-value bound. A finite enlargement makes the remaining rows of both private inputs fit. Rounding contributes exactly the entrywise excess above. On receipt of the index and scalar words the decoder multiplies the two integer pairs with the same weight and undoes the public outer rotations. The kernel enlargement is immaterial to this decoder. This proof prices transmission. The encoder can enumerate the table for a nearest center, so an upper bound on search is linear in its size times a pair comparison. A public net may be large.

## Why each entry covers only a small patch

Let $T$ be a rotated product and $\delta=\|T\|_{1,e}-\|T\|_*$. Any admissible component incurs at least this excess. Choose a nuclear dual $Z$ with $\|Z\|_{\rm op}\le1$ and $\langle T,Z\rangle=\|T\|_*$. The positions $|Z_{uv}|>1/\sqrt2$ form a partial matching of rows to columns. Zero all entries of $T$ off that matching to get $P$. Since every summand $|T_{uv}|-T_{uv}Z_{uv}$ is nonnegative,
$$
 \|T-P\|_F\le \|T-P\|_{1,e}\le(2+\sqrt2)\delta .
$$
Sorting the absolute matched entries with zero padding gives the singular list of $P$. Each value differs from the corresponding fixed singular value of $T$ by at most $\|P-T\|_{\rm op}$, by the singular-value minimax principle. Replace the sorted values by the fixed list, preserving positions and signs. Complete a deficient matching with vacant rows and columns when needed. This yields one of a **finite** set of signed placements $P_0$ and
$$
 \|T-P_0\|_F\le (1+\sqrt{\min(m,n_i)})(2+\sqrt2)\delta .
$$
This estimate also covers repeated and zero values. Undoing a fixed mode's rotations is an isometry. The set of pairs whose *sum* of the two entrywise gaps is at most $t$ is therefore contained in a fixed finite number of ambient balls of radius $C_0t$, independent of the mode. Their centers need not lie on the orbit. Taking $t=2\epsilon$ and using the volume bound proves the lower bound in (1). If $D>0$, a finite fixed menu cannot give exact zero excess everywhere. The linear localization in $\delta$ explains the full dimension coefficient.

## Prefix codes and conditional means

Let $g_a(x)$ be the sum of the entrywise gaps at mode $a$ on the product pair $x$. Even if the encoder observes additional kernel components, rounding conditional on the chosen mode still has total excess at least $g_a(x)$. The previous argument gives $\mu\{g_a\le t\}\le Ct^D$ for all positive $t$, enlarging $C$ for large radii. For $\lambda>0$ integrate the sublevel bound against $\lambda e^{-\lambda t}\,dt$ to get
$$
 \int e^{-\lambda g_a}\,d\mu \le C D!\lambda^{-D}.
$$
For prefix lengths $l_a$, $\sum_a 2^{-l_a}\le1$. Conditional on any independent public seed, sum the last inequality with these weights. Any randomized choice $J$ of a mode contributes no more than the sum over all modes at the same instance. Jensen's inequality therefore gives
$$
 2^{-\mathbb E l_J}\exp(-\lambda \mathbb E g_J)
 \le\mathbb E [2^{-l_J}\exp(-\lambda g_J)]\le C D!\lambda^{-D}.
$$
The same estimate holds after averaging over the seed. With each average excess at most $\epsilon$, put $\lambda=1/\epsilon$ and use $\mathbb E g_J\le2\epsilon$. This proves the asserted lower bound. The same argument works for any fixed source with bounded density relative to the orbit law, with a changed constant. The fixed-length upper bound already suffices.

For two square, full-rank $m\times m$ products and public invertible $A$, a simple joint spectrum costs $3H(m)$ dimensions. If both products instead have flat nonzero spectra, the common eigenbasis need not be described and the dimension drops to $2H(m)$. Thus even among instances simultaneously attaining both free-axis floors, the cost of approaching those floors with finite descriptions can differ.
