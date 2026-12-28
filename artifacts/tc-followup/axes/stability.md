# How much noncommutation costs

This note concerns the same [shared-factor, in-range ternary model](../../tc-overnight/shared/theory/nuclear-axes.md#model) as draft PR 22. All guarantees here concern distortion. Axis descriptions and transform applications are uncharged here. The common output and two private input maps are orthogonal. An arbitrary common invertible inner change is allowed. Rounding preserves each coefficient's mean and, separately, each product's mean. The decoded weight draw is shared. A policy may couple its draws in any way meeting those conditions. For a randomized choice of axes impose the conditions given the mode.

Write $C_i=AB_i$, $H_i=C_iC_i^\top$, $s_i=\|C_i\|_{\rm op}\le1$ and $\Delta_i=\lambda_{\max}(H_i)-\lambda_{\min}(H_i)$ on the full output space. Write $\|M\|_*$ for the sum of the singular values, $[H_1,H_2]=H_1H_2-H_2H_1$ and
$$
 E_i=D_i-\big(\|C_i\|_*-\|C_i\|_F^2\big)
$$
for the excess mean squared Frobenius distortion above the individual optimum.

## A sharp cost certificate

Every feasible pair, including conditional mixtures, obeys
$$
 \boxed{\quad s_1\Delta_2 E_1+s_2\Delta_1 E_2
 \ \ge\ (\sqrt2-1)\,\|[H_1,H_2]\|_* .\quad} \tag{1}
$$
The universal coefficient is best possible. There is a second sharp version with $(2-\sqrt2)\|[H_1,H_2]\|_F$ on the right. The trace-norm version always dominates it because the nonzero singular values of a real skew-symmetric matrix occur in equal pairs. For a budget on task 2 subtract its allowed excess times $s_2\Delta_1$, divide by $s_1\Delta_2$ if positive and take the positive part to bound the required first excess. A budget below its individual minimum is infeasible. The inequality can leave slack, especially for deterministic axes.

**Proof.** Given the axes write $T_i=LC_iR_i^\top$. The decoded product is integer valued and has mean $T_i$. Since $z^2\ge |z|$ on integers,
$$
 E_i\ \ge\ \|T_i\|_{1,e}-\|T_i\|_*
 \ \ge\ \sum_{\text{columns }x\text{ of }T_i}(\|x\|_1-\|x\|_2)\ge0 .
$$
Here the nuclear triangle inequality applied to the separate columns gives the second inequality.

Denote the operation of deleting the diagonal by $\mathcal O$. For any real column $x$,
$$
 \|\mathcal O(xx^\top)\|_*
 \le(1+\sqrt2)\|x\|_2\,(\|x\|_1-\|x\|_2). \tag{2}
$$
For nonzero $x$ normalize to Euclidean length one and put $l=\|x\|_1$. If $l\le\sqrt2$, bound the nuclear norm by the sum of the absolute off-diagonal entries, $l^2-1$. If $l\ge2$, the triangle inequality gives $2$. In the remaining interval consider $xx^\top-\operatorname{diag}(x_j^2)$. Its trace is zero and it is nonpositive on $x^\perp$, so its nuclear norm is twice the sole positive eigenvalue $\lambda$ when it has one. The eigenvector equation implies
$$
 1=\sum_j\frac{x_j^2}{\lambda+x_j^2}
 \le\frac{l}{2\sqrt\lambda}.
$$
Indeed the eigenvector has nonzero inner product with $x$ and can be solved for coordinatewise. Thus the norm is at most $l^2/2$, and $l^2/[2(l-1)]$ decreases from $1+\sqrt2$ to $2$ on this interval. This proves (2), with equality on two equal nonzero magnitudes and all remaining entries zero.

Consequently, for $K_i=LH_iL^\top$ we have $\|\mathcal O(K_i)\|_*\le(1+\sqrt2)s_i E_i$. For symmetric $K$ of spectral width $\Delta$, $\|[F,K]\|_*\le\Delta\|F\|_*$ by subtracting the spectral midpoint times identity before using the triangle inequality and the operator norm. The diagonal of $K_1$ has width at most $\Delta_1$. Apply this to
$$
 [K_1,K_2]=[\mathcal O(K_1),K_2]+[\operatorname{diag}K_1,\mathcal O(K_2)]
$$
and use orthogonal invariance. Taking expectations over supplied modes gives (1) for mixtures.

**Sharp case.** Use $A=I_2$, $B_1=(1,1)^\top/\sqrt2$, $B_2=e_1$. Both individual floors are zero, both spectral widths and operator norms one. The commutator has two singular values $1/2$. Leave the bases unchanged, hold the weight at the identity and round the input entries adjacently. This gives $(E_1,E_2)=(\sqrt2-1,0)$. Exchanging which line is on an axis gives the other endpoint. With the two bases supplied and one mode bit their mixtures saturate (1) for every intermediate budget. Deterministic common axes pay strictly more at interior budgets in this example. Indeed if a unit column is at angle $x$ from the nearer coordinate line its excess is at least $\cos x+\sin x-1$. The two angular distances sum to $\pi/4$ and the function is strictly concave. No scalarization argument recovers that interior deterministic curve from (1).

## Constructive converse, including deficient private rank

Fix the joint image $S=\operatorname{im}[C_1\ C_2]$ of dimension $r$. The zero-dimensional case costs zero. All matrices in the rest of this section are represented on $S$, in an orthonormal basis. Fix any candidate common basis of $S$ and write $K_i$ for the corresponding Gram, $P_i=K_i^{1/2}$ and $q_i=\operatorname{rank}K_i$. There is a single policy realizing both bounds
$$
 E_i\le\sqrt{2(r-1)q_i}\,\|\mathcal O(P_i)\|_F . \tag{3}
$$
For $q_i=0$ take zero output. Otherwise write $C$ for the product in the chosen coordinates, with $n\ge q$ columns. Keep the largest $q$ diagonal elements of $P$ in a nonnegative diagonal matrix $D$, zeroing the others. The discarded diagonal squared sum is at most $\|\mathcal O(P)\|_F^2$ by best rank-$q$ approximation of $\operatorname{diag}P$ using $P$. Thus $\|P-D\|_F\le\sqrt2\|\mathcal O(P)\|_F$.

Form an $r\times n$ matrix $W$ by placing the retained diagonal values in distinct columns of their own rows. For an orthogonal $R$ maximizing the cross term in $\|CR^\top-W\|_F^2$, the maximum cross inner product is $\|C^\top W\|_*=\|PD\|_*\ge\operatorname{tr}(PD)$. This follows by the SVD and $CC^\top=P^2,\ WW^\top=D^2$. One may take the product to have zero columns outside the chosen $q$ slots. To see this first use a right isometry to send the row space into those slots. The remaining square Procrustes problem has the same nonzero cross singular values. Hence $\|CR^\top-W\|_F\le\|P-D\|_F$. The absolute sum on the $q$ chosen positions is at most $\|C\|_*$ by signed partial permutation duality. Bound all other entries by Cauchy–Schwarz on the $(r-1)q$ remaining active slots. This gives (3) for the entrywise gap.

To attain these entrywise costs extend the basis of $S$ inside the shared weight image first, then outside it. Choose the inner basis to lift the image basis through the shared weight, completing with a basis of its kernel. Enlarge the kernel columns by a common finite factor until both transformed private kernel blocks are in range. The remaining private rows are the desired products and hence in range by $s_i\le1$. The rectangular partial identity weight rounds deterministically. Adjacent rounding of each private entry gives exactly the entrywise cost. None of the steps require the private rank to equal $r$.

## A computable family of budgets

Set $\epsilon=\|[H_1,H_2]\|_F$. For $\epsilon=0$ diagonalize the second Gram on the eigenspaces of the first and use (3). Otherwise diagonalize $H_1|_S$. At an arbitrary scale $t>0$, split its sorted spectrum wherever a successive gap exceeds $t$. Diagonalize the compression of $H_2$ inside each resulting block. Then
$$
 \|\mathcal O(K_1)\|_F\le \sqrt r\,(r-1)t,\qquad
 \|\mathcal O(K_2)\|_F\le\epsilon/t . \tag{4}
$$
Indeed, replacing each block of the first Gram by its minimum eigenvalue times identity perturbs it by at most the first bound. For the second, all cross-block entries in the first eigenbasis were multiplied by a gap larger than $t$ in the commutator. The cross-block squared sums are invariant under the final block rotations.

For a positive semidefinite $K$ choose $D_0=\operatorname{diag}K$. In spectral coordinates of $K$ and $D_0$ the squared norm of $\sqrt K-\sqrt{D_0}$ is a sum of $(\sqrt{\lambda_j}-\sqrt{\mu_k})^2$ times squared overlaps. Use $(\sqrt a-\sqrt b)^2\le |a-b|$ and Cauchy–Schwarz. The overlap weights sum to $r$. This gives
$$
 \|\mathcal O(\sqrt K)\|_F\le r^{1/4}\|\mathcal O(K)\|_F^{1/2}.
$$
If every positive eigenvalue of $K$ is at least $a^2>0$, a second bound is
$$
 \|\mathcal O(\sqrt K)\|_F\le\|\mathcal O(K)\|_F/a .
$$
For this last assertion use $\|\mathcal O(F)\|_F^2=\frac12\sum_j\|[F,e_je_j^\top]\|_F^2$ for symmetric $F$. In the eigenbasis of $K$ each spectral difference of square roots is bounded by $1/a$ times the original absolute difference, including a zero eigenvalue. This avoids requiring the diagonal entries to have a positive lower bound.

Substitute these bounds and (4) into (3). For any allotted positive second excess one can increase $t$ until its upper bound meets the allotment, or exchange the tasks. To insist on *zero* second excess, diagonalize $H_2$ and then the first Gram on each equal-eigenvalue block. This gives $\|\mathcal O(K_1)\|_F\le\epsilon/g_2$ for the minimum gap $g_2$ between distinct eigenvalues of $H_2|_S$. If there is only one eigenvalue the Grams commute. In practice the actual excesses of each constructed basis are directly computable and can beat the bounds.

## Optimal exponents for fixed joint dimension

With $t=\sqrt\epsilon$ we obtain simultaneous excess $O_r(\epsilon^{1/4})$ uniformly. With both positive singular spectra bounded below by $a>0$ this improves to $O_r(\sqrt\epsilon/a)$. With a fixed gap in one Gram and a positive singular floor in the other, align the gapped one exactly for an $O_r(\epsilon/(ag))$ bound on its partner. No claim of dimension-free upper constants is made. The powers cannot be improved uniformly, already for $r=2$, even permitting mixtures.

* Scale both columns in the sharp example by $d\downarrow0$. Then $\epsilon=d^4/\sqrt2$, and (1) forces $E_1+E_2\ge(\sqrt2-1)d$.
* Take both Grams equal to $I/2$ plus $d$ times the respective rank-one projectors in that example. Use their square roots as $B_i$ and $A=I$. Then $\epsilon=d^2/\sqrt2$ and (1) gives $E_1+E_2\ge(\sqrt2-1)d$ for $0<d\le1/2$, since $s_i\le1$. Both private ranks are full.
* Keep both projectors of unit norm, letting their angle shrink to zero. Both have spectral gap one and nonzero singular value one. Equation (1) forces a linear cost in $\epsilon$.

The link between commutators and approximate joint diagonalization is classical. See [Glashoff and Bronstein](https://arxiv.org/abs/1305.2135) and the quantitative spectral partition method of [Filonov and Kachkovskiy](https://arxiv.org/abs/1008.4002). Here the norms are unnormalized, the dimension in the construction is fixed, and the objective is the excess of a product-unbiased integer output. The estimates above include their own proofs. They leave the full efficient deterministic curve in general dimension open.
