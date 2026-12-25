# Checking the rank and size of the shear

These are two different sufficient tests of [strict recipe coverage](shear.md). The first uses rational minors. The second supplies **lower and upper bounds** on a sharp norm threshold, conditional on a stated floating arithmetic model. A failure to establish either one is an unknown. Coverage at a radius concerns every strict mask, even when some masks have poor distortion.

## A rational witness

The [rank test](../shear_rank.py) fixes $s=1$ for tiles. The optional row version uses the first positive $s$ with $s(k-64-s)\ge m$. Use the last $64+s$ coordinates on the right. The directions are the columns of $V$ below. Keep all **nonzero distinct** columns of the right part of $B$. No tolerance is used. Choose pivot coordinates by elimination on its transpose, in increasing column order with first available nonzero pivot and row swaps. Require this to give a full row minor modulo $p$. The routine tries $65521,65519,65497$ in order. Trial division checks primality. A failed prime need not indicate a real obstruction.

On the free coordinates, in increasing order starting with $j=1$, prescribe $V_{j,h}=j^{h-1}\bmod p$ as integers for $1\le h\le s$. Solve on the pivot coordinates so $B_R^\top V=0$ over the rationals. This defines $V$ uniquely. Reducing that solve modulo $p$ gives the same residues as solving after reduction since the pivot determinant stays nonzero. The free part has a nonzero Vandermonde minor modulo $p$. This proves independence over the rationals as well. For each group sum the outer products of the left weight rows and the corresponding rows of $H_R V$. Flatten in direction-major order. A nonzero determinant of the first $g$ columns is the promised witness. It applies to that fixed frame and therefore to every mask. It makes no assertion about its norm.

Each binary64 value is treated here as an exact dyadic. Extract its signed integer significand and reduce the power of two separately. In the W4 case each decoded entry is an integer multiple of $2^{-24}$ of magnitude at most $7\cdot65504$, so candidate differences are binary64 exact. The 64-bit integer operations have no dot longer than 8192 with residues below $65521$. The determinant routine takes Schur complements, verifying each top-level block inverse by direct multiplication. Each product in the floating matrix kernel is between integer residues, with exact sums of absolute values plus one residue below $2^{51}$. As in the [original cost arithmetic](../dyadic.py), this assumes ordinary binary64 products and additions or fused operations, no reduced precision or algebraic rewriting with larger intermediates. These operations are exact at this size in any accumulation order. The proposed quotient used in modular reduction is checked by the range of the exact integer remainder. A square block $D$ of size at most 24 is inverted by exact row operations. Larger inverses use
$$
 \begin{pmatrix}A&B\\C&D\end{pmatrix}^{-1}
 =
 \begin{pmatrix}E+X Y W&-X Y\\-Y W&Y\end{pmatrix},
 \quad E=A^{-1},\quad X=EB,\quad W=CE,\quad Y=(D-CX)^{-1}.
$$
The determinant is $\det A\det(D-CX)$. Missing leading blocks cause a retry or an unknown. Elimination takes $O(g^3)$ field operations with $O(g^2)$ working storage. The recorded prime, coordinate lists, minor hash and block determinants allow a replay with the original external factors.

## A quantitative enclosure

The [size test](../shear_bound.py) uses the **full** split after $n=\lfloor(k-64)/2\rfloor$, $F B_R=0$. The following model deliberately separates the numerical assumptions from the [exact theorem](shear.md).

* Inputs to the verification are the actual finite BF16 checkpoint and activation values and the two exact W4 candidates. The test bounds dimensions by 5000 and groups by 64 rows. It rejects weights or activation entries above $2^{70}$ in magnitude. It treats stored proposal entries as exact reals. QR, triangular solves, Cholesky and the linear solver can make arbitrary proposals. Only explicitly rechecked identities and inequalities matter.
* Use IEEE binary64 nearest for verification, including square roots, division and arithmetic in NumPy, with conventional dot kernels computing ordinary products and sums or fused multiply-adds in any order. Assume subnormals or absolute errors at underflow bounded by $2^{-1021}$, no lower-precision dot, no reassociation via a fast matrix multiplication algorithm and no overflow. Invalid or oversized proposals cannot certify success. This is a conditional floating calculation. The supplied checks are not a formal verification of hardware or libraries.
* Write $u=2^{-53}$, $\gamma=2^{-38}$ and $\gamma_0=2^{-44}$. For a dot of length at most 5000, the absolute error is at most $\gamma$ times the sum of absolute products plus a negligible underflow term. For length at most 64 one may use $\gamma_0$. Indeed the relative error factors along any summand number at most $2j+1$ for length $j$, bounded in aggregate by $(2j+1)u/(1-(2j+1)u)$. Cauchy gives the corresponding bound $\gamma\|x\|\|y\|$. For a matrix product take Frobenius norms on both inputs and on the error.
* Bounds on norms use direct sums of squares, with at most 25 million entries for any one norm. The positive upper padding $p_0=1+2^{-18}$ in `up` dominates $25{,}000{,}004u/(1-25{,}000{,}004u)$ as well as the rounding of the final root and positive scalar expressions. For norms of the original BF16 and W4 data all nonzero entries are at least $2^{-133}$. The padded sums for computed residuals can contain arbitrarily small numbers. Even 25 million underflows of squared entries change a norm by less than $2^{-497}$. In the projection error the scalar error allowance includes $2\gamma\|I\|_F$ and, for nonempty QR, $2\gamma_0\|Q\|_F$. For the latter, a passing orthogonality check forces $\|Q\|_F>1/2$. The triangular and solution residual checks include $8\gamma\sqrt g$ and $\|K\|_F$ times a factor involving the solution, respectively. The additive slack $2^{-400}$ in each norm dominates the root error from underflow even in this last residual. Positive upper expressions include additive slack and multiplicative padding, and positive lower bounds divide by the pad. No numerical eigenvalue estimate is trusted.

### Removing the span of the inputs

Keep nonzero distinct columns $D$ from $B_R$. An empty list has zero projector. Otherwise let $Q,J$ be proposed factors, with $Q$ of the shape of $D$ and $J$ square of order at most 64. Use the stored values throughout. Bound
$$
 \omega\ge\|Q^\top Q-I\|_F,\qquad \eta\ge\|Q-DJ\|_F
$$
by recomputing each residual and adding $2\gamma(\|Q\|_F^2+\|I\|_F)$ or $2\gamma_0(\|D\|_F\|J\|_F+\|Q\|_F)$ respectively. Reject unless $\omega<1/4$, $\eta<1/40$ and $\|Q\|_F\le16$. Then $\|Q\|_2<2$ and $\sigma_{\min}(DJ)\ge\sqrt{1-\omega}-\eta>0$. Thus $DJ$ spans precisely the desired space. With $P$ the projector onto its **orthogonal complement**,
$$
 \|(I-P)-QQ^\top\|_2\le\omega+2\eta(4+\eta)=:\delta.
$$
Indeed $\|(DJ)(DJ)^\top-QQ^\top\|_2\le\eta(4+\eta)$. The distance of $(DJ)(DJ)^\top$ from the span projector is the largest deviation of a squared singular value of $DJ$ from one, at most $\omega+\eta(4+\eta)$.

### Forming the Gram and target

Let $a_r,h_r$ denote a left row of $A$ and right row of $H$, respectively, and $H=U_1-U_0$. Compute
$$
 (A_L A_L^\top)\odot\left(H_R H_R^\top-(H_R Q)(H_R Q)^\top\right)
$$
and sum by group pairs. For an individual pair $r,t$, the absolute error relative to the true Gram entry using $P$ is bounded by
$$
 (\delta+128\gamma)\|a_r\|\|h_r\|\|a_t\|\|h_t\|.
$$
In detail, rounding $hQ$ contributes at most $16\gamma\|h\|$ in row norm, and the computed row norm is at most $3\|h\|$, up to underflow. Replacing the two exact products by the rounded rows contributes at most $80\gamma$ in units $\|h_r\|\|h_t\|$. The two row dots and subtraction cost at most another $21\gamma$. The left dot and entrywise product each add less than $4\gamma$ in joint units. The remaining slack covers the tiny terms. If any input row vanishes the computed entry is exactly zero. Otherwise the joint unit is at least $2^{-314}$ from the input grids.

Sum the blocks, using at most 4096 entries per sum. Divide rows and columns by positive computed normalizers $s_i$, exactly the stored square roots of the computed diagonal for purposes of defining the real normalized problem. Reject any original diagonal below $2^{-120}$. Copy the lower triangle to make the matrix symmetric. Let $K_0,d_0$ denote the resulting stored normalized matrix and vector. Let $K,d$ denote their exact normalized targets. With group subscripts on norms, define
$$
 w_i=\|A_{i,L}\|_F\|H_{i,R}\|_F/s_i,
 \quad z_i=(\|A_i\|_F+\|U_{i0}\|_F+\|U_{i1}\|_F)\|H_i\|_F/s_i.
$$
Cauchy bounds the sum of products of row norms by a product of group norms. Hence including the sum and two divisions,
$$
 \|K-K_0\|_2\le\|K-K_0\|_F\le(\delta+256\gamma)\|w\|^2=:e_K,
 \quad \|d-d_0\|\le16\gamma\|z\|=:e_d .
$$
The target is formed from $((U_0+U_1)/2-A)\odot H$, summed first within rows then by group and divided by $s_i$. The average of the candidates is exact and the two sums use at most 5000 and 64 entries respectively. Cancellation incurs absolute error on the scale $z_i$. These normalized coordinates preserve the exact squared threshold $d^\top K^{-1}d$.

### Checking positivity and the quadratic form

Choose a dyadic shift $t>0$ from the list in the code, propose $L$, and verify
$$
 r_L\ge\|K_0-tI-LL^\top\|_F
$$
by recomputation plus $8\gamma(\|K_0\|_F+\|L\|_F^2+\sqrt g)$. The two subtractions and dot are covered by this allowance. A positive lower bound $\lambda\le t-r_L-e_K$ proves $K$ positive definite. Test a proposal $x$ for $K^{-1}d$. By computing the residual on the stored operands we obtain
$$
 r_x\ge\|d-Kx\|,\qquad
 r_x=\operatorname{up}\big(\|\operatorname{fl}(d_0-K_0x)\|+
 4\gamma(\|d_0\|+\|K_0\|_F\|x\|)+e_d+e_K\|x\|\big).
$$
Then
$$
 d^\top K^{-1}d=d^\top x+x^\top(d-Kx)+(d-Kx)^\top K^{-1}(d-Kx).
$$
Bound the middle term by $r_x\|x\|$ and the last between zero and $r_x^2/\lambda$. Bound the error in the proposed first dot by $(2\gamma\|d_0\|+e_d)\|x\|$ plus rounding slack. The [code](../shear_bound.py) pads these expressions before taking square roots. Positive residual bounds and scalar bounds include additive slack to dominate underflow even for nearly zero proposals. Compare the radii to the enclosure, including a radius at the lower bound as a failure for universal **strict** coverage. A cap in the gap remains unresolved.

For a mask $\sigma$ and cap $R$ above the upper bound $U$, choose a positive dyadic $\epsilon<(R-U)\sqrt{\lambda/g}$. In normalized coordinates the exact minimum-norm lift of $\epsilon\sigma$ has norm at most $\epsilon\sqrt{g/\lambda}$. Adding it to the minimum-norm center thus gives the requested pattern strictly below the cap. The [witness routine](../shear_bound.py) also constructs a floating approximation for an actual mask using about one quarter of this margin. Its measured residual in $ZB$ is reported. It is a numerical check of the construction. **Only** the exact lift has the equality guarantee. No solver output is used to change a stored staircase.

**A numerical boundary.** In the [small checks](../test_shear.py) an independent review suggested taking $k=66$, the single weight row $2^{60}e_1^\top$, 64 copies of $e_1$ as inputs and fixed vector alternatives $-e_2^\top,e_2^\top$. These alternatives lie on the grid but are not the two recipes for this row. The bisector threshold is zero. At an interior point returned for bit 1, direct subtraction of rounded squared distances gives zero. The algebraically factored half-gap $\langle AG-(U_0+U_1)/2,U_1-U_0\rangle$ is positive in this check. Both floating diagnostics are recorded separately, with ties counted against strict masks. Their accuracy is not an assumption in the exact coverage theorem. A deployed nearest encoder needs its own checks or exact arithmetic wherever signs are doubtful.
