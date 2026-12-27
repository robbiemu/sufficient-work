# A finite decoder with an unattained frontier

**Allowing overload changes what an invertible transform can do.** For a periodic nested-lattice decoder, the closure of all outputs from product-preserving inner gauges equals the closure from *two independent linear maps*, one shared across the input batches. This holds in every inner dimension $k\ge2$. No rational independence of the source entries is required. For rectangular cells, it leads to an all-budget infimum and a 24-bit example with **no minimizing gauge at any feasible budget**.

The [fixed lattice contract](frontier.md#contract) is unchanged except for one switch. Permit the decoder to reduce to the coarse cell **even when that wraps**. The encoder still transforms $(A,B_i)$ to $(AG,G^{-1}B_i)$ before quantizing. The transforms preserve each real product exactly. Overload can bias the decoded product. The decoder receives exactly the same finite fields and uses independent shared subtractive dither. There is no bound on real center magnitudes, conditioning, or encoder arithmetic. No instance-specific encoder information reaches the decoder except the declared fields.

## A closure identity

Stack $B=[B_1,B_2]$. For each of the two arrays of centers take its Cartesian product of coarse lattices as the lattice of periods. Write $\pi_W,\pi_B$ for reduction modulo these lattices, regarded as points of tori. For **any** fixed real $A,B$ and $k\ge2$,
$$
\begin{aligned}
 \overline{\{(\pi_W(AG),\pi_B(G^{-1}B)):G\in GL(k)\}}
 &=
 \overline{\{\pi_W(AL):L\in\mathbb R^{k\times k}\}}
 \ \times\
 \overline{\{\pi_B(RB):R\in\mathbb R^{k\times k}\}} .            \tag{12}
\end{aligned}
$$
This is a statement about the phases of the *centers* and hence about the closure of the pairs of expected distortions. It need not hold for a fixed draw at a discontinuity. In the subtractive model a decoded vector has the law of $z+U_f$ reduced into the coarse cell, $U_f$ uniform on the fine cell. The law is periodic in $z$. For a converging sequence of phases couple the same $U_f$ after locally lifting the centers. Only points on a translated coarse boundary interrupt convergence, a null set. Bounded outputs and dominated convergence give continuity of both expected losses.

### One dense positive ray

Apply lattice basis inverses to use period-one coordinates. For any real linear subspace $V$ of $\mathbb R^d$, suppose $v\in V$ satisfies
$$
        n\in\mathbb Z^d,\quad n\cdot v=0
           \quad\Longrightarrow\quad n\perp V .
$$
Every positive tail of $s v$ modulo one is dense in the closure of $V$ modulo one. Here is a direct proof. For a point $x$ in that closure consider
$$
     P_M(t)=\prod_{j=1}^d\left[\frac{1+\cos(2\pi(t_j-x_j))}{2}\right]^M .
$$
The unshifted polynomial has nonnegative Fourier coefficients. Its constant coefficient is at least $(2M+1)^{-d}$ since the central binomial coefficient in $(1+z)^{2M}$ is largest. Averaging on $t=sv$ from any fixed start over a growing interval kills all nonconstant frequencies except those with $n\cdot v=0$. Every surviving frequency has shift phase one because $n\perp V$. Thus the limiting average is at least the stated polynomial bound. Off any neighborhood of $x$ the product is bounded by $\xi^M$ for some $\xi<1$. This proves the density claim.

### Two independently adjustable sizes

Choose orthogonal $U,V$ with columns $u_j,v_j$ and set
$$
 G=U\,\operatorname{diag}(s,1/t,1,\ldots,1)\,V^\top\qquad(s,t>0).
$$
Then
$$
 AG=s(Au_1)v_1^\top+t^{-1}(Au_2)v_2^\top+W_0,\qquad
 G^{-1}B=t v_2(u_2^\top B)+s^{-1}v_1(u_1^\top B)+Y_0,
$$
where the constant terms are in the respective linear images. We can choose the two leading directions simultaneously to satisfy the one-ray condition for their respective images. For a fixed integer frequency that does not annihilate the entire image, evaluation on a rank-one matrix after the linear map is a nonzero bilinear form. For two independent uniform sphere vectors this vanishes with probability zero, by first avoiding the kernel and then a great subsphere. Two independent random orthogonal frames provide those marginal laws for the first pair of columns and for the second pair. No independence between the pairs is needed. Exclude countably many null events. A zero-dimensional image imposes no condition.

Choose $s,t$ independently in arbitrarily long tails to approximate the two desired phases minus their constant terms. The inverse-size terms then vanish. This proves the difficult inclusion in (12). The other is immediate. At $k=1$ take $A=B=1$ with period four on both centers. A target phase pair $(2,2)$ is impossible even in the closure. A sequence escaping in either direction forces one phase to zero, and no two real lifts of 2 modulo four multiply to one.

The proof is an existence construction. For an open target neighborhood, one can enumerate rational invertible gauges until the phase test succeeds, by continuity and density of rational invertibles. This gives no useful bound on conditioning, operation count or required precision. Restricting the singular values to a compact interval bounded away from zero restores compactness and can invalidate (12).

## Rectangular fields give a sharp converse under arbitrary wrap

For one fine interval of length $\Delta$ and coarse period $T=M\Delta$, with integer $M\ge1$, the decoded coordinate is uniform on an interval of length $\Delta$ wrapped into $[-T/2,T/2]$. Its mean lies in $[-(T-\Delta)/2,(T-\Delta)/2]$. If a fraction $u$ wraps from the right to the left, its mean is $(T-\Delta)(1/2-u)$ and its variance is
$$
       \Delta^2/12+T(T-\Delta)u(1-u).
$$
Indeed subtract $T$ times the upper-tail indicator, whose covariance with the original sample is $\Delta u(1-u)/2$. Reflection handles wrapping from the other end. Without a split the ordinary variance applies. An entire shift by a coarse period is invisible. With $M>1$ the minimum variance requires an unsplit interval. When $M=1$ the mean is always zero.

Take rectangular fine and coarse cells in the same orthonormal basis within each field, with these integer ratios. Bases may differ between fields. Center replacement by each decoded mean keeps the same expected product and produces a nonwrapping field with covariance no larger in PSD order. Components within a field are independent in its own basis. The two new aggregate covariance matrices $P,Q_i$ are the ordinary fine-cell ones. More explicitly, with means $W,V_i$ and actual aggregate covariances $P'\succeq P$, $Q_i'\succeq Q_i$, independence gives
$$
 \|WV_i-C_i\|_F^2+\operatorname{tr}(Q_i' W^\top W)
   +\operatorname{tr}(P' V_iV_i^\top)+\operatorname{tr}(P'Q_i').
$$
This is at least the value with $P,Q_i$. It is strictly greater for that task if either covariance strictly increases in the sense of a nonzero PSD difference, since the other fine covariance is positive definite. The argument concerns independent fields. A correlated coupling needs its own converse.

**Consequence.** Use the [biased-center formula](shrink.md) with no extra spectral ceiling and the original inner width $k\ge2$. Suppose its headroom test (9) holds, or directly verify admissible centers from the two common maps at all relevant prices and intermediate rotations. Denote its minimum at budget $B$ by $f(B)$ and its separate second floor by $b_0=w_\infty(0)$. In the wrapping gauge model

* $B<b_0$ is infeasible.
* For **every** $B>b_0$ the infimum is $f(B)$.
* $B=b_0$ is feasible only if some gauge reaches the exact second optimum. Taking a limit from above cannot decide that question.

The lower bound follows from replacement by means and the unconstrained centered optimization. For the reverse inequality, (12) approximates the shrinkage centers arbitrarily closely, including the reused weight and both inputs together. To meet a hard ceiling use first a slightly smaller budget $B'\in(b_0,B)$. The finite convex value $f$, a supremum of affine functions, is continuous in the interior. Approaching $B$ from the left proves the claim, without mixing two gauges. Where the optimum is supported by positive weights on both tasks and all periods have $M>1$, attainment requires the phases of an optimal nonwrapping pair of means. This follows from strictness of the covariance penalty. A gauge with exactly those phases suffices. At an endpoint one applies the condition to the priced task and checks the other constraint separately.

## A 24-bit obstruction with two different products

Take $k=m=n_1=n_2=2$, $A=I_2$, $B_i=\operatorname{diag}(7/6,e_i)$ with $e_1=1/6$, $e_2=1/4$. Give each weight row fine steps $(1,1)$ and each input column steps $(1,2)$. Each coarse step is four times its fine step. Six vector fields of two coordinates use 24 bits. Here
$$
 P=I/6,\qquad Q_i=\operatorname{diag}(1/6,2/3),\qquad
 \sqrt{s_j}=1/6,\ 1/3,\qquad c_i=5/36 .
$$
For every mixture the first singular direction is active and the second is suppressed. The unique centers up to one matched sign are
$$
             W=V_1=V_2=\pm\operatorname{diag}(1,0).
$$
Indeed $z_1=6,z_2=0$ in (8), both signal and noise eigengaps are strict, and (10) fixes each input at its optimum. At a single-task price this statement applies to that input and the shared weight. The centers are in range. The separate minima are $5/36+13/36+e_i^2=1/2+e_i^2$, namely $19/36,9/16$.

Attaining either one with a gauge forces those phases by the variance argument. Every coarse period is integral and both means are integral, so both lifted real factors for that task would be integral matrices. Their product cannot have entry $7/6$. Thus the hard second ceiling **$9/16$ is infeasible** and the first loss **has no minimum at any feasible second ceiling**.

For each positive integer $j$, take
$$
 G_j=\begin{pmatrix}1&224j^2\\-1/(336j)&4j\end{pmatrix},\qquad
 \det G_j=14j/3.
$$
Reduction by whole coarse periods puts both transformed factors strictly inside their eroded cells at
$$
 W_j=\begin{pmatrix}1&0\\-1/(336j)&0\end{pmatrix},\qquad
 V_{ij}=\begin{pmatrix}1&0\\1/(1344j^2)&3e_i/(14j)\end{pmatrix}.
$$
In the input the removed top-right entry is $-48j e_i$, a multiple of four for both values. There is no residual variance penalty. The first-order center product is $W_j V_{ij}=W_j$. The excess above the corresponding minimum is exactly
$$
 \frac{7}{6(336j)^2}
 +\frac16\left(\frac1{(1344j^2)^2}+\frac{9e_i^2}{(14j)^2}\right)>0 .
$$
This directly proves feasibility for every second budget strictly above $9/16$ and first infimum $19/36$. There is no charge for transmitting $G_j$ because it is used only by the joint encoder. The necessary unbounded real transformations are the reason the example does not predict good finite-precision behavior.
