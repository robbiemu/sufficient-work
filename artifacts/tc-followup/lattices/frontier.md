# A shared weight under nested-lattice quantization

For an inner change of basis followed by subtractively dithered **vector** quantization, two spectral lists determine the entire distortion tradeoff in a checkable regime. One list describes the products, the other the shape of the quantization noise. The lists must be evaluated on **mixtures** because one weight encoding serves both products. A single deterministic change of basis attains each feasible budget, even at a kink of the tradeoff. Only the dither is random.

This gives a restricted answer to [Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10). We first give the communication contract and a conservative test before optimization. The proof uses [subtractive lattice dither](https://www.eng.tau.ac.il/~zamir/papers/newsletterPlenary2010.pdf) and a weighted bilinear minimization related to [Iglesias, Olsson and Örnhag](https://arxiv.org/abs/2003.10281). [Ordentlich and Polyanskiy](https://arxiv.org/abs/2410.13780) study quantized matrix multiplication including nested lattice codes, source models and universal bounds. Here the target is a pointwise constrained optimum over invertible gauges for two supplied products, at fixed code geometry. No priority claim is intended.

## Contract

Two activation batches $B_i\in\mathbb R^{k\times n_i}$ use the same $A\in\mathbb R^{m\times k}$. Initially $A$ has rank $k$ and so does each $B_i$. A joint offline encoder chooses one $G\in GL(k)$ and encodes the rows of $AG$ once and the columns of $G^{-1}B_i$ separately. Let $C_i=AB_i$. The decoder multiplies the decoded factors in the transformed coordinates. It needs no original factors or $G$. There is no outer transform. A sender that later needs to encode a fresh input would need access to $G$ and might need a new range check.

For each transmitted $k$-vector fix full-rank lattices $\Lambda_c\subset\Lambda_f$ with bounded origin-centered Voronoi cells $V_c,V_f$. These public pairs can vary by row and column. They are fixed independently of the input. Ties follow a fixed measurable rule and have zero dither probability. For an input $z$ use fresh shared randomness $U$ uniform on $V_f$. Send the coset of the nearest fine point to $z+U$ modulo $\Lambda_c$. Subtract $U$ from any representative at the decoder and reduce to $V_c$. This uses $\lceil\log_2[\Lambda_f:\Lambda_c]\rceil$ bits for that field, where the index means the number of cosets of the coarse lattice in the fine one. Sum these widths over $m+n_1+n_2$ fields. Unused words carry nothing. Separate full-rate dither vectors are public independent randomness, free in this contract. They are independent of the gauge. The decoder has exact arithmetic, public tables and no instance-dependent side channel. This exact model is not a finite-seed simulation.

Require **no overload** for every transmitted vector,
$$
                      z+V_f\subseteq V_c.                       \tag{1}
$$
Use closed cells here. A boundary tie has measure zero. The fine rounding error has the uniform law on $V_f$ for every $z$. Indeed translation by $z$ preserves uniform measure modulo the fine lattice, and reflection preserves the cell. The coarse reduction is therefore inactive almost surely under (1). If (1) fails, an open part of $V_f$ wraps, and these unwrapped moment formulas generally cease to apply. This theorem imposes (1) as an admissibility rule. We give a separate example for a decoder allowing wrap.

Write $P$ for the sum of the $m$ fine-cell covariance matrices of the weight rows, $Q_i$ for the sum over the $n_i$ input columns of task $i$. All are positive definite. Different fine cells of the same covariance give the same law below for the **mean squared losses**, provided the range test passes. With one shared weight error matrix $E$ and input errors $F_i$, define
$$
 D_i(G)=\mathbb E\|(AG+E)(G^{-1}B_i+F_i)-C_i\|_F^2 .
$$
The guarantee concerns expectations conditional on the supplied inputs. It gives no tail bound on a particular weight draw.

## Two spectral lists

Form $X=A^\top A$ and
$$
 T_i=X^{1/2}B_iB_i^\top X^{1/2},\qquad
 S_i=P^{1/2}Q_iP^{1/2},\qquad c_i=\operatorname{tr}S_i.
$$
For $\lambda\in[0,1]$ write $T_\lambda=\lambda T_1+(1-\lambda)T_2$ and likewise $S_\lambda,c_\lambda$. Sort the eigenvalues of $T_\lambda$ as $\tau_j^2$ in **decreasing** order, those of $S_\lambda$ as $s_j$ in **increasing** order. Thus the $\tau_j$ are the top $k$ singular values of $[\sqrt{\lambda}C_1,\sqrt{1-\lambda}C_2]$, since $AX^{-1/2}$ is an isometry. Put
$$
 w(\lambda)=c_\lambda+2\sum_{j=1}^k\tau_j\sqrt{s_j}.               \tag{2}
$$
No choice of relative eigenvectors between the two lists enters (2). Within each list, relative eigenspaces across the tasks matter.

**Test before use.** Set
$$
 t_-=\min_i\sqrt{\lambda_{\min}(T_i)},\quad
 t_+=\max_i\sqrt{\lambda_{\max}(T_i)},\quad
 s_-=\min_i\lambda_{\min}(S_i),\quad s_+=\max_i\lambda_{\max}(S_i),
 \quad h_-^2=t_-/\sqrt{s_+},\quad h_+^2=t_+/\sqrt{s_-}.
$$
Verify full rank. For a field let $r_c$ be any lower bound on the coarse inradius and $R_f$ any upper bound on the fine covering radius. Check
$$
\begin{array}{ll}
 R_f+h_+\sqrt{\lambda_{\max}P}\le r_c &\text{on every weight row},\\[2pt]
 R_f+t_+/(h_-\sqrt{\lambda_{\min}P})\le r_c &\text{on every input column}.
\end{array}                                                     \tag{3}
$$
For rectangular lattices one may use componentwise eroded half-widths in place of $r_c-R_f$. For polyhedral cells, test every facet $v^\top z\le b$ of $V_c$ by replacing $r_c-R_f$ by $(b-\max_{u\in V_f}v^\top u)/\|v\|$. The gauge-independent bound on the vector norm can also be improved separately for each field by the row and column lengths in the proof. Large nested quotient sizes provide headroom. One can increase the coarse period with the fine step fixed, at an explicit extra bit cost. Square or tall weights and full-span batches are natural candidates. Short decoding batches can fail the rank test. This is a sufficient test, and its failure cannot certify infeasibility.

## Every budget

Under (3), for the deterministic gauge model with (1), the least task-one loss at $D_2\le B$ is
$$
 \boxed{\quad
 B<w(0)\ \Longrightarrow\ \text{infeasible},\qquad
 B\ge w(0)\ \Longrightarrow\
 \min D_1=\sup_{0<\lambda\le1}
       \frac{w(\lambda)-(1-\lambda)B}{\lambda}.
 \quad}                                                        \tag{4}
$$
The endpoint at $B=w(0)$ may require the limit from the right in (4). No random time sharing of gauges can improve the result. A less conservative certificate for a particular budget is to construct the gauge as below and check (1) on it. The lower bound only uses the noise moments under (1).

### Why the scalarization is sharp

The cross terms of $EF_i$, $AGF_i$ and $EG^{-1}B_i$ vanish by independence and centering. Also $\mathbb E E^\top E=P$ and $\mathbb E F_i F_i^\top=Q_i$. Thus for $H=X^{1/2}GP^{-1/2}$,
$$
 D_i=c_i+\operatorname{tr}(S_iH^\top H)
            +\operatorname{tr}(T_i(HH^\top)^{-1}).                \tag{5}
$$
This identity still holds for centered weight and input noise matrices independent across the two factors, with the same two aggregate second moments. Within-factor correlations and dependence between the two input errors do not enter these two expectations. Cross-factor dependence requires a separate check.

Fix $\lambda$. If $H$ has squared singular values $z_1\ge\dots\ge z_k>0$, its weighted loss is at least
$$
 c_\lambda+\sum_j(s_j z_j+\tau_j^2/z_j).
$$
For either trace the squared overlaps between two orthonormal bases form a doubly stochastic matrix. A minimum occurs at a permutation by convex decomposition, and swapping an inverted pair proves the opposite sorting rule. Both trace bounds can be attained at once using the private left and right singular frames of $H$. Each summand is minimized uniquely by $z_j=\tau_j/\sqrt{s_j}$. The ordering constraint holds automatically. Choose orthonormal eigenframes $L,R$ of $T_\lambda,S_\lambda$ in the indicated orders and set
$$
 H=L\,\operatorname{diag}(\sqrt{z_j})R^\top,\qquad
 G=X^{-1/2}HP^{1/2}.                                           \tag{6}
$$
This gives (2), including the constant product-noise term. Moreover every minimizing pair $HH^\top,H^\top H$ is obtained this way. Indeed at a minimum either symmetric orbit matrix must commute with its partner in the trace, by differentiating all orthogonal conjugations against skew directions. Simultaneous diagonalization and the swap argument then give exactly the stated order with free choices at ties. Possible relative signs do not change either loss.

The singular values of (6) for $H$ lie between $h_-$ and $h_+$ by the Rayleigh bounds on the two mixtures. The transformed weight row $a$ has norm bounded by $\|aX^{-1/2}\| h_+\sqrt{\lambda_{\max}P}$ with the first factor at most one. A transformed column $b$ has norm bounded by $\|X^{1/2}b\|/(h_-\sqrt{\lambda_{\min}P})$ with numerator at most $t_+$. Thus (3) admits every required choice, including every tie rotation. The test covers even budgets which are unknown at setup.

### Why one deterministic gauge suffices at a kink

Let $I(\lambda)$ be the set of task-two values among minimizers of the weighted sum. It is a closed **interval**. The two eigenframes in (6) can vary independently inside repeated-eigenvalue blocks. Column signs have no effect on $HH^\top,H^\top H$, so the possible matrices are images of products of special orthogonal groups, which are path connected. A continuous image in the real line is an interval. This is a statement about losses. The set of invertible gauges itself need not be connected.

The endpoints can be constructed without searching a high-dimensional space. In each repeated $T_\lambda$ block diagonalize the compression of $T_2$ and sort its eigenvalues against $1/z_j$ to minimize or maximize the trace. Independently use the compression of $S_2$ in each repeated $S_\lambda$ block against $z_j$. The same swap argument applies. Rotate continuously within blocks between signed endpoint frames to achieve every intermediate value, for instance by plane rotations with one-dimensional searches. Equivalently, choose a path of adjacent swaps from minimum to maximum, each realized by a plane rotation. On each segment the affected trace varies affinely in $\sin^2$ of the rotation angle, so a prescribed intermediate value gives a direct rotation. One can leave the other frame fixed on each segment.

The intervals are nondecreasing in $\lambda$. Comparing the two optimality inequalities at different weights shows that moving toward task one decreases the first loss weakly and increases the second weakly. The graph is compact by (6) and the uniform bounds on $H,H^{-1}$. It follows that their union covers every value from $w(0)$ to $\min I(1)$, with no jump left unfilled. For instance take the first parameter whose maximum reaches the target, and use limits from the left and compactness. At $B\ge\min I(1)$ choose a task-one optimum with smallest second loss. Otherwise choose a minimizer with second loss $B$. A positive weight proves equality in (4) directly by the supporting-line inequality. When $B=w(0)$ choose the **smallest first loss** in the second-optimal family, using the same sorting rule with the tasks interchanged. As $\lambda\downarrow0$, optimality forces each limit point to be second-optimal and its first loss no larger than that choice. The expression in (4) at $B=w(0)$ lies between that minimizer's current first loss and the limiting smallest first loss. This proves the endpoint by squeezing. Every lower support survives averaging, proving the assertion for independent public mixtures chosen before the dither as well.

## Where the nuclear norm returns

If $P=pI$ and $Q_i=q_iI$, then
$$
 w(\lambda)=kpq_\lambda+
 2\sqrt{p q_\lambda}\,
 \big\|[\sqrt{\lambda}C_1,\sqrt{1-\lambda}C_2]\big\|_* .
$$
Even the individual losses here depend on the product of the two noise variances. Both minima are attainable simultaneously exactly when
$$
                C_1C_1^\top/q_1=C_2C_2^\top/q_2.                \tag{7}
$$
Indeed the optimal $HH^\top$ for task $i$ is the unique $(T_i/(p q_i))^{1/2}$ and equality of those matrices is equivalent to (7) after conjugation by the common isometry $AX^{-1/2}$. Commuting alone suffices under the [free outer axes and ternary contract](../../tc-overnight/shared/theory/nuclear-axes.md). Here the admissible gauges and noise law change the additional invariant. In the general colored case joint attainment is equivalent to equality of $w(1/2)$ with $(w(0)+w(1))/2$, by minimizing the sum and using (3).

## Work and limits

For fixed known cell moments and facet tests the Gram preparation costs $O((m+n_1+n_2)k^2+k^3)$ dense arithmetic. Store $O(k^2)$ aggregate numbers plus the data needed for the gauge and the lattice codec. A weighted evaluation costs $O(k^3)$ including the tie eigensolves. Interval search can bracket a supporting parameter by bisection. A narrow interval in parameter need not give a narrow interval in distortion at a kink. For algebraic data the eigenframes, order, tie conditions and prescribed second loss are a finite real-algebraic system. Elimination with sample recovery gives an exact, potentially costly method to find the parameter and witness. There is no floating-point exactness claim.

Charge preparation of cell moments, facet support and verification separately. Lattice enumeration can be expensive outside boxes and other structured examples. Applying dense $G,G^{-1}$ costs another $O((m+n_1+n_2)k^2)$, before nearest-point searches, coset encoding, dither decoding and actual products. These are distortion bounds under fixed messages. A deployment saving would require its own measurement. Optimizing the lattices, model adaptation, paid randomness and arbitrary overload policies are broader tasks.
