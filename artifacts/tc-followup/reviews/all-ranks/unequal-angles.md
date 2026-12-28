# End arcs for arbitrary principal angles

**Alternative proof of an existing result, proposed for independent review.** The [unequal-plane note](../../../tc-overnight/shared/theory/unequal-planes.md#budget-formula) already gives these end arcs and both central candidates for two positive folds. The [full allocation theorem](../../../tc-overnight/shared/theory/deterministic-planes.md#formula) gives the exact optimum at every budget for every flat pair of arbitrary ranks and widths. Their respective [two-angle review](../../../tc-overnight/reviews/unequal/review.md) and [all-angle review](../../../tc-overnight/reviews/planes/review.md) document the earlier checks. The argument here derives the end arcs from the orthonormal graph frame and an angle derivative estimate.

Work in the [fixed, in-range, product-unbiased ternary model](../../../tc-overnight/shared/theory/nuclear-axes.md#model) with free axes. Let both products be flat on their images, of arbitrary positive ranks $q,p$, amplitudes $d_1,d_2\in(0,1]$, and arbitrary widths. Write $P,Q$ for their image projectors. Set $N_1=q(d_1-d_1^2)$, $N_2=p(d_2-d_2^2)$ and $e_i=(D_i-N_i)/d_i$. Let $\theta_i$ be the principal angles of the two images. Define $\phi_i=\min(\theta_i,\pi/2-\theta_i)$, $f(x)=\cos x+\sin x-1$ on $[0,\pi/4]$, and $F=\sum_i f(\phi_i)$.

When $F=0$ both projectors commute and both floors are attainable. When $F>0$, put $a=\min\{\phi_i:\phi_i>0\}$, $\beta=f(a)$ and $G(u)=f(a-f^{-1}(u))$ for $0\le u\le\beta$. For the normalized second budget $b=(B-N_2)/d_2$, the **exact deterministic first excess** on the following intervals is

$$
\begin{array}{c|c}
\text{second budget} & \min e_1\\\hline
0\le b\le\beta & F-\beta+G(b)\\
F-\beta\le b\le F & G(b-F+\beta)\\
b\ge F & 0 .
\end{array}
$$

Negative normalized budgets are infeasible. If there is exactly one noncommuting principal plane, these formulas determine every budget, even with arbitrary-dimensional intersections, orthogonal summands and different task ranks. With multiple distinct positive folded angles the two end arcs follow here. On any central interval $(\beta,F-\beta)$ the earlier full theorem minimizes over subsets of whole planes and one split plane.

## Matching the second image to coordinates

In any actual orientation divide the second product by $d_2$. The integer-output lower bound and the [wide frame lemma](../width/all-ranks.md) applied at cap $\pi/4$ furnish an orthonormal frame $v_1,\ldots,v_p$ of its image with $\sum f(\min(\alpha_j,\pi/4))\le e_2$, where $\alpha_j=\arccos\|v_j\|_\infty$. First suppose $e_2\le b<\sqrt2-1$. Every $\alpha_j<\pi/4$ and the nearest signed coordinate vectors are distinct. Let $S$ denote the *projector* onto those $p$ coordinates, and $V$ the matrix of the $v_j$.

For $h(u)=\sin(f^{-1}(u))$ one has

$$
h(u)=\frac{1+u-\sqrt{2-(1+u)^2}}2 .
$$

This function is increasing and convex with $h(0)=0$. Therefore $\sum_j h(u_j)\le h(\sum_j u_j)$ wherever the sum lies in its domain. Let $\delta_j$ be the principal angles between $Q$ and $S$ (a projector in an angle expression denotes its image). The singular values of $(I-S)V$ are $\sin\delta_j$. Splitting the matrix into single columns and using nuclear subadditivity gives

$$
\sum_j\sin\delta_j\le\sum_j\|(I-S)v_j\|_2
  \le\sum_j\sin\alpha_j\le\sin(f^{-1}(e_2)).
$$

The function $\arcsin$ is likewise increasing, convex and zero at zero. Its use on this sum is legitimate since the right side is at most $1/\sqrt2$. It follows that

$$
\sum_j\delta_j\le f^{-1}(e_2). \tag{1}
$$

The only remaining threshold case for the first arc is $e_2=b=\beta=\sqrt2-1$. If a frame vector incurs the full cap, all others have zero cost and are exact coordinate vectors. The remaining unit vector $v$ is supported outside those coordinates. Each row's Euclidean norm is the square root of the corresponding diagonal of $Q$, also for the wide normalized product. Summing row lengths therefore gives $e_2\ge\|v\|_1-1$. Since $1\le\|v\|_1\|v\|_\infty$, one has $\|v\|_\infty\ge1/\sqrt2$. One of its maxima gives a distinct coordinate at angle at most $\pi/4$. The preceding estimates then hold verbatim. If no vector incurs the cap they already apply.

## A principal-angle perturbation bound

For any fixed positive-rank $P$ and any two rank-$p$ subspaces $Q,S$,

$$
\sum_{i=1}^p |\theta_i(P,Q)-\theta_i(P,S)|\le\sum_{j=1}^p\delta_j(Q,S). \tag{2}
$$

Use increasing order for angles on the left, adding $\pi/2$ when $p>\operatorname{rank}P$. A principal frame rotation from $Q$ to $S$ gives $V(t)$, $0\le t\le1$, whose $j$th column moves in its own principal plane at constant angular speed $\delta_j$. Columns for zero angles remain fixed. Thus $V(t)^\top\dot V(t)=0$ and $\|\dot V(t)\|_*=\sum\delta_j$. The spherical distance of $V(t)w$ to $\operatorname{im}P$ changes by at most $|h|\max_j\delta_j$ between $t$ and $t+h$, uniformly over unit $w$. Taking the ordered min-max values over subspaces of $w$ gives the same Lipschitz bound for the ordered angles from $P$.

At a point of differentiability, consider $K(t)=V(t)^\top P V(t)$ with eigenvalues $\lambda_i=\cos^2\theta_i$. In each interior eigenvalue cluster choose orthonormal $w_i$ diagonalizing the compression of $\dot K$ to the eigenspace. The corresponding derivatives are $w_i^\top\dot K w_i$. Indeed, projecting the eigenvalue equation of $K(t+h)=K(t)+h\dot K(t)+o(h)$ onto that eigenspace, dividing by $h$, and taking a convergent subsequence of its orthonormal cluster eigenvectors gives exactly the compressed eigenvalue equation with those slopes. At differentiability points a consistent within-cluster labeling suffices. For each $0<\theta_i<\pi/2$ write

$$
u_i=P Vw_i/\cos\theta_i,\qquad
z_i=(u_i-\cos\theta_i Vw_i)/\sin\theta_i .
$$

The $u_i$ are orthonormal and $V^\top u_i=\cos\theta_i w_i$, so the $z_i$ are orthonormal in the perpendicular complement of the moving frame. Differentiating $\lambda_i$ gives $\dot\theta_i=-z_i^\top\dot V w_i$. Ordered angles at $0$ or $\pi/2$ have zero derivative wherever differentiable in the open parameter interval. The operator $\sum_i \operatorname{sgn}(z_i^\top\dot V w_i) z_iw_i^\top$ has norm at most one. Nuclear duality now gives $\sum_i|\dot\theta_i|\le\|\dot V\|_*$. Integration proves (2), including coincident angles and changes in their multiplicity.

## Spending a small budget

For a coordinate projector $S$, split the first normalized partial isometry into those rows and the remaining rows. The sum of the two nuclear norms, less $q$, is $\sum_i f(\min(\theta_i(P,S),\pi/2-\theta_i(P,S)))$. Indeed the restricted singular values are the cosines and sines of the principal angles, with extra unit singular values in the complementary block when $q>p$. This bounds $e_1$ from below for any private orientation or width.

Folding an angle to its distance from $\{0,\pi/2\}$ is 1-Lipschitz. Combining (1) and (2) shows that decreases $x_i=(\phi_i(P,Q)-\phi_i(P,S))_+$ satisfy $\sum x_i\le t=f^{-1}(b)$. Consequently $e_1\ge\sum_i f(\phi_i-x_i)$. On the first arc $0\le t\le a$. Zero angles permit no decrease and every positive $\phi_i$ can absorb the entire angular budget. A concave function on this simplex achieves its minimum at a vertex. Monotonicity uses all of $t$. For fixed $t$, $f(y)-f(y-t)$ decreases with $y$, so the most favorable vertex spends $t$ on a smallest positive folded angle. This yields $e_1\ge F-\beta+G(b)$.

For attainment take orthogonal principal planes. Align all but the selected one to the second task, then rotate in that selected plane along the shorter arc to spend $b$. Intersection directions, perpendicular directions, and spare singular directions use coordinate axes. Private rotations place extra columns at zero. Extending the axes inside $\operatorname{im}A$ first gives the shared partial-identity lift from the model. Swapping the tasks gives the same initial-arc lower bound and construction in the opposite direction. Since $G$ is a decreasing involution, it gives the terminal arc displayed above. Specifically a pair with $e_1\le\beta$ satisfies $e_2\ge F-\beta+G(e_1)$, and pairs with $e_1>\beta$ already exceed the claimed terminal value. The endpoint $b=F$ uses first-aligned axes.

## Two distinct interior angles

Take orthogonal principal planes with $(\cos\theta_1,\sin\theta_1)=(24,7)/25$ and $(\cos\theta_2,\sin\theta_2)=(3,4)/5$. Their folded charges are $6/25$ and $2/5$, so $F=16/25$. In the smaller plane choose $(\cos t,\sin t)=(99,20)/101$. Then $b=18/101<6/25$ and $G(b)=204/2525$. At that budget the exact first excess is $1214/2525$. At $b=2/5+18/101$ it is $204/2525$. Choosing either plane's output axes independently realizes the formulas. The interval $6/25<b<2/5$ lies outside this argument. [Exact examples](check_new.py) · [Expected output](check_new.txt)
