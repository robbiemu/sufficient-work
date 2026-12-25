# When two products can attain their nuclear floors together

This note extends the one-product unclipped identity in the Sufficient Work draft `drafts/gauge-floors.tex` to two products sharing one quantized factor. It addresses one model in [Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10). The [finite coupled-encoder note](shared-correlated.md) treats a different model allowing biased products and overload.

## Model

Let $A\in\mathbb R^{m\times k}$, $B_t\in\mathbb R^{k\times n_t}$, $C_t=AB_t$, $t=1,2$. Assume $\|C_t\|_{\rm op}\le1$. Choose real $G\in GL(k)$, a common orthogonal left map $L$ and separate orthogonal right maps $R_t$. Before rounding use

$$
 X=LAG,\qquad Y_t=G^{-1}B_t R_t^\top,\qquad T_t=XY_t=L C_t R_t^\top.
$$

All coefficients of $X,Y_t$ must be in $[-1,1]$. Use adjacent mean-preserving rounding to $\{-1,0,1\}$, with the same decoded weight matrix $U$ for both products. Let the input decodes be $V_t$. Impose product unbiasedness $\mathbb E[UV_t]=T_t$. Independence between $U$ and each $V_t$ suffices. Within-factor dependencies and any other coupling meeting these conditions are allowed. Set $D_t=\mathbb E\|UV_t-T_t\|_F^2$.

A fixed two-bit scalar format uses $2[mk+k(n_1+n_2)]$ bits for the three matrices. The real axes are explicitly free side information, and their application is uncharged in the loss. This is an instance-wise distortion theorem with a finite scalar alphabet. It does not charge arbitrary data-dependent axes to a finite total communication budget. First fix the transforms deterministically before sampling. An optional randomized two-mode variant below uses one mode bit and requires the two sets of axes to be supplied to the decoder. No arithmetic savings from dense transforms are assumed.

## Simultaneous nuclear minima in all dimensions

Write $\|T\|_{1,e}=\sum_{ij}|T_{ij}|$ and $H_t=C_t C_t^\top$. For every allowed policy

$$
 D_t\ge\|T_t\|_{1,e}-\|C_t\|_F^2
 \ge N_t:=\|C_t\|_*-\|C_t\|_F^2.
$$

Indeed, if an integer random output $Z$ has mean $x$, then $\mathbb E Z^2\ge\mathbb E|Z|\ge |x|$. Sum and use the product means. For the second inequality, a nuclear dual maximizer of operator norm at most one has each entry at most one in magnitude. Equality requires that every nonzero entry of $T$ meet a dual entry of matching sign and magnitude one. Each row and column of the dual has Euclidean norm at most one, so the support of $T$ must contain at most one nonzero per row and column. Conversely this support condition gives equality by a signed partial permutation.

**Attaining the entrywise bound.** Let $r=\operatorname{rank}A$ and take $L$ carrying $\operatorname{im} A$ to the first $r$ coordinate axes. Choose the first $r$ columns of $G$ to lift these axes through $LA$. Let the remaining columns be a basis of $\ker A$ multiplied by a common large finite number. This $G$ is invertible and $X$ is the rectangular partial identity. The first $r$ rows of $Y_t$ equal the first $r$ rows of $T_t$. They are in range by the operator norm assumption. Increasing the kernel multiplier shrinks all remaining rows of both $Y_t$ arbitrarily without changing the first $r$. Thus one finite multiplier suffices. Only the input rows need random rounding, and ordinary adjacent rounding attains the entrywise bound in both tasks at once. The construction includes $r=0$.

It follows that each separate optimum is $N_t$ and that

$$
 \boxed{\text{Both floors are attainable together}\quad\Longleftrightarrow\quad H_1H_2=H_2H_1.}
$$

Necessity follows because the support condition makes both $LH_tL^\top$ diagonal. Conversely, commuting real symmetric matrices have a common orthonormal eigenbasis by diagonalizing the second on each eigenspace of the first. The joint kernel is the orthogonal complement of $\operatorname{im}[C_1\ C_2]$. One may extend the active common eigenvectors inside $\operatorname{im} A$ first and then outside it. The resulting $L$ is eligible for the partial identity construction. Since the nonzero rows of each $LC_t$ are orthogonal, separate right rotations place them on distinct axes. For a single task the same construction uses its singular bases.

## Exact budget law when the products together have rank at most two

Let $S=\operatorname{im}[C_1\ C_2]$. If $\dim S\le1$ the two Grams commute. In every commuting case the budget $B$ on task 2 is infeasible for $B<N_2$, and the minimum on task 1 is $N_1$ otherwise.

Now let $\dim S=2$ and suppose the Grams do not commute. In $S$ let $a_t\ge b_t\ge0$ be the two singular values of each product, padding with zero where needed. Here $a_t>b_t$ for both tasks. For leading unit left singular vectors $u_t$, put

$$
 \alpha=\arccos |u_1^\top u_2|,\qquad \phi=\min(\alpha,\pi/2-\alpha)>0.
$$

For $0\le x\le\pi/4$ and a task's singular pair $a,b$ define

$$
 c(x)=\sqrt{a^2\cos^2 x+b^2\sin^2 x},\qquad
 F(x)=c(x)+\frac{ab+(a^2-b^2)\sin x\cos x}{c(x)},\qquad
 E(x)=F(x)-a^2-b^2 .
$$

Use subscripts $E_t$ for the respective tasks. Each $E_t$ is strictly increasing and strictly concave, with $E_t(0)=N_t$. The entire efficient boundary for deterministic transforms is

$$
 \boxed{(D_1,D_2)=(E_1(\phi-x),E_2(x)),\qquad 0\le x\le\phi.}
$$

In particular, $B<N_2$ is infeasible. Otherwise take $x=\phi$ for $B\ge E_2(\phi)$ and the unique root $E_2(x)=B$ in $[0,\phi]$ for smaller feasible budgets. The answer is $E_1(\phi-x)$. The following proof provides an attaining factorization and a lower bound even against embeddings of $S$ into all $m$ axes.

## A plane can be put on two axes without increasing any entrywise norm

For any linear isometry $J:\mathbb R^2\to\mathbb R^m$ there is a single $Q\in O(2)$ such that

$$
 \|Qx\|_1\le\|Jx\|_1 \quad\text{for every }x\in\mathbb R^2 .
$$

It suffices to consider unit vectors and those $z=Jx$ with $\|z\|_1<\sqrt2$. Since $1\le\|z\|_\infty\|z\|_1$, exactly one coordinate then has magnitude above $1/\sqrt2$. Call it the dominant coordinate. Write $P=JJ^\top$ and reorder the coordinates by decreasing $P_{ii}$. Only coordinates with $P_{ii}>1/2$ can dominate, and at most three qualify since $\operatorname{tr}P=2$.

If a third qualifies put $t=P_{33}>1/2$. For $j=1,2$, positive semidefiniteness of $I-P$ gives $|P_{3j}|\le\sqrt{(1-t)(1-P_{jj})}\le1-t$. For $j\ge4$ use $P_{jj}\le2-3t$ and $|P_{3j}|\le\sqrt{t(2-3t)}\le1-t$, the last inequality following from $(1-2t)^2\ge0$. Since $Pz=z$ and $t\le2/3$, it follows that $|z_3|\le\sum_{j\ne3}|z_j|$. The third coordinate cannot dominate when $\|z\|_1<\sqrt2$.

For a possible dominant coordinate $i$, let $\theta_i$ be the direction of row $i$ of $J$, considered modulo $\pi$. The input angles $\psi$ with $|z_i|>1/\sqrt2$ form an open arc about $\theta_i$ of half-width at most $\pi/4$. The two possible arcs are disjoint because $\|z\|_2=1$. If both occur, take real lifts so that the first precedes the second and the second precedes the next copy of the first. Thus $0<\psi_2-\psi_1<\pi$ for angles in the respective lifted arcs.

For a unit input with dominant coordinate $i$ let $\delta=\arccos |z_i|<\pi/4$. Then $|\psi-\theta_i|\le\delta$ on the lift. Seek a first plane axis of angle $\theta$ such that $\theta$ lies in the interval of radius $\delta$ about $\psi$ for class 1, or about $\psi-\pi/2$ for class 2. Intervals within each class share a center direction $\theta_i$ or $\theta_i-\pi/2$. For two different classes the angle between the corresponding lines $z_1,z_2$ is at least $\pi/2-\delta_1-\delta_2$ by the angle triangle inequality with the perpendicular coordinate axes. Isometry and the order of the lifts translate this to

$$
 |\psi_2-\pi/2-\psi_1|\le\delta_1+\delta_2 .
$$

Thus all intervals intersect pairwise. Their lower endpoints have supremum at most the infimum of their upper endpoints, giving a common $\theta$. In a single class one can simply use its center direction. In the absence of either class any axes work.

Set $g(x)=\cos x+\sin x$ on $[0,\pi/4]$. In the resulting plane axes $\|Qx\|_1\le g(\delta)\le\|Jx\|_1$, since the other coordinates of $Jx$ have Euclidean norm $\sin\delta$. For all unit inputs excluded initially the bound follows from $\|Qx\|_1\le\sqrt2$. This proves the claim.

Apply the claim simultaneously to every column of both oriented products, using the isometric image of $S$ determined by $L$. No choice of private right axes is lost. We may therefore restrict the common image of $S$ to the first two coordinate axes when minimizing the entrywise bounds. This orientation can be extended to map the rest of $\operatorname{im}A$ to the next axes, so the partial identity construction attains those bounds.

## Private right rotations and the common-axis tradeoff

For fixed plane axes let $x$ be the angle between the leading left singular line and its nearest coordinate line. The two row lengths are $c=c(x)$ and $d\le c$. Their absolute inner product is $(a^2-b^2)\sin x\cos x$ and the square root of their Gram determinant is $ab$. We claim the minimum of the sum of their entrywise norms over right rotations is $F(x)$.

If $d=0$, put the nonzero row on an axis. Otherwise let $\omega$ be the acute or right angle between the two row lines and $\kappa=\min(\omega,\pi/2-\omega)$. For each normalized row let $y_j$ be its angle to the nearest coordinate line, capped at $\pi/4$. Its entrywise norm is at least $g(y_j)$. Before the cap this follows by taking the largest coordinate and the Euclidean norm of the rest. Beyond it, the largest coordinate is at most $1/\sqrt2$, implying an entrywise norm at least $\sqrt2$. Coordinate lines are either identical or perpendicular, so $y_1+y_2\ge\kappa$ by the triangle inequality for line angles. Capping preserves that bound.

Since $g$ is increasing and concave, the smallest $c g(y_1)+d g(y_2)$ subject to this constraint occurs at $y_1=0,y_2=\kappa$. The value is $c+d(\cos\omega+\sin\omega)=F(x)$. Align the longer row with the first axis, and put the other row in the first two coordinates. This realizes the bound, also for collinear rows when only one coordinate is available.

For monotonicity and concavity put $r=b/a<1$ and $t=\tan x$. Differentiation gives

$$
 F'(x)=\frac{a(1-r^2)\,Q(t)}{\sqrt{1+t^2}(1+r^2t^2)^{3/2}},\qquad
 Q(t)=1-(1-r)t+r(1-r)t^3-r^2t^4 .
$$

On $[0,1]$,

$$
 Q'(t)=-(1-r)+t[3(1-r)rt-4(rt)^2]
 \le -(1-r)+9t(1-r)^2/16<0.
$$

Since $Q(1)=2r(1-r)\ge0$, the derivative of $F$ is positive on the interior and strictly decreasing. This proves the required properties, including rank one.

For the two tasks the nearest-axis angles $x_1,x_2$ satisfy $x_1+x_2\ge\phi$ by the same angle triangle inequality. Hence every pair of losses is bounded below coordinatewise by a pair on the claimed curve. Conversely the plane axes modulo $\pi/2$ form a circle on which the two leading directions are distance $\phi$ apart. Choose an axis along a shortest arc between them at distance $x$ from the second direction. The two nearest-axis angles then equal $\phi-x,x$. The private rotations and partial identity give equality.

### Randomization of axes changes the answer

If the decoder is given two sets of axes and one mode bit, and the rounding law obeys all hypotheses conditional on that mode, mixing the two endpoint policies attains the line segment between $(E_1(\phi),N_2)$ and $(N_1,E_2(\phi))$. No distribution of axes with those conditional properties improves on it. Concavity gives, for every deterministic policy,

$$
 \frac{D_1-N_1}{E_1(\phi)-N_1}+
 \frac{D_2-N_2}{E_2(\phi)-N_2}\ge1.
$$

Taking expectations preserves the inequality. Strict concavity shows why using supporting weights alone would miss every interior deterministic optimum in this noncommuting case.

### Examples and limits

Take $A=I_2$, $B_1=e_1$ and $B_2=(1,1)^\top/\sqrt2$. Each nuclear floor is zero and $\phi=\pi/4$. Here $E_t(x)=g(x)-1$. At $B=0$ the minimum task-1 error is $\sqrt2-1$. The equal-error deterministic solution has error $g(\pi/8)-1$ in each task, strictly larger than the endpoint mixture's $(\sqrt2-1)/2$. Replacing $B_2$ by $e_2$ keeps both individual singular lists and removes the conflict. Thus the separate nuclear norms miss the common-axis constraint. In this plane the separate singular values and the spectrum of the combined Gram determine the angle. Indeed,
$H_t|_S=b_t^2 I+(a_t^2-b_t^2)u_tu_t^\top$,
and $2\operatorname{tr}(H_1H_2)$ follows by subtracting $\operatorname{tr}(H_1^2)+\operatorname{tr}(H_2^2)$ from $\operatorname{tr}((H_1+H_2)^2)$. Expanding the product recovers $|u_1^\top u_2|^2$ whenever both gaps are positive.

For a full-rank example in the same plane take $B_1=\operatorname{diag}(1,1/2)$ and $B_2$ equal to that matrix rotated on the left by $\pi/4$. Each separate floor is $1/4$. At the task-2 floor the task-1 optimum is $6/\sqrt{10}-5/4$, by substituting $c=\sqrt{5/8}$ and $ab+(a^2-b^2)/2=7/8$ into the formula.

Product unbiasedness is essential. In the scalar example $A=B_1=B_2=1/2$ complementary fair bits for the weight and both inputs make both decoded products zero, giving each loss $1/16$. The product-unbiased floor is $3/16$. All coefficient marginals still round adjacently without overload. For operator norms above one the partial identity may violate the range, and for joint image dimension above two only the simultaneous-minima criterion has been proved here. A follow-up is whether a comparable compression of entrywise norms is available in dimension three.

Run `python3 -B check_shared.py` for a floating-point smoke check of the private-axis formula. Run `python3 -B check_axes.py` for 84 rational plane examples and 420 exact derivative evaluations. The script uses floating angles to propose a rational rotation. It checks the resulting norm inequality in rational arithmetic on every ray perpendicular to a row of the isometry. On each cone between consecutive rays the right-hand norm is linear and the left-hand norm is subadditive and positively homogeneous, so this certifies every direction of each tested plane. These finite checks illustrate the proof and do not establish the universal statements.
