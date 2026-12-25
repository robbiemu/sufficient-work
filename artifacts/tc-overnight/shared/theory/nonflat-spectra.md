# Deterministic budgets with non-flat singular spectra

The folded-angle allocation in [the deterministic budget note](deterministic-planes.md) is a lower bound for **all** nonzero spectra in the same model. It is sharp at every feasible budget exactly when the nontrivial principal planes can be chosen to reduce both Grams, carry the respective least positive singular values and leave a commuting remainder. In fact sharpness at the two endpoints suffices. A separate equality criterion identifies which whole-plane assignments can meet the linear bound even when this condition fails.

## Model and statement

Take nonzero $C_t=AB_t$ for $t=1,2$ with $A$ of size $m\times k$, $B_t$ of size $k\times n_t$ and $\|C_t\|_{\rm op}\le1$. The common orthogonal left map $L$, private orthogonal right maps $R_t$ and common $G\in GL(k)$ are fixed before rounding. All entries of $LAG$ and $G^{-1}B_tR_t^\top$ are in $[-1,1]$. Round each entry adjacently to $\{-1,0,1\}$ with the correct mean, using a single shared weight decode $U$ and private input decodes $V_t$. Require $\mathbb E UV_t=T_t=LC_tR_t^\top$ and put $D_t=\mathbb E\|UV_t-T_t\|_F^2$. Couplings satisfying these assumptions are unrestricted. The two-bit scalar format costs $2k(m+n_1+n_2)$ bits. The real transforms and their application are free.

Write $S_t=\operatorname{im} C_t$, $P_t=P_{S_t}$ for orthogonal projection, $H_t=C_tC_t^\top$, and $s_t$ for the least positive singular value of $C_t$. Put
$$
 N_t=\|C_t\|_*-\|C_t\|_F^2,\qquad E_t=(D_t-N_t)/s_t,
 \qquad \ell=\pi/4,\quad f(x)=\cos x+\sin x-1,\quad d=f(\ell)=\sqrt2-1.
$$
Use $f$ on $[0,\ell]$ and write $I$ for its inverse there. Fold each principal angle $u$ between $S_1,S_2$ to $\min(u,\pi/2-u)$, keeping only positive values $p_1,\ldots,p_h$. Set $w_i=f(p_i)$ and $F=\sum_i w_i$.

**General lower bound.** Every policy admits an allocation
$$
 x_{1i}+x_{2i}=p_i,\qquad x_{ti}\ge0,\qquad
 \sum_i f(x_{ti})\le E_t . \tag{1}
$$
For $D_2\le b$ put $B=(b-N_2)/s_2$. Negative $B$ is infeasible. For $B\ge F$ the lower bound on $D_1$ is $N_1$. For $0\le B<F$ it is
$$
 \boxed{N_1+s_1\min_{J,i}\left[
 \sum_{j\notin J\cup\{i\}}w_j+ f\big(p_i-I(B-W_J)\big)
 \right]},\qquad W_J=\sum_{j\in J} w_j ,
$$
where $i\notin J\subseteq\{1,\ldots,h\}$ and $0\le B-W_J\le w_i$.

**Sharpness at every budget.** The following are equivalent.

1. The lower bound is the infimum for every $B\ge0$.
2. It is the infimum at $B=0$ and $B=F$.
3. There is an orthogonal decomposition into the nontrivial principal planes and a remainder, all reducing both Grams. On each plane $H_t=s_t^2 P_t$ for both tasks. The Grams commute on the remainder.

Under these conditions every allocation is attainable with equality in the cost inequalities of (1). An optimum at each budget assigns whole planes and splits at most one.

**Equality at a single point of the line $E_1+E_2=F$.** Such a pair is attainable exactly when there is a decomposition as in condition 3 with the following relaxation. Assign each plane to one task. Only the assigned task needs $H_t=s_t^2 P_t$ there. For each task the weights of its assigned planes sum to the specified $E_t$. Both Grams must still reduce the planes and commute on the remainder. These conclusions include $h=0$.

## Dependencies and proof of the budget formula

The inputs used here are the revisions in [the plane review manifest](../../reviews/planes/inputs.sha256). The relevant earlier arguments are [angular transport](deterministic-planes.md), [matching allocation](matching-budget.md), the first scalar estimates of [frame reduction](frame-reduction.md), the stronger clipped bound of [the principal-angle note](principal-angles.md) and [the gauge construction](nuclear-axes.md). See the [plane](../../reviews/planes/review.md), [principal-angle](../../reviews/principal/review.md) and [axis](../../reviews/axes/review.md) reviews. The new step for (1) is the matrix inequality below.

Write $\|M\|_{1,e}=\sum_{ij}|M_{ij}|$. Since $Z^2\ge|Z|$ for integer $Z$, product unbiasedness gives
$$
 E_t\ge\|M_t\|_{1,e}-\|M_t\|_*,\qquad M_t=T_t/s_t.
$$
A matching is a subspace spanned by unit vectors on disjoint coordinate supports of size one or two. Its cost sums $f$ of the angles to their nearest coordinate lines. The distance between equal-dimensional subspaces is the sum of their ordinary principal angles.

**Matrix inequality.** For a real rank-$r$ matrix $M$ with every positive singular value at least one, there are $S'\subseteq\operatorname{im}M$ of dimension $k'$ and a matching $W$ of that dimension with
$$
 \operatorname{cost}(W)+\operatorname{dist}(W,S')+d(r-k')
 \le \|M\|_{1,e}-\|M\|_* . \tag{2}
$$
For general least positive singular value $s$, multiply the left side by $s$ by applying (2) to $M/s$.

Apply (2) to each $M_t$. The two matchings admit an allocation at their respective costs. Moving them to the two selected subspaces and adding the omitted dimensions preserves an allocation after charging each side its own distance and $d$ per addition, by angular transport. Common left rotation preserves the principal angles. This proves (1). Spending all of $B<F$ and using $y_i=f(x_{2i})$ leaves a sum of concave functions $f(p_i-I(y_i))$ on a box with a fixed sum. Moving any two interior coordinates to an endpoint in a no-worse direction proves the finite formula.

For attainment under condition 3 use common eigenvectors on the remainder and choose common axes on each principal plane at the desired distances from the two line pairs modulo $\pi/2$. Private right axes put singular directions on separate columns. The normalized entrywise excesses are exactly the two sums in (1). For a whole-plane assignment in the single-point assertion, use the unassigned task's line as an axis. Its singular scale on that plane can be arbitrary. Only the assigned task pays the weight.

In both constructions place all active directions first, then extend through $\operatorname{im} A$ before its orthogonal complement. Lifts of the first $\operatorname{rank} A$ axes through $LA$ followed by a sufficiently large finite multiple of a kernel basis give an invertible $G$ with deterministic partial identity weight. The active input rows equal target rows and are in range. A common kernel multiplier puts the others in range for both tasks. Adjacent input rounding attains the entrywise bound. The same argument on singular axes of task 2 gives feasibility for $B\ge0$ without condition 3.

## Why equality forces the stated singular directions

It suffices to analyze the entrywise excesses at fixed outer axes. For one $M=M_t$ let $Y$ be its polar partial isometry. For corresponding columns $x,y$ define
$$
 Q=\|y\|_2^2,\qquad H_x=\langle x,y\rangle,\qquad
 \Delta=\|x\|_1-H_x,\qquad \beta=I(\min(\Delta,d)).
$$
The singular decomposition gives $H_x\ge Q$, $\sum Q=\operatorname{rank}M$, and $\sum\Delta=\|M\|_{1,e}-\|M\|_*$. For $J_c(v)=\sum_i\min(c,v_i)$ the stronger clipped bound gives
$$
 J_c(p)\le \sum_{t,j}\min(c Q_{tj},\beta_{tj})
 \le J_c((\beta_{tj})_{t,j}),\qquad 0\le c\le\ell .
$$
Integrating against $-f''(c)>0$ gives
$$
 F\le\sum_{t,j} f(\beta_{tj})\le\sum_{t,j}\Delta_{tj}\le E_1+E_2.
$$
If equality holds, $\Delta\le d$ in every column and both continuous clipped comparisons are equalities for every $c$. Thus the positive $\beta$ values form exactly the multiset of positive folds by the slopes of $J_c$. Each positive $\beta$ has $Q=1$ by taking small $c$. A nonzero column with $\Delta=0$ is a multiple of a signed coordinate, with $y$ that coordinate, by equality in $\langle x,y\rangle\le\|x\|_1\|y\|_\infty$. Zero columns have $Q=0$ by the singular decomposition. Thus each task has precisely its rank many nonzero columns.

For a nonzero column let $\rho=\|x\|_1/\|x\|_2$. We have $\|x\|_2\ge1$ and $\rho\le1+\Delta\le\sqrt2$. Keep all columns whose largest magnitude $a$ strictly exceeds the sum $u$ of the others. Write $\theta=\arctan(u/a)$. Then
$$
 f(\theta)\le\rho-1\le\Delta=f(\beta).
$$
The pivots are distinct within each task. Indeed $H_x/\|x\|_1\ge1/\sqrt2$. If the polar pivot magnitude $b$ were at most $1/\sqrt2$, the ratio would be at most
$$
 (ab+u\sqrt{1-b^2})/(a+u)\le(b+\sqrt{1-b^2})/2\le1/\sqrt2.
$$
Equality forces $H_x=1=Q$ and $b=1/\sqrt2$. This gives $x=y$ by the singular decomposition, contradicting strict dominance since the remaining entries then have Euclidean norm $1/\sqrt2$. The polar row norms are at most one, proving distinctness.

Every omitted nonzero column has $\rho=\sqrt2$ by $\|x\|_2^2\le\|x\|_\infty\|x\|_1$ and the absence of a strictly dominant pivot. Equality forces exactly two equal magnitudes. Also $\Delta=d$ forces $x=y$ of length one. The graph argument in the principal-angle note gives a move from the kept span to its pivot axes at cost at most $\sum\theta$. Indeed after scaling pivots to one the columns read $\binom{A_0}{B_0}$, the strictly column diagonally dominant $A_0$ is invertible, and $Z A_0=B_0$ gives $\|Z_j\|_1\le\tan\theta_j$ by first bounding the maximum by one. The principal angles are $\arctan\sigma_j(Z)$, whose sum is at most $\sum_j\arctan\|Z_j\|_2$ by concavity in the squared lengths.

The clip at $\ell$ now bounds $\sum_i p_i$ by the sum of the kept $\theta$ values plus $\ell$ per omitted nonzero column in the two tasks. This is at most $\sum_{t,j}\beta_{tj}=\sum_i p_i$. Thus every kept $\theta=\beta$. For a positive $\theta$, equality forces $\|x\|_2=1$, $x=y$, and exactly two nonzero entries by the Euclidean bound on the tail. Consequently both matrices have mutually orthogonal nonzero columns within each task. Across both tasks exactly $h$ columns are on pairs of coordinates, all at the respective minimum scales before normalization.

Draw these $h$ pairs as edges on the coordinates, counting repeats. A connected component with $j\ge1$ edges has at most $j+1$ vertices, hence at most $\lfloor(j+1)/2\rfloor$ positive folds since each uses a plane. Components reduce both projections and coordinate-only directions give no folds. Achieving $h$ requires one edge per component and exactly one fold there. The other task therefore occupies exactly one of those two axes. All remaining directions are coordinate directions. This proves the single-point necessity, with the task carrying each edge paying its fold weight.

The same necessity holds for limits of loss pairs on the line. The outer axes have a converging subsequence by compactness, and their entrywise excesses are continuous. The linear bound forces equality for the limiting matrices. Thus sharp infima at the two endpoints give the two whole-plane assignments entirely to one task at a time. The sum of all nontrivial planes is canonical, namely $\operatorname{im}(P_1P_2-P_2P_1)$, since the commutator is invertible on each positive-fold plane and zero on the remainder. On this common subspace each endpoint forces the charged task's Gram to equal $s_t^2P_t$. Taking both endpoints proves condition 3, even for repeated angles. This finishes the sharpness claims subject to (2).

## Proof of the matrix inequality

All terminating decimals below are exact rationals. In this matrix proof subscripts index columns, and $C_j,D_j$ denote local column costs, separate from the original products and task losses. We may first rotate the columns of $M$ to minimize its entrywise norm by compactness. This preserves its singular values and image. It suffices to prove (2) for the smaller right side.

### Selecting and charging columns

Use the polar notation above without assuming equality. Select the columns with $\Delta<dQ$. For a selected column put $n=\|x\|_2$, $v=x/n$, $\rho=\|v\|_1$ and
$$
 D=\rho-1,\quad C=\Delta+d(1-Q),\quad B_0=C-D,\qquad
 \gamma=\frac{n^2+1-2Q}{n^2}.
$$
Since $H_x\ge Q$ and $H_x\le n\sqrt Q$, one has $n\ge\sqrt Q$ and $\Delta\ge\sqrt Q\,\rho-Q$. Selection gives
$$
 \rho<\sqrt{2Q},\quad Q>1/2,\quad C<d,\quad
 B_0\ge(1-Q)\left(\sqrt2-\frac{\rho}{1+\sqrt Q}\right)
 \ge(1-Q)/\sqrt2 .
$$
In particular the pivot strictly dominates the sum of the other magnitudes. The polar pivot exceeds $1/\sqrt2$ since $H_x/\|x\|_1>1/\sqrt2$, using the same weighted average argument as above with polar norm at most one. The pivots are distinct. Thus the selected columns are independent. Let $S'$ be their span and $k'$ their number. The unselected columns pay $\Delta\ge dQ$, so
$$
 \sum_{\rm selected} C+d(r-k')\le\sum\Delta.
$$
We need only bound the matching cost and distance by the sum of $C$.

Two useful controls replace orthogonality of the selected columns. First, the polar columns can be extended to orthonormal columns by appending the rows of $I-Y^\top Y$. The angle of each lifted $y$ to $v$ padded by zeros is less than $\arccos(\rho/\sqrt2)$ by $H_x/\|x\|_1>1/\sqrt2$.

Second, for distinct selected columns,
$$
 |\langle v_i,v_j\rangle|\le\sqrt{\gamma_i\gamma_j}. \tag{3}
$$
Indeed $M^\top M-Y^\top Y$ and $I-Y^\top Y$ are positive semidefinite with diagonal entries $n^2-Q$ and $1-Q$. Their difference has off-diagonal entries $\langle x_i,x_j\rangle$. Apply the two diagonal bounds and Cauchy's inequality.

With pivot signs chosen positive, transposed nonzero entries of the selected pivot block cannot have opposite signs. Otherwise a two-column rotation decreasing both absolute off-diagonal entries has one-sided derivative at most minus the sum of the pivots plus the sum of both nonpivot absolute sums. This is strictly negative, contradicting the minimizing rotation.

### Angular charges

Use the [frame reduction](frame-reduction.md) majorant
$$
 \Lambda(\theta)=
 \begin{cases}
 \theta&0\le\theta\le .4,\\
 .4+(\cos^2(.4)-\cos^2\theta)/\sin(.8)&.4\le\theta\le\pi/2.
 \end{cases}
$$
It dominates $\theta$, and $L_0(t)=\Lambda(\arccos\sqrt t)$ is concave and decreasing. We can charge orthogonal groups of targets separately. In each group use the principal angles to any equal-dimensional comparison space in $S'$ and sum $\Lambda$ on those angles. The total bounds $\operatorname{dist}(W,S')$. To see this, choose a target basis in each group diagonalizing its compression of the comparison projection. Projection onto $S'$ increases the squared projected lengths. Apply the diagonal Jensen bound for $L_0$ to the compression of $P_{S'}$ on the whole target basis. If the comparison space is the graph of a matrix $Z$ over its target group, its charge is at most $\|Z\|_*$. Indeed $\Lambda(\arctan t)\le t$ for $t\ge0$. Above the join the derivative is $2t/((1+t^2)^2\sin(.8))\le 9/(8\sqrt3\sin(.8))<1$.

Use the pivot as target when $C\ge\Lambda(\theta)$, with $\theta$ the angle of $v$ to its pivot. Call all other selected columns active. An active column has $D<\min(d,\Lambda(\theta))$. The single-vector estimates from the start of the frame reduction apply directly to $v$ with no budget beyond $D$. Scale the pivot to one and denote the magnitude of its largest remaining entry by $m>0$ and the absolute sum outside these two positions by $u$. Then
$$
 u\le\min\{H,\,P m,\,(1-\sqrt m)^2\},\qquad H=.14,\quad P=.31. \tag{4}
$$
Indeed in the unit column the residual sum is at most $.121$ and less than $.295\sin\theta$, while the secondary magnitude exceeds $\sqrt{1-.295^2}\sin\theta$. This proves the ratio bound. For $\theta\le .5$ divide $.121$ by $\cos(.5)$. Above $.5$ divide $(d-f(.5))/.84$ by $1/\sqrt2$, using the residual estimate there. Finally $1+m+u<\sqrt{2(1+m^2+u^2)}$ and $m+u<1$ give the last bound.

For each active column we will also use
$$
 B_0\ge D\gamma/2,\qquad d-D>d\gamma/2 . \tag{5}
$$
If $n\le1$ then $\gamma=1-(2Q-1)/n^2\le2(1-Q)$ since $Q>1/2$. Thus $B_0\ge(1-Q)/\sqrt2\ge d\gamma/2$. If $n\ge1$, then $B_0\ge D(n-1)+d(1-Q)$ by $H_x\le n$. This implies the first inequality since $n-1\ge(1-1/n^2)/2$. Also $C<d$ gives $D<dQ/n$ and $1-Q/n\ge\gamma/2$ by $(n-1)(n+1-2Q)\ge0$. This proves (5).

### When a secondary coordinate is another pivot

We show that the active column can use its pivot as target in this case. After signs, the two pivot-normalized columns have the form
$$
 e_j+a e_i+r,\qquad e_i+b e_j+w,\qquad b\ge0,
$$
where $i$ is the secondary coordinate, both tails avoid $i,j$, $\|r\|_1=u$ and $t=\|w\|_2$. The sign restriction above gives $b\ge0$. Set $W_0=b+t<1$. The lifted polar angle bounds give
$$
 a+b-ut < 1-(a+u)W_0,\qquad a(1+W_0)+b\le1.
$$
Indeed the two polar deviations are strictly less than $\ell-\arctan(a+u)$ and $\ell-\arctan W_0$, since the norm ratios are bounded below by $1+f$ at these arctangents. By the orthogonal lift, the absolute inner product of the unit columns is below $\cos(\arctan(a+u)+\arctan W_0)$. Multiplying by their two unnormalized lengths gives the first bound.

Subtract $(a-ut)/(1+t^2)$ times the second column from the first. Its angle to $e_j$ has tangent at most
$$
 \frac{(at+u)\sqrt{1+t^2}}{1+t^2-b(a-ut)}
 \le \frac{aW_0+u}{\sqrt{1+W_0^2}} .
$$
The first bound follows by taking the Euclidean norm of the $i$ component and the remaining tail. For the second, use $\sqrt{(1+t^2)(1+W_0^2)}\le1+t^2+bt+b^2/2$. After cross multiplication it suffices that
$$
 (a-ut)(1-aW_0-u)\ge b(at+u)/2 .
$$
This follows from $1-aW_0-u\ge a+b-u\ge b$ and $1-P>(1+P)/2$.

Define
$$
 G(a)=\frac{1+a}{\sqrt{1+a^2}}-1,\qquad
 D(a,u)=\frac{1+a+u}{\sqrt{1+a^2+u^2}}-1 .
$$
The latter is a lower bound on $D$ for this column. With $A=\sqrt{1+a^2}$,
$$
 D(a,u)\ge G(a)+u/A-u^2/(\sqrt2 A^2). \tag{6}
$$
This follows by rationalizing the denominator difference and using $1+D(a,u)\le\sqrt2$. The final tangent bound is increasing in $W_0$ up to one, so take $W_0=\min(1,(1-a)/a)$. We verify that the resulting angle is below $.4$ and at most $D(a,u)$.

* For $a\le .5$ the tangent is $(a+u)/\sqrt2$. By (4), $a+u\le .586$, using $u\le Pa$ up to $.25$ and increase of $a+(1-\sqrt a)^2$ thereafter. Also $G(a)\ge\arctan(a/\sqrt2)$ by concavity of the difference and the endpoints. Indeed $G''=(2a^2-3a-1)/(1+a^2)^{5/2}\le-1/(1+a^2)^{3/2}$, and the magnitude of the arctangent's second derivative is at most $a/\sqrt2$. The coefficient of $u$ after factoring (6) exceeds $1/\sqrt2$.
* For $a\ge .5$ the term from $aW_0$ divided by $\sqrt{1+W_0^2}$ is at most $1/(2\sqrt2)$ by symmetry or differentiation of $a(1-a)/\sqrt{a^2+(1-a)^2}$. Up to $.57$ the coefficient of $u$ in the tangent is at most $.8$ and $u<.086$. Here (6) gives $D(a,u)\ge G(.5)+.8u$. Above $.57$ use $u<.061$ and $D(a,u)\ge .363+.663u$. These suffice since $\arctan(1/(2\sqrt2))<.34<G(.5)$, arctangent is 1-Lipschitz, and the tangents stay below $.4227<\tan(.4)$.

This pays the entire angular charge by the active column's own budget. The comparison vector belongs to the full selected span, and the other pivot need not itself be a singleton target.

### Eliminating the pivot entries inside a group

Group the remaining active columns by their secondary coordinate $l$. This coordinate is outside **all** selected pivots. Each group may use it once in a matching. The following argument treats one group, using only its own columns for the comparison space.

Scale each pivot to one and use coordinate signs to make every secondary entry in this group positive. The columns are
$$
 e_j+m_j e_l+\sum_{i\ne j} A_{ij}e_i+t_j .
$$
The sum runs over the other group pivots. Let $h_j=\sum_i|A_{ij}|$ with $A_{jj}=0$, $u_j=h_j+\|t_j\|_1$ and use (4). Write the span as a graph over the group pivots, with columns
$$
 e_j+a_j e_l+r_j,\qquad R_j=\|r_j\|_2 ,
$$
where both $r_j,t_j$ avoid the group pivots and $l$. This graph exists by strict column diagonal dominance. Its lower vectors $Z_j=a_j e_l+r_j$ satisfy
$$
 Z_j=m_j e_l+t_j-\sum_i A_{ij}Z_i .
$$
The maximum of $\|Z_j\|_1$ is less than one by evaluating at a maximizing column and using $m_j+u_j<1$. Hence $\|Z_j\|_1\le m_j+u_j$ and $a_j>0$. The same argument on the residual part gives $\max_j\|r_j\|_1\le H$, since $\|t_j\|_1=u_j-h_j\le H-h_j$. With $a=\max_j a_j$ we obtain
$$
 |a_j-m_j|\le a h_j,\qquad R_j\le u_j-(1-H)h_j\le\min(H,P a_j).
$$

Here are explicit bounds for the cost of eliminating those pivot entries. For a column of effective slope $x=a_j$ start with $U=H$ and update three times
$$
 U\ \leftarrow\ \min\left(U,\ P\min(1,x+aU),\ (1-\sqrt{\max(0,x-aU)})^2\right).
$$
Each $U$ bounds $u_j$ by (4). Put
$$
 m_0=\max(0,x-aU),\quad V=\sqrt{1+\min(1,x+aU)^2+U^2},
 \quad z=\min(a,1-H),
$$
$$
 L_x=\max\left(0,\frac{1-H-z}{V}+
 \frac{z m_0(1+m_0)}{(1+(m_0+zU)^2+U^2)^{3/2}}-
 \frac{(1-z^2)U}{\sqrt2}\right). \tag{7}
$$
Write $U_x,V_x$ for these bounds, with the group maximum $a$ understood. We claim that
$$
 D_j\ge D(x,R_j)+L_x h_j . \tag{8}
$$

To prove it suppress $j$, put $m=m_j$, $h=h_j$, $t=\|t_j\|_1$ and
$$
 p=\sqrt{1+m^2+t^2+h^2},\qquad v=\sqrt{1+(m+zh)^2+(t+Hh)^2}.
$$
The original norm ratio is at least $(1+m+t+h)/p$. The effective ratio $1+D(x,R_j)$ is at most $(1+m+zh+t+Hh)/v$. Indeed $D$ is increasing in both coordinates on the nonnegative triangle with sum at most one. If $x>m+zh$ then $z=1-H$ and $x+R_j\le m+t+h$. Increase the total to $m+t+h$ and balance the two coordinates to $m+zh,t+Hh$, keeping the larger one first. This increases the ratio since $t+Hh\le u_j\le Pm$.

At $z=1-H$ the upper ratio has the same numerator as the lower ratio and $v\ge p$ since $h\le Pm$. Thus at every smaller $z$ the difference is still nonnegative and the upper ratio is below $\sqrt2$. The difference equals
$$
 \frac{(1-H-z)h}{p}+
 \frac{(1+m+zh+t+Hh)(v^2-p^2)}{pv(p+v)} .
$$
Use $v^2-p^2\ge2mzh-(1-z^2)h^2$. The negative term costs at most $(1-z^2)Uh/\sqrt2$ by the upper ratio bound. For the positive term both denominators $p,v$ are at most $\sqrt{1+(m+zU)^2+U^2}$. The function
$$
 \frac{m(1+m)}{(1+(m+zU)^2+U^2)^{3/2}}
$$
is increasing on $[0,1]$. After clearing the denominator its derivative has sign given by
$(1-m)(1+3m+m^2-zUm)+(1+2m)(1+z^2)U^2$. Using $p\le V$ proves (8). Since $D_j<d$, we also get
$$
 R_j\le C_0(a_j),\qquad C_0(x)=\min\{H,Px,(1-\sqrt{x})^2\}
$$
by $x+R_j<1$ and rearrangement of $D(x,R_j)<d$.

### The two largest slopes

For a group of one column use the single-vector conclusion (2) of [frame reduction](frame-reduction.md). Otherwise order the effective slopes as $a\ge b\ge\cdots$ and write $R=R_1$, $S=R_2$. Define
$$
 Q_0=(ab-U_aU_b)_+,\qquad
 \lambda(w)=\min\left\{\frac{L_a}{1+ab},\frac{L_b}{1+a^2},
                          \frac{w}{V_a V_b}\right\}.
$$
The budgets of the first two columns satisfy
$$
 \begin{aligned}
 C_1+C_2&\ge D(a,R)+D(b,S)+\lambda(\sqrt{G(a)G(b)})Q_0,\\
 2d&>G(a)+G(b)+\lambda(d)Q_0 . \tag{9}
 \end{aligned}
$$
Indeed for $\beta=|\langle v_1,v_2\rangle|$ the original pivot-normalized columns give
$$
 V_a V_b\,\beta
 \ge ab-U_aU_b-(1+ab)h_1-(1+a^2)h_2.
$$
The secondary contribution is $m_1m_2\ge ab-ab h_1-a^2 h_2$. The two pivot contributions lose at most $h_1+h_2$, and the scalar product of the remaining tails loses at most $U_a U_b$. By (3) and (5) the extra budgets $B_{01}+B_{02}$ are at least $\sqrt{D_1D_2}\,\beta\ge\sqrt{G(a)G(b)}\,\beta$. Likewise $(d-D_1)+(d-D_2)>d\beta$. Adding the respective savings from (8) proves (9).

Rotate the first pivot toward $e_l$ by $\alpha\in[0,\arctan a]$ and keep all other group pivots. Put
$$
 c=\cos\alpha,\quad s=\sin\alpha,\quad v=c+as,\quad
 q=\frac{ac-s}{v},\qquad A=\sqrt{1+a^2}.
$$
Here $q\in[0,a]$ and any such $q$ determines $\alpha$. Over this target the graph has first column $(q,r_1/v)$ and other columns $(a_j/v,r_j-sa_j r_1/v)$. This follows by subtracting the new pivot component using the first column. The angular charge is at most the nuclear norm of this graph. First pay $\sum_{j>1}R_j$ for the $r_j$ terms by the triangle inequality. In the remaining matrix only the common coordinate and the direction of $r_1$ occur. Combining all columns after the first by an orthogonal change gives nuclear norm
$$
 N(T)=\left\|\begin{pmatrix}q&T/v\\ R/v&-sRT/v\end{pmatrix}\right\|_*,
 \qquad T=\sqrt{\sum_{j>1}a_j^2}.
$$
The zero residual case follows by padding. The function $N$ is 1-Lipschitz since $\sqrt{1+s^2R^2}\le v$, using $v\ge1/c$.

Each slope $x$ after the first two increases $T$ by at most $dx$, since the old value is at least $x$. That column can pay its full charge by
$$
 D(x,r)-r\ge dx,\qquad 0\le r\le C_0(x). \tag{10}
$$
In fact $G''\le-1/(2\sqrt2)<-1/3$ gives $G(x)-dx\ge x(1-x)/6$. By (6) the loss compared with $G(x)$ is at most $(x^2/2+Px/\sqrt2)r$. Up to $.4$ use $r\le Px$, and above $.4$ use $r\le(1-x)^2/(1+\sqrt{x})^2$. Both give (10).

It remains to choose $q$ so that
$$
 f(\alpha)+N(b)\le D(a,R)+D(b,S)-S+\lambda(\sqrt{G(a)G(b)})Q_0 . \tag{11}
$$
This final scalar step and its certificate follow. The group arguments then yield a single matching, since each group uses only its own pivots and at most one outside coordinate unique to it. Summing the angular charges and using the selection budget proves (2).

## Scalar proof and certificate for (11)

Let $T_0=b+R$, $q=zT_0$, $h_q=\sqrt{1+q^2}$ and $P_0=bR/T_0$. Use $z=k(1-a)/(1+a^2)$ with $k$ from the table. At shared endpoints either adjoining choice works.

| Range of $a$ | Range of $b$ within $[0,a]$ | $k$ |
| --- | --- | --- |
| $[0,.25]$ | all | $.75$ |
| $[.25,.42]$ | all | $1$ |
| $[.42,.5]$ | all | $1.5$ |
| $[.5,.63]$ | $b\le .3$ | $1$ |
| $[.5,.63]$ | $b\ge .3$ | $1.8$ |
| $[.63,1]$ | all | $1$ |

The square of the nuclear norm of a two by two matrix is its squared Frobenius norm plus twice the absolute determinant. Using $1/v=h_q/A$ and $s/v=(a-q)/A^2$ gives
$$
 N(b)^2=T_0^2(1+q^2)/A^2+
 \left(q+\frac{bR(a-q)}{A^2}\right)^2 .
$$
Also $1+f(\alpha)=(1+a-(1-a)q)/(A h_q)$. Thus the left side of (11) minus $G(a)$, divided by $T_0$, is
$$
 \Psi=\sqrt{\frac{1+q^2}{A^2}+
         \left(z+P_0\frac{a-q}{A^2}\right)^2}
 -\frac{z}{A h_q}\left(1-a+\frac{(1+a)q}{1+h_q}\right). \tag{12}
$$
Put $B=\sqrt{1+b^2}$, $S_0=C_0(b)$ and
$$
 J=\frac1A-\frac{C_0(a)}{\sqrt2 A^2},\qquad
 K=\frac{2}{B(1+b+B)}-\frac{bS_0}{B(1+B)}
        -\frac{S_0^2}{\sqrt2\, b B^2}.
$$
By (6), $D(a,R)-G(a)\ge RJ$ and $D(b,S)-S\ge bK$. It therefore suffices to verify
$$
 0\le q\le a,\qquad
 \Psi\le\min\left(J,\ K+\lambda(\sqrt{G(a)G(b)})Q_0/b\right) . \tag{13}
$$
All groups here have $b>0$. The interval proof allows the limiting endpoint $b=0$.

For $a\ge .7$, write $e=1-a$. Then $C_0(a)\le .30 e^2$, $T_0\le a+C_0(a)\le1$, $q\le z=e/A^2\le a$ and $h_q\le1.021$. In $A\Psi$ apply $\sqrt{1+x}\le1+x/2$ to the square root. The resulting $q^2/2$ is covered by $z(1+a)q/(h_q(1+h_q))$. Since $P_0\le R$, this gives
$$
 A\Psi\le1+\frac{e^2}{A^2}\left(\frac{1.09^2}{2}-\frac1{1.021}\right)
 \le1-.30 e^2/A^2\le A J .
$$
In this range the certificate checks only that the second bound in (13) is at least $1/A$.

### Exact box test

The attached `certify_spectra.py` is part of the proof of (13). It splits the table at $.7$ and covers the resulting closed rectangles, intersected with $b\le a$, by bisecting a longest side when a box has not yet passed. All arithmetic is rational. Each square root of $x$ uses the endpoints $n/10^{12},(n+1)/10^{12}$ with $n=\lfloor\sqrt{\lfloor 10^{24}x\rfloor}\rfloor$. Write subscripts $-,+$ for lower and upper bounds.

* For each $x=a,b$ the three updates of $U_x$ use $x_++a_+ U$ and $x_- -a_+ U$ for the upper and lower estimates inside the minimum. Bound $V_x$ above. For (7) take $m_0=\max(0,x_- -a_+ U)$ and bound $z$ in that formula by the endpoints of $\min(a,1-H)$. Monotonicity in $m_0$ was proved above. In the positive term use the lower $z$ in the numerator and the upper in the denominator. The other terms use the upper $z$ in $1-H-z$ and the lower in $1-z^2$. This gives lower bounds for both $\lambda$ values.
* If $G(a_-)+G(b_-)+\lambda(d)_-(a_- b_- -U_a U_b)_+\ge 2d$ the box is excluded by (9). Otherwise in (13) use $Q_0/b\ge(a_- -U_a U_b/b_-)_+$ for positive $b_-$ and zero otherwise. Use upper bounds on both caps, with $S_0/b\le\min(P,(S_0)_+/b_-)$ when $b_->0$ and $P$ otherwise. Use upper denominators for the positive terms and lower denominators for the negative terms of $J,K$.
* For $a\le .7$, bound the new $z$ of (12) by monotonicity in $a$. Check $q\le a$ by $z_+(b_++r)\le a_-$ or $z_+(1+P)\le1$ with $r=C_0(a)_+$. Replace $P_0$ by the upper bound $p=b_+r/(b_++r)$. A pointwise upper bound on (12) is
$$
 \sqrt{\frac{1+q^2}{1+a_-^2}+
       \left(z_++p\frac{a_+-q}{1+a_-^2}\right)^2}
 -\frac{z_-}{A_+ h_q}\left(1-a_++\frac{(1+a_+)q}{1+h_q}\right).
$$
The bracket decreases with $a_+$ since $q/(1+h_q)\le1$. This expression is convex for $0\le q\le .7$. The square root is a Euclidean norm of an affine vector. Both $1/h_q$ and $q/(h_q(1+h_q))$ are concave there. For the latter the second derivative multiplied by $q^3 h_q^5$ is $(h_q-1)^2(2h_q^3-2h_q^2-6h_q-3)\le0$, and continuity covers zero. Therefore test only the endpoints $z_- b_-$ and $\min(a_+,z_+(b_++r))$.

The test covers 477 boxes by the convex comparison, 108 by the large-slope estimate and 46 by the exclusion. This completes (11) and the matrix proof.

## Examples and boundary

**A shared secondary coordinate.** Take $M=[e_1+a e_3,e_2+a e_3]$ with $a=6/17$. Its singular values are $19/17,1$. Each polar column has squared length one, yet the normalized input columns have inner product $36/325$. Thus the partial-isometry correlation bound with only polar column lengths would fail. Each column has budget $5/17<\arctan a$ by symmetry of the two diagonal entries of $M^\top Y$. The graph argument takes $q=66/325$ and rotates the first pivot to slope $828/5921$. The rotation cost plus the nuclear upper bound is below $.525<10/17$. This calculation uses the given columns directly and makes no assumption of a minimizing right rotation.

**Four unequal folds with larger commuting scales.** Specify directions by pairs of cosine and sine. Take
$$
 p=(4,3)/5,\quad q=(40,9)/41,\quad r=(12,5)/13,\quad u=(24,7)/25,
 \qquad x=(60,11)/61,\quad y=(2499,100)/2501.
$$
Use four disjoint coordinate pairs in ten dimensions. The first task uses directions $p,y,(1,0),u$ at scale $2/5$. The second uses $(1,0),(60,-11)/61,(5,12)/13,(1,0)$ at scale $1/3$. The third ordinary angle is complementary to $r$ and $x+y=q$ in angular notation. The first task also uses $4e_9/5$, the second $e_9/2$ and $e_{10}$. The first eight axes carry the nontrivial planes. Take $A=[I_{10}\ 0]$ and stack a constant kernel row of $3$ or $-7$ below the respective product to form each $B_t$. Use identity outer axes and scale the last inner coordinate by seven.

The normalized budget $374/793=f(r)+f(x)$ is above every single weight, and the complementary cost $F-374/793$ also exceeds every single weight. The normalized optimum is $42466/62525=f(p)+f(y)+f(u)$. The actual budget and answer are $37001/28548$ and $435072/312625$. The script compares all twelve candidates by the identity
$$
 f(t-I(w))=\cos t\sqrt{2-(1+w)^2}+\sin t(1+w)-1
$$
using signs and rational squares. It also integrates the two products and losses exactly over the intervals of one shared uniform draw.

**An interior equality without endpoint equality.** On two orthogonal coordinate planes use the same $p,q$ as above. Task 1 has singular directions $p,(1,0)$ with scales $2/5,4/5$. Task 2 has directions $(1,0),q$ with scales $4/5,2/5$. Take the shared factor to be the identity and put these scaled columns in the inputs. The normalized costs $(2/5,8/41)$ meet the linear bound. Each task pays the weight on its smaller singular direction.

At either task's floor its transformed Gram is diagonal by the entrywise equality criterion. The two distinct positive eigenvalues force both its directions to be coordinate lines. On those two rows the other task pays at least the sum of the Euclidean row lengths. On the complementary rows it pays at least their matrix nuclear norm, the sum of the two scaled sines because the two projected columns are orthogonal. Plane axes attain both bounds. Thus at $E_2=0$ one needs $E_1=162/205$ at optimum, and at $E_1=0$ one needs $E_2=204/205$. Both exceed $F$. A remaining question is how to price the individual plane scales at intermediate budgets when the largest and smallest singular directions alternate between the tasks.

Run `python3.11 -B certify_spectra.py` and compare with `certify_spectra.txt`. The exact interval checks support the indicated proof steps. The small examples are separate checks. The results do not address biased products, clipping, nearest-grid rounding with fixed axes or a total communication budget charging general real transforms.
