# A sharp direction test from group means, traces and selection counts

This result treats the **centered** update in [LESSER Appendix F.2](https://arxiv.org/html/2610.03702v1#A6.SS2) for one batch containing each entire selection and an exact population mean. Even if two methods choose no common rows, a shared excess of examples from one group can force their update directions to agree. The test below needs no angular search in parameter space. With two groups it requires just quadratic and quartic sign tests.

## Information and timing

Partition the $N$ full gradients into a designated group of size $m$ and its complement, both nonempty. For instance, the group may have the same answer label as a single validation query. Write $\mu_1,\mu_2$ for the full group means, $L=\|\mu_1-\mu_2\|$ and $m_1=m,\ m_2=N-m$. Assume a nonnegative bound

$$
  \sum_{i\in j}\|g_i-\mu_j\|^2\le T_j
$$

in each group. This is a trace, without division by the group size. Two selections $S,F$ each have size $k$. In group $j$ they contain $s_j,t_j$ items with overlap $l_j$. We ask what the summaries alone force, allowing **all** full gradients with these means and trace upper bounds. We do not require adversarial completions to reproduce given individual scores or norms. The ambient parameter dimension is at least two.

The test can run before either selection given guaranteed quotas, means and trace bounds. For unknown quotas, take every allowed pair. For unknown overlaps use the reduction below. Computing the summaries from scratch by measuring all full gradients defeats a claim of fewer full probes. The [empirical diagnostic](../../plans/diagnostics.md) is explanatory. It measures these quantities and the actual quotas afterwards. It never authorizes selection. The [operator norm alternative](signal.md) can be stronger for spread-out variation within one group.

## Exact condition

Let $\pi=m/N$. If $L=0$ or $(s_1/k-\pi)(t_1/k-\pi)\le0$, there is no guarantee of two defined directions with positive cosine. Use zero within-group variations. Otherwise set
$$
 a=L|s_1/k-\pi|,\qquad b=L|t_1/k-\pi|,
$$
$$
 u_j=(s_j-s_j^2/m_j)/k^2,\quad v_j=(t_j-t_j^2/m_j)/k^2,\quad
 w_j=(l_j-s_jt_j/m_j)/k^2 .
$$

**Theorem.** For $0<c<1$, every compatible completion has two defined centered updates of cosine at least $c$ iff

$$
 a>\sum_j \sqrt{T_j u_j},\qquad b>\sum_j \sqrt{T_j v_j},                    \tag{1}
$$
and, for **every real** $z$,
$$
 \sqrt{a^2+2cabz+b^2z^2}\ \ge\
 \sum_j\sqrt{T_j(u_j+2c w_j z+v_j z^2)}.                              \tag{2}
$$

Let $Q,P_1,P_2$ be the respective radicands. They are nonnegative. Equivalently require $D=Q-P_1-P_2\ge0$ and $D^2-4P_1P_2\ge0$ on the real line. With rational squared mean distance, trace bounds and threshold this is an exact rational decision. In particular $ab$ is rational in that case.

**Unknown overlap.** For each $j$ the feasible integers range from $\max(0,s_j+t_j-m_j)$ to $\min(s_j,t_j)$. For $z\ge0$ the largest possible right side uses both maxima. For $z\le0$ it uses both minima. Two checks of (2) on the entire line, one at each extreme list, are therefore necessary and sufficient. This is exact when only counts are known, because overlaps in the two groups can be attained independently.

## Proof by a two-dimensional reduction

Orient the unit vector $e$ along the common signed mean contrast. In group $j$ let $p_j$ be the centered indicator of the first selection divided by $k$, and $q_j$ the corresponding vector for the second. Their squared norms and cross product are $u_j,v_j,w_j$. With $E_j$ the matrix of centered gradient columns, the two centered updates are
$$
 x=a e+\sum E_jp_j,\qquad y=b e+\sum E_jq_j,\qquad
 E_j\mathbf1=0,\quad\|E_j\|_F\le\sqrt{T_j}.
$$
If (1) fails, one vector can be made zero by sending its contrasts antiparallel to $e$ with rank-one maps, shrinking the maps by a common factor if necessary. A zero contrast contributes nothing. Under (1) both vectors have strictly positive projection onto $e$.

If an angle is too large, project all gradient **variations** onto the plane containing $e$ and $x/\|x\|-y/\|y\|$. Complete to a plane if needed. Projection cannot increase either Frobenius norm. For the original two unit directions, their difference is preserved and orthogonal to the projected sum. The projected directions have the same positive norm as one another. Their cosine is the difference of the squared lengths of the projected sum and difference divided by their sum. It cannot increase. Thus it suffices to work on a plane.

Choose two unit normals $n_1,n_2$ in the plane, with inner product $c$. Define the centered ellipse $B$ as the image of the unit disk by $r\mapsto(a n_1^\top r,b n_2^\top r)$. It has nonempty interior. Let $K$ be the set of possible variation pairs
$$
  \sum_j(n_1^\top E_jp_j,n_2^\top E_jq_j).
$$
This is a compact symmetric convex set. The support values of $B,K$ at $(1,z)$ are precisely the two sides of (2). For $K$, the maximizing matrix for each summand is proportional to $n_1p_j^\top+z n_2q_j^\top$ if nonzero, which already annihilates $\mathbf1$. Homogeneity, symmetry, and the vertical direction covered by (1) give that (2) is equivalent to $K\subseteq B$.

If a possible cosine were below $c$, first reduce to a plane and scale the variations continuously from zero to their given values. At some scale strictly below one the cosine is exactly $c$. Rotate the two current unit updates through the same right angle to get the normals. The two orthogonality equations put the image of $-e$ on the boundary of $B$ and simultaneously in a strict contraction of $K$. This contradicts containment.

Conversely suppose (2) fails strictly in some direction. It still fails with $c$ replaced by some $c'$ strictly between zero and $c$, by continuity. Use normals with inner product $c'$. A point of $K$ outside $B$ can be scaled to a point on the boundary of $B$. That point is the image of a negative unit vector. Rotate the entire planar construction to make this vector $-e$, which preserves the two inner products, support values and constraints. Using the scaled variations makes $x$ perpendicular to $n_1$ and $y$ perpendicular to $n_2$. Their directions exist by (1), and their cosine is either $c'$ or $-c'$, both below $c$. This proves necessity as well as sufficiency. ∎

## Two simplifications

* With one pooled trace bound $T$ on both centered matrices, use $u=\sum u_j,\ v=\sum v_j,\ w=\sum w_j$. Under $a^2>Tu,\ b^2>Tv$, the worst cosine is
$$
 \frac{\sqrt{(a^2-Tu)(b^2-Tv)}}{ab-Tw}.
$$
Indeed the support value on the right of (2) becomes a single square root. The resulting quadratic is nonnegative iff the displayed ratio is at least $c$. The denominator is positive by Cauchy–Schwarz, and $ab-Tw\ge ab-T\sqrt{uv}\ge\sqrt{(a^2-Tu)(b^2-Tv)}$. Compactness gives the minimum. Pooling weakens the information.
* If group 1 is the head selection itself, then $s_1=m=k$, both $u_j=0$, and the only unknown count is the overlap. At full overlap the selections agree. Otherwise with the full selection favoring group 1, (2) simplifies to a ball test
$$
 \left(\sum_j\sqrt{T_jv_j}\right)^2\le (1-c^2)b^2.
$$
This is a sharp way to turn a recall lower bound into a direction assurance **given** the group summaries. It uses the largest applicable left-to-right ratio over the allowed overlaps. Recall alone does not suffice.

## Costs and boundaries

The group mean difference and traces can be accumulated from two gradient sums and the sum of individual squared norms in each group. With $p$ parameters this takes $O(Np)$ work and $O(p)$ state on explicit gradients. The identity $T_j=\sum\|g_i\|^2-m_j\|\mu_j\|^2$ gives the actual trace. The size and verification cost of analytical upper bounds should be charged instead if used. Once supplied, a fixed pair of quotas needs boundedly many degree-four real polynomial sign operations. Unknown quotas add at most $(k+1)^2$ pairs. Integer sizes affect bit cost.

For example, take $N=8,m=4,k=2$, two disjoint selections entirely from group 1, $L=2$ and $T_1=4/9$. Then $a=b=1$, $u_1=v_1=1/4$ and $w_1=-1/4$. The worst cosine is $4/5$ with no restriction needed on group 2's trace. It is attained by a rank-one centered deviation along a direction perpendicular to $e$, adding $+1/3$ to one update and $-1/3$ to the other. Increasing that trace limit to $1/2$ drops the sharp value to $7/9$. The quotas are part of the information. If each selection instead splits evenly between both groups, constant gradients within each group make both centered updates zero.

[Exact decision code](trace_alignment.py) and [small examples](check_trace.py) distinguish strict nonvanishing from inclusive cosine tests. Numerical traces formed by a floating kernel require their own error control for a certificate about exact derivatives.
