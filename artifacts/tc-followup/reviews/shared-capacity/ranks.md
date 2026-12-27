# A rank bound for the averaged price

This is a separate extension for fresh challenge. Keep the [averaged contract](../../axes/averaged.md#contract) and the ranks and $\gamma$ of [the width test](../../axes/averaged-width.md#a-check-on-the-original-factors). The following sufficient width depends on the original factors through their ranks and $\gamma$, with no required growth in the ambient dimensions at fixed ranks and fixed positive $\gamma$.

Write $s=q_1+q_2$, $q=\max_i q_i$ and set
$$
 R=\min\left(m,\ q+\left\lfloor(\sqrt q+\sqrt{rs})^2\right\rfloor\right),
 \quad M'=\sqrt{Rq},\quad H'=\left\lfloor(3+M')/2\right\rfloor,
 \quad Q'=\left\lceil(2+M')/\gamma\right\rceil ,
$$
$$
 U_i=\min\left(H'mn_i,\ \left\lfloor q_i(1+\sqrt R)^2\right\rfloor\right).
$$
The [bounded integer price](../../axes/averaged-prices.md#construction-and-price) is attainable at every feasible budget if
$$
 \boxed{\quad k\ge a+b+2r+2Q'(U_1+U_2).\quad}                     \tag{3}
$$
At most $\min\{mn+2,4(rs+2)\}$ modes suffice. Pay $2k(m+n)$ scalar bits and the rounded-up logarithm in base two of the number of installed modes. All-zero products need just one mode.

## The heavier task confines the lighter one

Fix positive weights and a maximizing dual pair $P_i$ in [(30)](../../axes/averaged-prices.md#why-the-finite-cut-loses-nothing), reflected as in [(W5)](../../axes/averaged-width.md#why-a-budget-optimizer-needs-only-exposed-coordinates) to have image in $I=\operatorname{im}C$ and row space in $J_i=\operatorname{row}C_i$. At every active atom put
$$
 E_i=\|LP_iR_i^\top-Z_i\|_F=\|P_i-W_i\|_F .
$$
Such an atom minimizes $\sum w_i E_i^2$ over all integer arrays and axes. At fixed $L$ each private task can place its dual in $q_i$ columns and round there. Hence every active atom satisfies $E_i\le\sqrt{m q_i}/2$. For a zero-rank task $P_i=Z_i=0$.

Let $h$ index the larger weight, breaking ties arbitrarily, and $l$ the other index. A common left basis puts both duals into $r$ rows and the private bases still give $q_i$ columns. Comparing with this candidate and dividing by $w_h$ gives
$$
 E_h^2\le rs/4 .
$$
There exists an active mixture with the target means. By the triangle inequality $\|P_h-C_h\|_F\le\sqrt{rs}/2$. Consequently **every** active atom satisfies
$$
 \|Z_h\|_F\le \|C_h\|_F+\sqrt{rs}\le \sqrt q+\sqrt{rs} .
$$
The number of nonzero rows of $Z_h$ is at most the floor of the square of this bound.

Now freeze this atom's $Z_h,R_h$. Rotate only the rows where $Z_h$ vanishes. This preserves $E_h$ exactly, since the rotation fixes $Z_h$. On those rows put the restricted lighter dual into at most $q_l$ rows by that same rotation. The untouched rows plus these rows total at most $R$. Use a private right basis for the lighter dual giving at most $q_l$ columns and round there. This is a candidate for the unrestricted weighted minimum, even if $Z_h$ would no longer be nearest in the new axes. Thus $E_l\le\sqrt{R q_l}/2$. The same bound with $q_h$ holds for $E_h$ by the two earlier estimates, since the uncapped row count in $R$ is at least $rs$.

## Width and every budget

Apply the active mixture again. We have $\|P_i-C_i\|_F\le\sqrt{R q_i}/2$ and $\|P_i\|_{\rm op}\le1+M'/2$. Active entries are nearest integers, hence bounded by $H'$. Also
$$
 \|Z_i\|_{1,e}\le \|Z_i\|_F^2
 \le\big(\|C_i\|_F+\sqrt{R q_i}\big)^2
 \le q_i(1+\sqrt R)^2 .
$$
Thus $U_i$ bounds the required signed units. At a nonzero entry $(u,v)$ of $Z_i$ both
$$
  \|\Pi_I L^\top e_u\|,\qquad \|\Pi_{J_i}R_i^\top e_v\|
$$
are at least $1/(2+M')$ because the pre-rounded entry has magnitude at least $1/2$. Restrict the atoms by these two tests, $H'$ and the two unit counts. The [signed-unit construction](../../axes/averaged-width.md#realizing-one-mode) works with $Q'$ using the intersection defining $\gamma$. It takes precisely the capacity allowance in (3), with any surplus padded.

The restrictions are closed and common to all weights. At the target means the compact restricted hull still attains every positive weighted minimum. If any unrestricted loss pair lay outside the restricted loss set plus the nonnegative quadrant, strict separation would give nonnegative minimizing weights and compactness would allow perturbation to positive weights. Thus the optimal restricted values agree even on a boundary priced only by a limiting weight. The second floor is feasible in the unrestricted hull by using its singular axes. Budgets below it remain impossible.

## A smaller search and a smaller table

The tests above use only the two target subspaces for each product. Reflect on $I^\perp$ with a common sign and on both $J_i^\perp$ with a second common sign. All four choices preserve the tests and integer costs. Their equal mixture replaces both mean contributions $W_i$ by $\Pi_I W_i\Pi_{J_i}$. The prescribed means are fixed. One may therefore search using these projected contributions and lift any selected term to four modes.

The two projected means have $rs$ coordinates. In an attaining finite mixture, if more than $rs+2$ terms have positive mass, there is a nonzero perturbation preserving normalization, both projected means and the second moment of task two. Choose the sign giving no increase in the second moment $\mathbb E\|W_1\|_F^2$ of task one and move to the first zero mass. Repeat. This gives the $4(rs+2)$ bound. The same reduction directly on the original unprojected means gives $mn+2$.

In each projected term at most $U_1+U_2$ left axes and $U_i$ private axes are occupied. Rotate their components orthogonal to the target spaces into fixed complements of dimensions $\min(m-r,U_1+U_2)$ and $\min(n_i-q_i,U_i)$. This preserves orthonormality, all projected contributions, support tests and costs. Ambient axes can be completed afterwards. Thus the number of search coordinates is bounded in terms of ranks. Reading the inputs, testing subspaces, constructing the gauges and applying the transforms still depend on the ambient dimensions.

## A check at one endpoint

Let $m,n_1,n_2\ge36$. Take $A=[e_1\ e_2]$ padded with zero columns, and right factors, padded with zero rows, having first columns $(1,0)^\top,(3/5,4/5)^\top$ and all other columns zero. Then $a=b=r=2$, $q_1=q_2=1$, $\gamma=1$, $R=10$, $H'=3$, $Q'=6$, $U_1=U_2=17$. The sufficient width is $416$ with at most $24$ modes. Neither threshold is claimed necessary.

At zero second budget put $v=(3e_1+4e_2)/5$. Every realization of the second restored product is $v e_1^\top$, so the integer norm-one matrix places $v$ on a common output axis. Splitting the first integer matrix into this row and the rest shows
$$
 \|W_1\|_F^2\ge\|v^\top W_1\|_2+\|(I_m-vv^\top)W_1\|_F
$$
since the two squared norms are integers. Taking expectations gives $D_1\ge3/5+4/5-1=2/5$. At width two choose the common axes $v,(4e_1-3e_2)/5$ on the plane, use the inverse plane transform as inner gauge and round only the first private column. This attains $2/5$ with one mode. The rank bound supplies an entire-budget guarantee, while a particular endpoint can require far less width.
