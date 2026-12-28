# A small row excess identifies the coordinate subspace

Let $S$ be a positive-rank subspace of a finite real Euclidean output space, with projector $P$ and rank $m$. Define

$$
 d(S)=\sum_j(\sqrt{P_{jj}}-P_{jj}),\qquad \ell=\pi/4,\qquad d=\sqrt2-1,\qquad f(x)=\cos x+\sin x-1\quad (0\le x\le\ell).
$$

**Row lemma.** If $d(S)\le d$, some coordinate $m$-space $Q$ has ordinary principal angles $\delta_i\le\ell$ to $S$ with $\sum_i f(\delta_i)\le d(S)$. In particular $\sum_i\delta_i\le f^{-1}(d(S))$. Below the cutoff, $Q$ consists of the coordinates with $P_{jj}>1/2$.

To prove this, write $k$ for the number of high diagonals $P_{jj}>1/2$. On high rows take $x=1-P_{jj}$ and on the rest take $x=P_{jj}$. The summands are, respectively,

$$
 H(x)=\sqrt{1-x}-(1-x),\qquad G(x)=\sqrt{x}-x,\qquad 0\le x\le1/2.
$$

Each function is strictly concave and its endpoint chord is $d x$. The low sum of the $x$ values minus the high sum equals $m-k$. Consequently $d(S)\ge d|m-k|$. At $k=m$, their common sum $\mu$ is at most $1/2$ by the same chord bounds. The high deficits are the diagonal entries of $I_Q-P_QPP_Q|_Q$. The eigenvalues are $\lambda_i=\sin^2\delta_i$, with sum $\mu$. The low masses form the diagonal of $P_{Q^\perp}PP_{Q^\perp}|_{Q^\perp}$, with the same positive eigenvalues and possible additional zeros. The equality of positive spectra follows by using a frame $U$ of $S$ and the two products of $P_{Q^\perp}U$ with its transpose. Every $\lambda_i\le1/2$. A diagonal entry is an orthostochastic average of eigenvalues, so concavity on each block gives $d(S)\ge\sum_i[H(\lambda_i)+G(\lambda_i)]=\sum_i f(\delta_i)$. Convexity of $f^{-1}$ and its zero at zero give the angular sum bound.

At $k=m-1$ equality in $d(S)\ge d$ forces zero high deficit and low mass one. The strict chords require each positive low mass to be $1/2$. All high coordinates lie in $S$, so its remaining line is supported on the two half-mass rows with equal coordinate magnitudes. Adding either to $Q$ gives precisely one angle $\ell$. At $k=m+1$, equality would require high deficit one, supported at values $1/2$. This is impossible under the strict high-row rule. These exhaust the threshold cases.

The row lemma applies directly to a normalized product with arbitrary positive singular values at least one. In a thin singular decomposition $M=U\Lambda V^\top$, write row $j$ of $U$ as $r_j h_j$ with $h_j$ unit when $r_j>0$. Then $r_j^2=P_{jj}$. With $\nu_j=\sum_i \Lambda_{ii}h_{ji}^2\ge1$, the Euclidean length of row $j$ of $M$ is at least $r_j\nu_j$ by the root-mean-square inequality. Also $\sum_j r_j^2\nu_j=\operatorname{tr}\Lambda$. Zero rows contribute zero. Therefore

$$
 \|M\|_{1,e}-\|M\|_*\ge\sum_j(r_j-r_j^2)\nu_j\ge d(S). \tag{1}
$$

For a task with least positive singular value $s_t$, product unbiasedness and integer outputs give $(D_t-N_t)/s_t\ge d(S_t)$ in the actual output coordinates. This yields a direct alternative to the private frame matching step in the [end-arc proof](../all-ranks/unequal-angles.md). For the other task, splitting the row-length sum of its orthonormal image frame between $Q$ and $Q^\perp$ bounds the sum of the two block nuclear norms. After the rank baseline this is the sum of $f$ on all folded angles to $Q$. Perturbing the fixed image by the row lemma and the [angle derivative bound](review.md#perturbing-and-folding-the-angles) gives the same end-arc converse for arbitrary spectra in least-scale units. For flat products the independent plane policies attain the arcs.

## Complementary ordinary angles

The [budget intervals, order criterion and conditional randomized formula](same-order.md#exact-budget-intervals-and-an-all-budget-test) also hold when the two **folded** angles are equal to $p>0$ and the two ordinary angles can be chosen independently from $\{p,\pi/2-p\}$. Keep the same-order singular pairing and the two common reducing planes. The [original single-task excess bound](../../../tc-overnight/shared/theory/same-order.md#a-rank-two-estimate) only uses one rank-two product. Two uses of the ordinary-angle assumption in the subsequent proof can be checked directly.

First, if $d(S_2)\le w=f(p)$, the row lemma moves $S_2$ to a coordinate two-space with angular sum at most $f^{-1}(d(S_2))\le p$. The row blocks of $S_1$ bound the sum of $f$ on the resulting folds from below. The two initial folds both equal $p$. The perturbation bound and concavity give $d(S_1)\ge w+F(d(S_2))$ by putting the whole allowed angular decrease in one fold. Exchanging the tasks gives the second part of the two-unit row frontier when $d(S_1)\le w$. If both costs exceed $w$, assigning one whole plane per side costs no more. This proves (5) of the [same-order note](same-order.md#what-the-coordinate-rows-and-the-leading-lines-cost) throughout. Second, the matched heavy line on one task makes its own ordinary angle $\alpha_H\in\{p,\pi/2-p\}$ to the opposite image. In particular the coordinate-space approximation with angular radius $I(d(S_t))$ still gives $b_{3-t}\ge F(d(S_t))$ below $w$. The heavy-to-heavy angle still folds to $p$, hence $b_1\ge F(b_2)$. Every remaining step of [the order proof](same-order.md#middle-budgets-and-the-criterion) applies. The separate common-coordinate argument in the [acute theorem](acute.md) uses two equal *ordinary* angles in its cross-frame identity.

## Two different folds and larger scales on the smaller fold

In the same two-plane setting let the positive folds be $0<q<P\le\ell$. The larger singular amplitudes on the $q$ plane are $s_1 A,s_2 r$, and the smaller amplitudes on the $P$ plane are $s_1,s_2$, with $A,r\ge1$ and both products in range. Either ordinary angle can be complementary. Put

$$
 v=f(q),\quad W=f(P),\quad L=f(\min(q+P,\ell)),\qquad F_q(y)=f(q-f^{-1}(y)),\quad g_q(y)=v-F_q(y).
$$

**Sufficient test for the first interval.** Suppose

$$
 rv<L,\qquad A g_q(v/r)\ge v+W . \tag{2}
$$

Then every $0\le B\le rv$ has exact first excess $W+A F_q(B/r)$. In particular budgets above $v$ are covered whenever $r>1$. Both conditions in (2) are sufficient. The earlier order criterion for equal folds gives an equivalence in its own class.

Here are the changes to the proof. Use the heavy-line charges $b_t=f(\min(q,\arccos\|u_t\|_\infty))$. From the two distinct folds, whenever $d_2=d(S_2)<L$ the row lemma and angle perturbation bound give

$$
 d_1\ge v+W-H(d_2),\qquad
 H(z)=\begin{cases}g_q(z),&0\le z\le v,\\ v+W-f(P+q-I(z)),&v\le z<L.\end{cases} \tag{3}
$$

For total angular shortening $t\le q$, putting it on the smaller fold saves the most by concavity. For $q\le t\le q+P$, the residual angles have sum at least $q+P-t$. Trimming surplus and using subadditivity of $f$ give a sum of charges at least $f(q+P-t)$. Its argument lies in $[0,P]$. The function $H$ is increasing and convex on each of its two pieces since $I$ is convex and $f$ is increasing concave.

If $d_t<b_t$, then $d_t<v$. The matched heavy line on the other task has ordinary angle folding to $q$ with $S_t$. The coordinate-space coupling gives $b_{3-t}\ge F_q(d_t)$, and (3) in the corresponding order gives $d_{3-t}\ge W+F_q(d_t)$. The plane policy splitting the heavy angle at $I(d_t)$ on task $t$ and spending the whole light angle on the other task dominates this pair. Such policies satisfy $d_t\ge b_t$, so we can assume this on both sides. Also $b_1\ge F_q(b_2)$ by the heavy-to-heavy angle.

At $B\le rv$ the saving below $Av+W$ is at most

$$
 (A-1)g_q(u)+H(B-(r-1)u),\qquad 0\le u=b_2\le B/r .
$$

Its maximum is at $u=B/r$, at zero, or at the single knot $B-(r-1)u=v$, since $B<L$. At $u=B/r$ it equals $A g_q(B/r)$. At zero and $B\le v$ use the log-convex ratio bound from the [ellipse proof](same-order.md#two-scalar-properties-of-the-cost-curve) with angle $q$ and $A g_q(v/r)\ge v$. At zero and $B\ge v$ the global bound $H(B)\le v+W\le A g_q(B/r)$ suffices. At the knot, log-concavity of $F_q(v-z)$ gives $v+(A-1)g_q(u)\le A g_q(B/r)$ by the same endpoint argument. For $r=1$ the range $B\le v$ uses only $H(B)=g_q(B)$, and the knot at $B=v$ also satisfies the bound by $A\ge1$. The plane construction attains the resulting claimed cost.

## A full unequal-fold frontier

Take ordinary angles with cosine and sine $(24,7)/25$ on the heavy plane and $(4,3)/5$ on the light plane. Set $A=14$, $r=3/2$, giving $v=6/25$, $W=2/5$. The angle sum exceeds $\pi/4$ by the tangent addition formula, so $L=\sqrt2-1>9/25=rv$. Also

$$
 g_q(v/r)=\frac{24}{25}\left(1-\frac{\sqrt{409}}{25}\right)-\frac{28}{625} .
$$

Squaring positive sides gives $14g_q(v/r)>16/25=v+W$. Thus (2) supplies the first interval. For the rest use the [saved last-interval dual test](../../../tc-overnight/shared/theory/weighted-dual.md#a-test-for-the-last-interval-with-any-number-of-planes) on the light plane, which has the least task-1 scale. Its proof permits other task-2 scales on either side of that plane's scale. Here the matrix to certify at $z=0,1/3$ is

$$
 \begin{pmatrix} 27/10+(439/25)z&-51/100\\ -51/100&1/10+(9/50)z\end{pmatrix} .
$$

Both diagonal coefficients of $z$ are positive and the determinant at zero is $99/10000>0$. The test therefore holds on the whole interval. Writing $F_P(y)=f(P-I(y))$, the deterministic minimum is

$$
 \begin{cases}
 2/5+14F_q(2B/3),&0\le B\le9/25,\\
 F_P(B-9/25),&9/25\le B\le19/25,\\
 0,&B\ge19/25.
 \end{cases}
$$

For a middle-budget witness take cosine and sine $(99,20)/101$ on the heavy plane for task 2. Then $B=27/101>6/25$ and task 1 pays $2/5+14(204/2525)$. This example has two distinct folds, unequal co-ranked singular scales on both tasks, and a task-2 ratio below two. Its exactness uses the intersection of two explicit sufficient tests. A remaining question is the sharp criterion for a fixed order when the two folds differ. [Exact checks](unequal_check.py) · [Expected output](unequal_check.txt)
