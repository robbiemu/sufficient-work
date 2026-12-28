# Pricing alternating singular scales on principal planes

The example at the end of [the non-flat spectra note](nonflat-spectra.md) has an exact deterministic frontier. Spend the smaller folded angle first on task 2, then the larger. Each uses its own two singular values. The same rule works under explicit inequalities for two unequal folds. With a common fold and oppositely ordered singular values, it extends to any number of planes and admits a sorting algorithm. Randomization conditional on the axes gives the chords between the successive whole-plane policies.

These results address the intermediate-budget question in that note and the repeated-angle example in its [independent review](../../reviews/spectra/review.md). They are partial results for the [finite-rate criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).

## Assumptions and formula

Take two nonzero products $C_t=AB_t$ with $A$ of size $m\times k$, $B_t$ of size $k\times n_t$ and $\|C_t\|_{\rm op}\le1$. Choose common orthogonal left axes $L$, private orthogonal right axes $R_t$ and common $G\in GL(k)$ before rounding. The entries of $LAG$ and $G^{-1}B_tR_t^\top$ lie in $[-1,1]$. Round adjacently with the specified means to $\{-1,0,1\}$, using one shared weight decode $U$ and private input decodes $V_t$. Impose
$$
 \mathbb E[UV_t]=T_t=LC_tR_t^\top,\qquad
 D_t=\mathbb E\|UV_t-T_t\|_F^2 .
$$
Any coupling meeting these assumptions is allowed. The scalar codes cost $2k(m+n_1+n_2)$ bits. The real transforms and their application are free.

Suppose the two left Grams reduce the same mutually orthogonal planes. On plane $i$ they are $a_i^2 u_i u_i^\top$ and $b_i^2 v_i v_i^\top$ with unit vectors $u_i,v_i$, positive scales $a_i,b_i$, and ordinary line angle $\alpha_i\in(0,\pi/2)$. Write
$$
 \ell=\pi/4,\qquad p_i=\min(\alpha_i,\pi/2-\alpha_i),\qquad
 f(x)=\cos x+\sin x-1 \quad (0\le x\le \ell),
$$
$$
 d=f(\ell)=\sqrt2-1,\qquad w_i=f(p_i),\qquad
 I(y)=f^{-1}(y)=\ell-\arccos((1+y)/\sqrt2).
$$
The Grams commute on the remaining space. Either task may have zero directions there. We use $h\ge1$ planes and number them so that
$$
 a_1\ge\cdots\ge a_h>0,\qquad 0<b_1\le\cdots\le b_h.
$$

**Case A, equal folds.** All $p_i=p$. Complementary ordinary angles may be mixed. Any positive singular values on the remainder are at least $a_1$ for task 1 and $b_h$ for task 2.

**Case B, two different folds.** Take $h=2$, $p_1=q<p_2=p$, with both Grams zero on the remainder. Put $c_i=\cos\alpha_i$, $s_i=\sin\alpha_i$, and $g_i=|c_i-s_i|$. Assume
$$
 b_2 c_2\ge b_1 c_1,\qquad b_2 s_2\ge b_1 s_1,\qquad
 \frac{b_2 g_2}{a_2}\ge\frac{b_1 g_1}{a_1}. \tag{1}
$$

Use **unscaled** excesses $e_t=D_t-N_t$, with $N_t=\|C_t\|_*-\|C_t\|_F^2$. Set $B=b-N_2$ for the constraint $D_2\le b$, and $W_j=\sum_{i\le j} b_iw_i$, $W_0=0$. In both cases $B<0$ is infeasible. At $B\ge W_h$ the minimum is $N_1$. In between, for $W_{j-1}\le B\le W_j$, the minimum is
$$
 \boxed{
 N_1+\sum_{i>j}a_iw_i+
 a_j f\left(p_j-I\left(\frac{B-W_{j-1}}{b_j}\right)\right).
 } \tag{2}
$$
The expressions agree at common endpoints.

For random axes require all hypotheses conditional on the chosen axes and use the unconditional loss budget. Replace each segment of (2) by its chord. One mode bit and two supplied sets of transforms suffice at each budget. Indeed $f$ is increasing concave and $I$ increasing convex, so each segment is concave. The successive chord slopes $-a_j/b_j$ are nondecreasing. The chords followed by the constant minimum form a convex lower bound, preserved under conditional mixing by Jensen's inequality. Mixing the corresponding endpoints attains each chord.

### Attainment and the unrestricted plane family

For any shares $x_i\in[0,p_i]$, place common axes on a shortest arc between the two line pairs modulo $\pi/2$, at distances $p_i-x_i$ and $x_i$ from the respective pairs. Take common eigenvectors on the remainder. Private right rotations isolate each positive singular direction in one column. Then
$$
 e_1=\sum_i a_i f(p_i-x_i),\qquad e_2=\sum_i b_i f(x_i) \tag{3}
$$
are attainable. Indeed, place the union of the active axes first, extend through $\operatorname{im}A$ and then its orthogonal complement. Lift the first $\operatorname{rank} A$ axes through $LA$ and complete by a sufficiently large common finite multiple of a kernel basis to form $G$. This gives a deterministic partial identity for the weight. The active input rows equal the target rows, in range by the operator norm bound, and scaling the kernel puts both sets of remaining rows in range. Adjacent input rounding attains entrywise second moments equal to the absolute means. See [the gauge construction](nuclear-axes.md) and [its review](../../reviews/axes/review.md).

Taking the first $j-1$ shares full, $x_j=I((B-W_{j-1})/b_j)$ and the rest zero attains (2). More generally, without either case assumption, an optimum **within (3)** always has at most one split. With $y_i=b_i f(x_i)$ the objective is a sum of concave functions on a box. It suffices to spend $\min(B,W_h)$, and varying any two interior entries at constant sum has a no-worse endpoint. The converses below compare with arbitrary rotations, including rotations outside the principal planes.

## Two bounds from a coordinate subspace

Let $M=T_t$ have thin singular decomposition $M=F\Sigma J^\top$, where $\Sigma$ is positive diagonal. We work in the transformed coordinates throughout. Integrality gives $\mathbb E Z^2\ge|\mathbb E Z|$ for each entry of the output. Product unbiasedness therefore implies
$$
 e_t\ge \|M\|_{1,e}-\operatorname{tr}\Sigma,\qquad
 \|M\|_{1,e}=\sum_{ij}|M_{ij}|.
$$

**Splitting the rows.** For any coordinate subspace $Q$ put $K=F^\top P_Q F$ and $h_0(\lambda)=\sqrt\lambda+\sqrt{1-\lambda}-1$. Then
$$
 e_t\ge \|P_QM\|_*+\|(I-P_Q)M\|_*-\operatorname{tr}\Sigma
 \ge\operatorname{tr}(\Sigma h_0(K)). \tag{4}
$$
The two row sets partition the entries. Their nuclear norms are $\|\sqrt K\Sigma\|_*$ and $\|\sqrt{I-K}\Sigma\|_*$, each at least the corresponding trace. The eigenvalues of $h_0(K)$ are $f$ of the folded angles to $Q$, with zeros padded. By rearrangement this trace is bounded below by pairing the largest eigenvalue of $h_0(K)$ with the smallest scale and continuing in that order. This follows by writing the squared orthogonal change of basis as a doubly stochastic matrix and using the rearrangement inequality.

**Choosing the rows and paying for the angles.** Write $r=\operatorname{rank}M$, $S=\operatorname{im}M$, and let $\lambda_1\le\cdots\le\lambda_r$ be its positive singular values. We show that for each $0<z\le\ell$ there are a coordinate subspace $Q$ and numbers $z\ge t_1\ge\cdots\ge t_r\ge0$ such that
$$
 e_t\ge\sum_{i=1}^r \lambda_i f(t_i),\qquad
 J_z(S,T)-J_z(Q,T)\le\sum_{i=1}^r t_i \quad\text{for every subspace }T. \tag{5}
$$
Here $J_z$ sums $\min(z,\phi)$ over folded principal angles $\phi$. We use only the two angular facts from [the principal-angle note](principal-angles.md) and [its review](../../reviews/principal/review.md). Deleting one dimension changes $J_z$ by at most $z$, and moving between equal-dimensional subspaces changes it by at most the sum of the ordinary principal angles of the move.

For corresponding columns $x,y$ of $M,FJ^\top$ set $H=\langle x,y\rangle$. The $H$ values are the diagonal of $J\Sigma J^\top$ and sum to $\operatorname{tr}\Sigma$. Keep columns with $\|x\|_1<\sqrt2 H$. Since $\|y\|_2\le1$, every kept column has $\|x\|_1<\sqrt2\|x\|_2$. Its largest absolute entry $a$ exceeds the remaining absolute sum $u$ by $\|x\|_2^2\le a\|x\|_1$. The matching entry of $y$ has magnitude $v>1/\sqrt2$. Otherwise
$$
 H/\|x\|_1\le (av+u\sqrt{1-v^2})/(a+u)
 \le (v+\sqrt{1-v^2})/2\le 1/\sqrt2.
$$
The polar matrix has row norms at most one, so all these pivot rows are distinct.

Put $\tau=\arctan(u/a)$ on each kept column. Its contribution satisfies $\|x\|_1\ge(1+f(\tau))\|x\|_2\ge(1+f(\tau))H$. An unkept column pays at least $(1+d)H$. For a kept column the saving against this latter baseline is at most $H(d-f(\tau))$. By the same diagonal rearrangement as in (4), the sum of the savings is at most the dot product of the decreasing savings coefficients with the decreasing singular values padded with zeros. Thus the excess is at least $\sum_i\lambda_i f(\tau_i)$ with the kept angles padded to $r$ by $\ell$ and sorted decreasingly. To see the padding is valid, scale each kept pivot to one and order its rows first. The resulting pivot block is strictly column diagonally dominant, so the kept columns are independent and their number $k'$ is at most $r$.

Discard kept columns with $\tau\ge z$ and take $Q$ to be the span of the remaining pivot axes. Let $t_i=\min(z,\tau_i)$, giving the first part of (5). For the second part, delete from $S$ down to the span of the remaining columns. This costs at most $z$ per deletion. Write the scaled remaining columns as $\binom{D}{E}$ with pivot block $D$ and $Z=ED^{-1}$. If $A_j$ is the absolute off-diagonal sum of column $j$ of $D$, then
$$
 \|Z_{:,j}\|_1\le \tan\tau_j-A_j+A_j\max_i\|Z_{:,i}\|_1
$$
where here $\tau_j$ is the angle of that column. A maximizing column first gives the maximum below one, then each norm is at most $\tan\tau_j$. Replace graph vectors $e_j+Z_{:,j}$ by $e_j$ one at a time. All other vectors are perpendicular to $e_j$, so after projecting off their span the moving line turns through at most $\arctan\|Z_{:,j}\|_2\le\tau_j$. This pays the remaining sum in (5), including the empty case.

## Proof of Case A

Apply (5) to task 2 with $z=p$, $T=\operatorname{im}T_1$, and write $Z=\min(hp,\sum_i t_i)$. The other task has $J_p(Q,T)\ge hp-Z$. In the list of angles between $T$ and $Q$, truncate every fold to $p$. By (4), their $f$-cost is charged at least at the increasing singular values of task 1, largest angles first.

For any total $u\le hp$ let $v(u)$ have $\lfloor u/p\rfloor$ entries equal to $p$, then the residual if positive, then zeros. With increasing positive coefficients, a decreasing list in $[0,p]$ of sum at least $u$ costs at least the weighted $f$-cost of $v(u)$. One can first shorten to sum $u$, then transfer mass from the last positive entry to the first unsaturated entry. The marginal cost at the receiving entry is no larger, by concavity and the order of the coefficients.

Thus task 2 pays at least the cost of $v(Z)$ at weights $b_1,\ldots,b_h$. Task 1 pays at least that of $v(hp-Z)$ at $a_h,\ldots,a_1$. The remainder hypothesis ensures these are the respective cheapest $h$ scales, including ties. The two lists, in opposite orders, sum to $p$ at every index. Increasing $Z$ up to the budget gives (2).

In fact this proof gives a lower bound even when the spectra do not follow the required order or the planes do not reduce the Grams. For $h$ equal positive folds, use the cheapest $h$ positive scales of each product and pair the two lists in opposite orders. The reducing-plane, ordering and remainder hypotheses ensure that the resulting pairs can be attained together in (3).

## Proof of Case B

A useful consequence of the pivot argument is the following. If a task of least positive scale $\lambda$ has $e<\lambda d$, the choice $z=\ell$ in (5) gives a coordinate space $Q$ of full task rank. Indeed an omitted slot alone costs $\lambda d$. The sum of the ordinary angles $\theta_j$ from the task image to $Q$ is at most
$$
 \sum_j\tau_j\le I(e/\lambda). \tag{6}
$$
For the first inequality, the graph argument also bounds the sum of ordinary angles directly. They are $\arctan\sigma_j(Z)$, and concavity of $x\mapsto\arctan\sqrt x$ applied to the diagonal of $Z^\top Z$ bounds their sum by $\sum_j\arctan\|Z_{:,j}\|_2$. The second inequality follows by superadditivity of $I$ on nonnegative sums in its domain, since $I$ is convex and $I(0)=0$.

### First interval

For $e_2\le b_1w_1$ use (6) on task 2 and put $\delta=I(e_2/b_1)\le q$. Write $q'_1\le q'_2$ for the folds between $Q$ and the task 1 image. By [angular transport](deterministic-planes.md), checked in [the plane review](../../reviews/planes/review.md),
$$
 \sum_i (p_i-q'_i)_+\le\sum_i|p_i-q'_i|\le\delta .
$$
By (4) and $a_1\ge a_2$ we have $e_1\ge\sum_i a_i f(q'_i)$. For $0\le x\le q$,
$$
 f(p_i)-f(p_i-x)\le f(q)-f(q-x).
$$
The right side is increasing convex in $x$ and zero at zero. Combining both shortenings by superadditivity gives
$$
 \sum_i a_i w_i-e_1\le a_1\big[f(q)-f(q-\delta)\big],
$$
proving the first interval without (1).

### Second interval

It suffices to consider $e_1\le a_2w_2$. Condition (1) and $q<p$ imply $p<\ell$, so (6) applies to task 1. Put $S=\operatorname{im}T_1$ and $\delta=I(e_1/a_2)\le p$. With signs chosen in the transformed planes write the task 1 directions as $u_i$ and the task 2 directions as $v_i=c_i u_i+s_i l_i$, with orthonormal $l_i\in S^\perp$.

An orthogonal rotation taking $S$ to $Q$ through its ordinary principal angles $\theta_j$ has block form relative to $S\oplus S^\perp$
$$
 W=\begin{pmatrix} I-P&-X^\top\\ X&I-R\end{pmatrix},
 \quad
 P=\sum_j(1-\cos\theta_j)k_jk_j^\top,\quad
 R=\sum_j(1-\cos\theta_j)n_jn_j^\top,\quad
 X=\sum_j\sin\theta_j\, n_jk_j^\top .
$$
Here $k_j$ are orthonormal in $S$, $n_j$ orthonormal in $S^\perp$, and only positive angles need appear. Put $A_0=\sum_i a_i u_i u_i^\top$ on $S$. Two useful bounds are
$$
 \operatorname{tr}P=\operatorname{tr}R\le 1-\cos\delta,\qquad
 \|XA_0\|_*\le a_2\sin\delta. \tag{7}
$$
Indeed (4) on task 1 gives $e_1\ge\sum_j\langle k_j,A_0 k_j\rangle f(\theta_j)$, as all $\theta_j\le\delta\le\ell$. Since $(1-\cos x)/f(x)$ is increasing for $0<x\le\ell$, we have
$$
 a_2\operatorname{tr}P\le\operatorname{tr}(A_0P)
 \le e_1(1-\cos\delta)/f(\delta)=a_2(1-\cos\delta).
$$
The ratio is $\tan(x/2)/(1-\tan(x/2))$, and at $\delta=0$ the result is immediate. Rotating the two row projections back by $W^\top$ in the first inequality of (4) gives
$$
 e_1\ge\|(I-P)A_0\|_*+\|XA_0\|_*-\operatorname{tr} A_0
 \ge\|XA_0\|_*-\operatorname{tr}(A_0P).
$$
This proves (7) using $f(\delta)+1-\cos\delta=\sin\delta$.

For task 2, test the two row nuclear norms in (4) against the frames $Wu_i$ in $Q$ and $Wl_i$ in $Q^\perp$, paired with the right singular vectors of $T_2$. These are operator-norm-one dual tests, so
$$
 e_2\ge\sum_i b_i\big[\langle v_i,Wu_i+Wl_i\rangle-1\big].
$$
Expanding gives
$$
 \sum_i b_i w_i-e_2\le
 \sum_i b_i\left[c_i\langle u_i,Pu_i\rangle+
 s_i\langle l_i,Rl_i\rangle+(c_i-s_i)\langle l_i,Xu_i\rangle\right].
$$
The first two sums are bounded by $b_2(c_2+s_2)(1-\cos\delta)$ by (1) and (7). The third is the pairing of $XA_0$ with $\sum_i b_i(c_i-s_i)l_i u_i^\top/a_i$, whose operator norm is $b_2g_2/a_2$ by (1). Hence
$$
 \sum_i b_iw_i-e_2
 \le b_2[(c_2+s_2)(1-\cos\delta)+g_2\sin\delta]
 = b_2[f(p)-f(p-\delta)].
$$
It follows that $e_2\ge b_1w_1+b_2 f(p-I(e_1/a_2))$. Inverting on $[W_1,W_2]$ gives precisely (2).

## Examples and limits

**The two scales from the non-flat note.** Let $\alpha_1=q$ have cosine and sine $(40,9)/41$, and $\alpha_2=p$ have $(4,3)/5$. Use $a=(4,2)/5$ and $b=(2,4)/5$. The three comparisons in (1) reduce to
$$
 16/25\ge80/205,\qquad 12/25\ge18/205,\qquad 2/5\ge31/82 .
$$
Both floors are $2/5$. In the earlier note's normalized units, write $B'=B/(2/5)$ and $E'_1=e_1/(2/5)$. The answer starts at $162/205$, passes through $(B',E'_1)=(8/41,2/5)$, and reaches zero at $B'=204/205$. Between those points the two branches are
$$
 E'_1=
 \begin{cases}
  2/5+2 f(q-I(B')) & 0\le B'\le8/41,\\
  f(p-I((B'-8/41)/2)) & 8/41\le B'\le204/205 .
 \end{cases}
$$
For example, put the first plane fully on task 2 and use $x=\arctan(13/84)$ on the second. Then $f(x)=12/85$ and $f(p-x)=6/17$. Thus $B'=1664/3485$ has optimum $E'_1=6/17$.

**A repeated fold at the endpoint of the angular range.** For $p=\ell$, $a=(1,1/2)$ and $b=(1/2,1)$, both floors are $1/4$. At excess budget $d/2$ each task pays $d/2$. The first task's minimum excess runs from $3d/2$ to $d/2$ to zero at the excess budgets $0,d/2,3d/2$. Formula (2) gives both intervening arcs. This covers the example posed in [the spectral review](../../reviews/spectra/review.md).

**Order can fail beyond (1).** Keep $a=(4,2)/5$, $b=(2,4)/5$ and now take $q,p$ with cosine and sine $(4,3)/5,(21,20)/29$. Here $b_2g_2/a_2=2/29<1/10=b_1g_1/a_1$. Put $\Delta_t(x)=f(t)-f(t-x)$. Starting from both shares full on task 2, shorten the first by $x=2\arctan(1/400)$. This saves $b_1\Delta_q(x)$ at cost $a_1 f(x)$ on task 1. For $y=2\arctan(1/180)$,
$$
 2\Delta_p(y)=884/939629<814/800005=\Delta_q(x),\qquad
 f(y)=358/32401>2f(x)=1596/160001 .
$$
Thus to meet this budget by shortening the second share alone requires more than $y$ and costs strictly more. The example defeats a fixed order based solely on opposite scales. Both policies are in (3).

The open question is whether the best **order and split** in (3) suffice for arbitrary reducing plane scales and unequal folds. The results above assume product unbiasedness, in-range adjacent ternary rounding and free transforms. They give no general answer for clipping, other codebooks, biased products, or a communication budget charging real axes.

Run `python3.11 -B check_weighted_planes.py` beside this note and compare to [the transcript](check_weighted_planes.txt). The replay checks exact examples and the hypotheses of the two-interval calculation. The general statements use the arguments above.
