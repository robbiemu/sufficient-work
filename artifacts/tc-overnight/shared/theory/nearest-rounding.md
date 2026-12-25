# Rounding the shared weight can recover the two-vector frontier

For two linearly independent requests of width $k$, every output-optimal pair can be realized by separate Euclidean nearest encoders when the public weight book has at most $k-1$ words. The statement holds for **every** second-error budget. At $k$ words there are counterexamples even with free outer rotations. In dimension two the ratio of the two optima can be arbitrarily large on an interval of positive budgets. The formulas below give the entire frontier of that example.

## What is charged and what is rounded

Let $A$ be an invertible real $k\times k$ matrix, $k\ge2$, and $c_t=A b_t$ for two known input vectors. Use a common orthogonal $L$, private signs $s_t$ and one arbitrary invertible $G$. The exact weight, targets and private inputs are
$$
 X=LAG,\qquad d_t=s_t Lc_t,\qquad y_t=X^{-1}d_t=s_tG^{-1}b_t .
$$
Any invertible $X$ is possible by taking $G=A^{-1}L^\top X$. The shared encoder rounds $X$ to a nearest matrix $U$ in Frobenius norm. Each private encoder rounds $y_t$ to its nearest vector $v_t$ in Euclidean norm. Each public book is finite with distinct words, and the two private books may depend on the returned weight. The same $U$ is used twice. The decoder returns $s_t L^\top Uv_t$. The loss is $D_t=\|d_t-Uv_t\|^2$. We minimize $D_1$ subject to $D_2\le b$, with infeasible value $+\infty$. No mixing is used. The results here hold for any nearest tie rule.

With $M$ weight words and maximum private book lengths $m_t$, charge
$$
 \lceil\log_2 M\rceil+\lceil\log_2 m_1\rceil+\lceil\log_2 m_2\rceil
$$
fixed-field bits, plus each selectable sign bit and $\lceil\log_2 N\rceil$ bits for an $N$-element public axis menu. Publicly fixed axes and signs need no bits. Free $L$ means uncharged real decoder information. There is no finite total rate claim for that variant. $G$ is only needed at the joint encoder. An encoder serving unknown future inputs, a bound on the condition number, and the cost of dense transformations are outside the result.

The **output bound** minimizes the same losses over candidate indices and allowed axes, ignoring the nearest-factor constraints. With invertible words this is also attained by the exact-weight, product-metric model of the [two-vector law](vector-rays.md). With free axes and signs that law computes the bound from lengths and angles. At fixed axes one just scans the decoded triples.

## A sufficient condition and the first possible obstruction

Let $\mathcal S$ be the linear span of all differences of weight words, of dimension $p$. Say the evaluation test passes when there is a $(k-2)$-dimensional subspace $E$ for which
$$
 H\in\mathcal S,\quad H|_E=0\quad\Longrightarrow\quad H=0. \tag{1}
$$

**Theorem.** Suppose $c_1,c_2$ are independent. Under (1), at any allowed axes and signs **every** candidate triple is realizable with strict nearest choices. In particular the output bound is exact at every budget. The test always passes for $p\le k-2$, hence for $M\le k-1$. For $k\ge3$ and $p=k-1$, it fails exactly when all differences have image in one common line.

**Proof.** Fix a candidate. Write $D=[d_1,d_2]$ and choose $Y=[y_1,y_2]$ of rank two in the interiors of the prescribed private cells. Each cell contains a neighborhood of its word. We may also require that (1) holds for $E=\operatorname{im}(Y)^\perp$. Indeed, the test is full column rank of the map
$$
 H\longmapsto H P_Y,\qquad P_Y=I-Y(Y^\top Y)^{-1}Y^\top
$$
on a basis of $\mathcal S$. By (1) one full minor is nonzero somewhere. Clearing denominators gives a nonzero polynomial, whose zero set contains no open ball. Rank-deficient pairs also have empty interior.

Take any $X_0$ with $X_0Y=D$. We may add any $Z=ZP_Y$. The map $Z\mapsto(\langle Z,H_i\rangle_F)_i$ on these additions is onto for a basis $(H_i)$ of $\mathcal S$, since the $H_iP_Y$ are independent. Choose the addition to make $\langle X_0+Z-U,H_i\rangle_F=0$ for all $i$. The squared-distance disadvantage of any other word $W$ is then exactly $\|W-U\|_F^2>0$. An invertible extension mapping $Y$ to $D$ exists by independence. Moving an arbitrarily small distance toward that extension preserves the strict inequalities and can avoid the finitely many determinant zeros. This gives the desired $X$.

Each successive evaluation $H\mapsto H e$ can cut the remaining kernel dimension by at least one until it vanishes. Choose $e$ outside the kernel of a surviving nonzero matrix. Thus $p$ vectors suffice. When $p=k-1$, one first cut of size two would suffice as well. If that is impossible then $\dim\mathcal S e\le1$ for every $e$. A member $H$ of rank at least two would force every $K$ in the span to be a scalar multiple of $H$. Indeed, compare $K$ and $H$ on two vectors with independent $H$-images and their sum. The multipliers agree, and comparison with one of these two vectors gives the same multiplier on every vector with nonzero image. Adding a kernel vector to each of the two shows $K$ vanishes on the kernel. This contradicts $p\ge2$. The nonzero members therefore have rank one and must share an image line, as a vector outside two kernels would otherwise give a cut of size two. Conversely each evaluation costs at most one dimension in this case. ∎

The proof extends to $r$ independent requests by replacing $2$ by $r$ in (1). The [cell calculation](nearest-cells.md) gives an exact alternative for arbitrary books varying along one output line, and another for **all** planar books.

For proportional nonzero requests write $d_2=\rho d_1$. A necessary private test is a nonzero $y$ in the first chosen cell with $\rho y$ in the second. With one weight it is sufficient, by extending $y\mapsto d_1$ to an isomorphism. With multiple weights a strict interior intersection still suffices if (1) holds with a $(k-1)$-dimensional $E$, by the proof with one column. Thus one cannot simply choose the two preimages independently in this case.

## Two previous metric obstructions disappear

* In the [aligned example](vector-rays.md#pointwise-optimum), take $d_1=d_2=e_1$, $U=\operatorname{diag}(1,4)$ and the two private words $(3/4,0),(1,1/5)$. At $X=U$ the second word is closer to the exact input. At $X=\operatorname{diag}(4/3,4)$ both exact inputs equal the first word and both losses are $1/16$. This meets the radial lower bound, since the second decoded length exceeds $5/4$.
* In the [two-column ray example](shared_vector_grams.md#two-planar-checks), use $U=\operatorname{diag}(2,1)$ and
$$
 D=\frac1{\sqrt{10}}\begin{pmatrix}3&1\\-1&3\end{pmatrix},\quad
 Y=\frac3{\sqrt{10}}\begin{pmatrix}1/2&3/10\\0&4/5\end{pmatrix},\quad
 X=\begin{pmatrix}2&-1/3\\-2/3&3/2\end{pmatrix}.
$$
  Now $XY=D$. Both private columns are exactly on their requested rays, and $\|D-UY\|_F^2=1/5$. This is the optimum for the identity target with free right rotation. For distinct unit output directions of dot product $3/5$ and nonnegative lengths $u,v$, the squared nuclear norm of the two decoded columns is $u^2+v^2+8uv/5\le9(u^2+v^2)/5$. The same bound holds for a repeated ray. Maximizing the cross term over orthogonals and minimizing over total squared length gives $2-9/5=1/5$. The original ray model has a free real scale per column. The displayed $Y$ also works with just its two columns as finite private words. Then the column indices cost one bit each.

In both examples $U$ wins strictly even on adding $2U$ as a second shared word, at cost one shared bit. This addition preserves the lower bounds. In the ray example the displayed right rotation can be publicly fixed for that instance.

## A sharp family with $k$ weight words

Here put $q=k-1$, $0<\delta\le1$, and
$$
 a=1+\delta,\qquad t=\delta/(2q),\qquad
 \epsilon=\delta/10,\qquad g=100q/\delta.
$$
Set $A=I$, $U=\operatorname{diag}(I_q,g)$ and use the common book
$$
 \{U\}\ \cup\ \{W_j=U+t e_1 e_j^\top:1\le j\le q\}.
$$
Use private centers $v_1=(\mathbf1_q,0)$, $v_2=(\mathbf1_q,1)$ and targets $c_1=a v_1$, $c_2=Uv_2$. Each private book consists of its center and the $2k$ neighbors obtained by adding
$$
 \pm\epsilon e_k,\qquad \pm\epsilon(e_j+e_k)\quad(1\le j\le q).
$$
These books are the same for every weight index. Fixed axes $L=I$ and fixed positive signs give a total of $\lceil\log_2 k\rceil+2\lceil\log_2(2k+1)\rceil$ bits. The weight differences span exactly $k-1$ dimensions and have image in one line.

**The obstruction.** For both centers to win, even with favorable ties, the two exact inputs must satisfy
$$
 |y_{ik}-(v_i)_k|\le\epsilon/2,\qquad
 |y_{ij}-1|\le3\epsilon/2\quad(j\le q).
$$
These follow by comparing with the two signs of each neighbor. Let $\rho=y_{1k}/y_{2k}$ and $h=y_1-\rho y_2$. Then $|\rho|\le\delta/19$, $h_k=0$ and
$0<h_j\le(1+3\delta/20)(1+\delta/19)$.
For $U$ to win, comparing with $W_j$ requires $X_{1j}\le U_{1j}+t/2$. Thus whenever $\|d_2-Uv_2\|\le t$ we have
$$
 (d_1)_1\le(1+\delta/4)(1+3\delta/20)(1+\delta/19)
              +\tfrac32\delta/19
 \le 1+45\delta/76 < 1+3\delta/5. \tag{2}
$$
Indeed $Xh=d_1-\rho d_2$ and $|(d_2)_1|\le1+t$. In the middle inequality bound every positive power of $\delta$ by $\delta$.

**Public identity axes and fixed signs.** For $0\le b<t^2$ the output bound is $q\delta^2$. The true Euclidean optimum over all $X$ is
$$
 \boxed{
 \begin{cases}
 q\delta^2-2\delta\epsilon+(1+g^2)\epsilon^2,&0\le b<t^2,\\
 q\delta^2-2\delta t+t^2,&b\ge t^2 .
 \end{cases}} \tag{3}
$$
Below $t^2$, task two forces $U,v_2$ by the last coordinate for neighbors and the first coordinate for other weights. Inequality (2) excludes $v_1$. The best remaining task-one words are the positive mixed neighbors. At $X=U$ these are exactly the nearest choices to $a v_1$ and tie in loss. Above or at $t^2$ the lowest candidate first loss is that of $W_1,v_1$ since all neighbors cost at least $g^2\epsilon^2$. Take
$$
 X=\begin{pmatrix}aI_q&-\delta\mathbf1_q\\0&g\end{pmatrix}.
$$
It sends the centers to the targets, and $W_1$ wins strictly. This proves (3).

**Free axes and signs.** Write $R=\|Uv_2\|=\sqrt{g^2+q}$, $S=\|W_jv_2\|=\sqrt{R^2+2t+t^2}$ and $b_*=(S-R)^2$. Then $0<b_*<t^2$. For $0\le b<b_*$ task two still forces $U,v_2$. Indeed the length gap for any neighbor is at least $g\epsilon-2\sqrt q-1>t$, by separating the last coordinate and bounding the other coordinates in norm by $\sqrt q+1$. The output bound is $q\delta^2$ by lengths, attained at identity axes. The actual cost obeys
$$
 D_1\ge q\delta^2+2\delta^2/25 .
$$
For a center use $\|d_1-a v_1\|^2=a(D_1-q\delta^2)$ and (2). For a neighbor the length gap alone is at least $g\epsilon-a\sqrt q\ge8q$. This proves sharpness of the width threshold for free axes too.

## Entire free-axis curve at width two

Take $q=1$. Define
$$
 \eta=\arctan(1/g),\qquad \Delta=\arctan((1+t)/g)-\eta,\qquad
 \phi_r(b)=\arccos\frac{R^2+r^2-b}{2Rr}.
$$
Only evaluate $\phi_r$ on the branches below. The exact ordinary-nearest optimum is
$$
 \boxed{
 \begin{cases}
 a^2+1+2a\cos(2\eta+\phi_R(b)),&0\le b<b_*,\\
 a^2+(1+t)^2-2a(1+t)\cos(\Delta-\phi_S(b)),&b_*\le b<t^2,\\
 (a-1-t)^2,&b\ge t^2 .
 \end{cases}} \tag{4}
$$

Below $b_*$ the angle of $d_2$ is $\pi/2-\eta+\theta$ with $|\theta|\le\phi_R(b)$. The possible angles of $d_1$ are $\theta$ and $\theta-2\eta$, each modulo $\pi$ by sign choice. Now $2\eta+\phi_R(b)\le3/g$, since $2\sin(\phi_R/2)=\sqrt b/R<t/R$ and $\sin x\ge2x/\pi$ on $[0,\pi/2]$. The two representatives near zero give $(d_1)_1\ge a(1-9/(2g^2))>1+3\delta/5$, forbidden by (2) if the first center wins. The negative representatives are both attainable by $X=[d_1,d_2][v_1,v_2]^{-1}$, since $X_{11}=(d_1)_1<0$ makes $U$ strictly nearest. The best is $\pi-2\eta-\phi_R(b)$. Any neighbor costs at least $64$, above the center costs. This gives the first branch.

For $b_*\le b\le t^2$, the two center outputs at $W_1$ have angular separation smaller than the target separation by $\Delta$. The second allowance permits angle $\phi_S(b)\in[0,\Delta]$. The [angular lower bound](vector-rays.md#pointwise-optimum) gives the middle branch, attained by rotating both targets through $-(\Delta-\phi_S(b))$. Again send the centers to these two targets by the displayed inverse construction. Now $X_{11}\ge a\cos\Delta>1+t/2$, so $W_1$ wins strictly. This cost is at most
$$
 (\delta-t)^2+a(1+t)(t/g)^2<\delta^2
$$
since $\Delta\le t/g$. No candidate at $U$ can do as well by lengths. Neighbors on the second task are excluded in this interval, and on the first by their length cost. At and above $t^2$ the radial optimum is attained without rotating. This proves (4). Below $b_*$ the ratio to the output bound tends to infinity as $\delta\downarrow0$, even at the strictly positive budget $b_*/2$. The interval itself shrinks in this limit.

## Reproduction and scope

Run from this directory with Python 3.11 and the standard library.

```sh
set -o pipefail
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B check_nearest.py | diff -u check_nearest.txt -
```

The [exact replay](check_nearest.py) checks both repairs, 61 strict evaluation witnesses, 8,560 candidate triples and 21,824 pairs of private cell corners. The [transcript](check_nearest.txt) also covers five witnesses on (4) for each of four parameter values. At $b_*$ it clears the common square root before checking inequalities. For example, at $\delta=1$ and budget $40004/40000000001$ the true loss is $3600039680010009/400040000010001$ while the output bound is one. The continuous optima and the universal threshold follow from the proofs.

The question for larger books is which differences force the output bound to fail beyond the common-line case. A failed evaluation test alone gives no such conclusion. This is a finite-vector, deterministic result for the [shared quantization question](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). It leaves general rectangular inputs, randomized laws and operational coding of outer transformations open.
