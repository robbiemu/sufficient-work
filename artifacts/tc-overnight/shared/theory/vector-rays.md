# Two vector requests with a shared factor and free output axes

When each task has one vector, the common-frame obstruction has a closed form at every width. This note gives an all-budget law at **fixed** books, a sharp design result for separate books, and a rigidity result when the two books must agree. Unlike the [finite-bit circle model](charged-circles.md), the common output axes are free instance-dependent side information here.

## Model and reduction

Use [the exact shared-factor model](shared_vector_grams.md) with an invertible $k\times k$ weight $A$, $k\ge2$, input vectors $b_1,b_2$ and nonzero outputs $c_t=A b_t$ of lengths $a_t$. A public finite list of $M$ invertible decoded weights permits a common $U$. Choose a left orthogonal $L$ and two private signs. The change $G=A^{-1}L^\top U$ places the weight at an exact codeword. Each transformed input $U^{-1}L c_t$ times its private sign is encoded using the $U^\top U$ metric. This is nearest output reconstruction. For each $U$ the private choices are independent and may come from different fixed lists.

The two private fields and one weight field require $\lceil\log_2 m_1\rceil+\lceil\log_2 m_2\rceil+\lceil\log_2 M\rceil$ bits for maximum list lengths $m_1,m_2$. Count two sign bits too if not supplied with the axes. The real $L$ is free. For fixed vectors the radii below are already determined by the indices. When one free amplitude per direction is specified, that amplitude also reaches the decoder as uncharged real side information. This model counts indices and describes precisely where that count stops.

For nonzero $x,y$ let $\angle(x,y)=\arccos(|x^\top y|/(\|x\|\|y\|))$ be the angle between their unoriented lines. Let $\alpha=\angle(c_1,c_2)$. For a given $U$ and private pair with nonzero decodes $z_t=Uv_t$, set
$$
 r_t=\|z_t\|,\quad\beta=\angle(z_1,z_2),\quad
 \delta=|\alpha-\beta|\in[0,\pi/2].
$$

The errors of the two best signs at angles $x_t=\angle(Lc_t,z_t)$ are
$$
 J_t(x_t)=a_t^2+r_t^2-2a_t r_t\cos x_t.
$$
A right-sign flip on the target and undoing it on the decode are equivalent. If a ray has free output amplitude with cap $R_t$, replace $J_t$ by the minimum of this expression over $0\le r_t\le R_t$. The minimizing choice is $\min(R_t,a_t\cos x_t)$. This includes the unrestricted limit $J_t(x)=a_t^2\sin^2 x$. The cap is on **output** length, so use the appropriately rescaled amplitude on a nonunit $Uv_t$.

## Pointwise optimum

**Theorem 1.** A fixed pair is infeasible for $B<J_2(0)$. For any larger or equal budget let $x$ be the largest angle in $[0,\delta]$ with $J_2(x)\le B$. The least first loss is
$$
 J_1(\delta-x).
$$
For finite menus take the minimum over all feasible triples $U,v_1,v_2$ and certify infeasibility when none qualify. If a decoded vector is zero, its loss is $a_t^2$ and one can align the other task exactly in angle. A zero target, if permitted, contributes the squared decoded length and imposes no orientation constraint. Treat these constant cases before taking angles.

**Proof.** The triangle inequality for angles of lines gives $x_1+x_2\ge|\alpha-\beta|$. It follows by choosing representatives through the intermediate line and applying the spherical triangle inequality. Each cost is nondecreasing. Equality in the sum is attainable at **every** split. In a plane use decoded lines at angles $0,\beta$ and write $s=\operatorname{sign}(\alpha-\beta)$. Place the two target lines at $-s(\delta-x),\beta+sx$. Their separation is $\alpha$, and the individual angles are $\delta-x,x$. If both decoded lines coincide, choose any second axis for this construction. A common orthogonal carries the two unit targets to these lines by matching their Gram matrix after sign choices and extending an isometry of their span. Collinear and perpendicular cases are included. At these axes the nearest product-metric encoders can only decrease the proposed losses. Conversely every pair chosen by those encoders occurs among the candidates. Hence the optimized value over the menu is exact even if some particular proposed words are replaced. ∎

Here the fixed-pair minimum means the best realization using those candidate decodes, prior to any replacement by the actual nearest encoder. The construction gives a nearest-encoder witness for the **global** optimum. It would be erroneous to require a particular nonwinning pair to be nearest at those axes.

For $R_t\in(0,a_t)$ the minimum angular cost rises from $(a_t-R_t)^2$ along the fixed-radius branch until $B=a_t^2-R_t^2$, then follows the free-amplitude branch. Invert with $\arccos((a_t^2+R_t^2-B)/(2a_t R_t))$ on the first branch and $\arcsin(\sqrt B/a_t)$ on the second, saturating at $\pi/2$. For a fixed positive radius use the cosine formula over its own range. These are exact-real expressions, and squared comparisons after separating signs avoid angular rounding for algebraic inputs.

**One pair can work for every budget.** When the two angular cost functions are common to all triples, minimize $\delta$ once. This holds for one fixed positive output radius per task or a common per-task amplitude cap. The nearer angular separation gives a pointwise smaller or equal frontier. The same candidate pair of *directions* witnesses every value before nearest replacement. A fixed tie rule can change the actual returned words with the budget. The rotations and allowed amplitudes can also change.

In these common-cost cases randomizing the codes or axes cannot improve the error frontier in expectation, with the same side-information allowances conditional on the realization. For a realization put $y=\sin^2 x_2$. Then $\sin^2 x_1\ge F(y)$. This is sharp under the **upper bound** $y$ on the second squared sine. At exact equality with the second budget it can be strict. For example, when $\alpha=\beta=0$ the angles are equal and $F$ vanishes everywhere. The bound is
$$
 F(y)=\left(\max\{0,\sin\delta\sqrt{1-y}-\cos\delta\sqrt y\}\right)^2.
$$
Before it reaches zero this is affine in $y$ minus $\sin(2\delta)\sqrt{y(1-y)}$. It is decreasing and convex there, with a convex continuation at zero. In the $y$ variable each positive fixed-radius loss is convex increasing. The capped version is convex increasing too, since the curved branch meets the linear branch $a_t^2 y$ with equal value and slope. Thus Jensen first bounds the expected second squared sine from above by inverting its loss bound, and then bounds expected first loss from below by the deterministic answer. If a cap is zero, the affected task is constant. Discrete differing radii need not have a common convex frontier. For arbitrary finite triples the convex hull of their loss curves gives the time-sharing frontier when a randomized choice of axes is permitted and conveyed.

**Example.** Take $U=A=I_2$, $c_1=e_1$, $c_2=(3,4)/5$ and both private books equal to $\{e_1\}$. Use the split $\cos x=12/13,\sin x=5/13$. The other angle has cosine $56/65$ and sine $33/65$. With fixed unit radii the optimum is $18/65$ at budget $2/13$. Free scales instead give $1089/4225$ at budget $25/169$. Without the common rotation the second fixed-radius loss is $4/5$, infeasible at the first budget.

**Metric boundary.** Fix $U=\operatorname{diag}(1,4)$, take unit targets and let both input lists be $\{(3/4,0),(1,1/5)\}$. The first decoded length is $3/4$. The second is $\sqrt{41}/5>5/4$. At aligned equal targets the first word uniquely minimizes angular and radial loss, giving $1/16$. At the only attaining line and sign the exact transformed input $(1,0)$ is strictly closer in ordinary factor distance to the second word. This gives a strict gap even with favorable Euclidean ties by compactness of the closed nearest relations. This argument fixes the exact-$U$ gauge.

## Minimax angular design

For unit targets, every $\alpha\in[0,\pi/2]$ can occur. Keep each task's angular cost fixed across all the competing designs. The worst-case curve is obtained by replacing $\delta$ by the covering radius of the finite set of decoded separation angles on that interval. Thus one design minimizes the worst-case curve at every budget. Use $J_1$ strictly increasing to identify sharp angular designs from the worst-case first error, for example at the tight second endpoint $J_2(0)$ with $J_2$ also strictly increasing.

**Separate books.** With one weight and two lists of sizes $m,n$, there are at most $mn$ separation angles. Covering an interval of length $\pi/2$ needs radius at least $\pi/(4mn)$. Equality is attainable. Set $\Delta=\pi/(2mn)$ and use lines at angles $-in\Delta$ for $0\le i<m$ and $(j+1/2)\Delta$ for $0\le j<n$. Their separations are all the midpoints of the $mn$ equal subintervals. For a fixed invertible $U$ use its inverse to place the output code directions. With $M$ common modes and conditional books one can cover $Mmn$ midpoints by replacing $\Delta$ with $\pi/(2Mmn)$ and adding $s mn\Delta$ to the second list in mode $s$. All these assertions assume the designer can prescribe the directions.

**Identical private direction books.** Take a single fixed invertible weight and the same $m\ge2$ output lines for both tasks. Let $v=m(m-1)+1$. The covering radius is at least
$$
 \boxed{\pi/(2v).}
$$
Equality holds iff the lines are coplanar and, up to a common rotation in that plane, have angle indices in a cyclic perfect difference set of size $m$ modulo $v$, measured in steps of $\pi/v$. Here “perfect” means that each nonzero residue occurs exactly once among the ordered differences. This condition is checkable directly by counting.

**Proof.** The angle zero is forced. There are at most $p=m(m-1)/2$ further centers. At radius $\rho$, the zero center covers length $\rho$ and each other center at most $2\rho$. Thus $(2p+1)\rho\ge\pi/2$. Equality forces all positive distances to be distinct and exactly $j\pi/v$ for $1\le j\le p$, since no interval length can be lost to overlap or overflow.

Let two lines at the unique shortest distance $\pi/v$ be $X,Y$. Distances from any third line $Z$ to $X,Y$ are distinct multiples of $\pi/v$ differing by at most $\pi/v$. Hence equality holds in the reverse triangle inequality. All three distances are strictly below $\pi/2$. Choose signs along the path from $Z$ through the nearer of $X,Y$ to the farther one. Equality on the sphere forces the three representatives onto the same great circle. More explicitly, the two unit tangent directions at the middle vertex must have inner product $-1$ by expanding the endpoint dot product using the cosine addition formula. Therefore all lines lie in $\operatorname{span}(X,Y)$. On this projective circle, distances to $X$ force integer multiples of $\pi/v$ up to a common angle. The unsigned distances $1,\ldots,p$ appearing exactly once are equivalent to the ordered differences giving all nonzero residues. The converse follows by using these angle indices as the lines. ∎

For $m=4$, indices $0,1,3,9$ modulo 13 give unsigned distances $1,\ldots,6$ and worst mismatch $\pi/26$. More generally the classical [Singer existence theorem, summarized after Observation 6](https://arxiv.org/pdf/2510.19804#page=2), supplies such sets for $m=q+1$ whenever $q$ is a prime power. The difference-set existence result is imported. The geometric equality test above is a separate argument. There is no existence assertion here for every other size.

## Cost and scope

After forming the decoded vectors, at most $Mmn$ dot products in dimension $k$ give the separation list. Brute setup with dense matrices costs $O(Mk^2(m+n)+Mkmn)$ arithmetic. Sorting the list supports nearest-angle lookup for common costs and the covering-radius calculation. A general varying-radius budget query can scan the triples. To check the equal-book construction, count the $m(m-1)$ differences, with $v-1$ counters. No general method of constructing the difference sets is required for verification. Dense transforms, the cost of computing the original products, and arbitrary real metadata preclude a speed or finite-total-rate claim. See [exact examples](check_rays.py) and the separate [five-bit model](charged-circles.md).
