# Who sees the random choice in a one-bit shared row?

A single bit must predict two scalar products. With a correlated sign source, a private coin can strictly improve on every deterministic partition at a given distortion budget. Sharing the random choice with the decoder can improve the result again. These distinctions disappear for the [Gaussian row](one-bit-source.md) with the same covariance. The comparison concerns a restricted source model of [Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10).

## One draw, one bit

The common weight is a row $X=(S_1,S_2)$ of unbiased signs with $\mathbb E S_1S_2=c\in[0,1]$. The two private columns $e_1,e_2$ are public constants costing zero bits. The products $Xe_i$ have expected squared errors $D_i$. Fix the law, budget $D_2\le B$, encoder and decoder **before** the draw. Allow arbitrary binary partitions and arbitrary reconstructions. Charge one fixed bit $L$ for the whole row, used in both products.

* A deterministic encoder is a function of $X$.
* With private randomness the encoder may set any probability $\Pr(L=1\mid X)$. The decoder sees only $L$.
* With a public schedule the encoder and decoder also see a common random choice independent of $X$. The budget averages over this choice. A prespecified schedule across draws implements rational proportions as averages. For one draw without a common coin, transmitting a choice between two codes would cost an additional fixed bit.

No sample-dependent scale, selector or residual is free. Both products can be returned by multiplying one decoded row by the known columns. Coordinate clipping to $[-1,1]$ never increases loss here. All optimal centroids lie in that interval. No input has an escape word.

Conditional means minimize both errors. Write $g_i=1-D_i$ for the resulting gains. For a fixed private or deterministic rule put $p=\Pr(L=1)$ and $a_i=\mathbb E[S_i L]$. The decoded values for coordinate $i$ at bit values 1 and 0 are $a_i/p$ and $-a_i/(1-p)$, giving
$$
g_i=\frac{a_i^2}{p(1-p)}.
$$
A constant bit has zero gains. For a public schedule apply the formula conditionally and average the gains.

## The exact budget law

Put $z=1-B$, $t=(1+c)/2$, $u=1-t$, $h=t/(2-t)$, and
$$
R(q)=\frac{(t-uq)^2}{q},\qquad
R^{-1}(z)=\left(\frac{2t}{\sqrt z+\sqrt{z+4tu}}\right)^2.
$$
The table gives the **largest first gain** subject to $g_2\ge z$. Subtract it from one for the least first loss. A request $z>1$ is infeasible.

| Code | $z\le c^2$ | $c^2<z\le h$ | $h<z\le1$ |
|---|---:|---:|---:|
| Deterministic | $1$ | $h$ | $c^2$ |
| Private coin | $1$ | $R^{-1}(z)$ | $R(z)$ |
| Public schedule | $1$ | $1+c^2-z$ | $1+c^2-z$ |

**Private coin.** The atoms $++$ and $--$ have mass $t/2$ each, the other two $u/2$ each. Relabel the bit to get $p\le1/2$. For a nonconstant rule $|a_i|\le p$ and
$$
|a_1|+|a_2|=\max(|a_1+a_2|,|a_1-a_2|)\le t.
$$
Indeed the positive and negative parts of $S_1+S_2$ each have expectation $t$ and those of $S_1-S_2$ each have expectation $u\le t$. Let $q\ge r$ be the gains in decreasing order. If $q>0$, then $q\le p/(1-p)$, so $p\ge q/(1+q)$ and
$$
\sqrt q+\sqrt r\le\frac{t}{\sqrt{p(1-p)}}\le\frac{t(1+q)}{\sqrt q}.
$$
Thus $r\le R(q)$. If $q\le h$, selecting the singleton $++$ attains $(h,h)$ and covers both gains. For $c<1$ and $h\le q\le1$ set $p=q/(1+q)$. Send 1 on $++$ and with probability $(2p-t)/u$ on $+-$, sending 0 elsewhere. This probability runs from zero to one. The two moments are $p,t-p$, so equality holds. Swap the coordinates for the other branch. Since $R$ decreases strictly from $h$ to $c^2$ on this interval, these two arcs give exactly the Pareto pairs. Solving $R(q)=z$ gives the inverse in the table. At $c=1$ just send the common sign.

**Deterministic.** Up to complementation a nonconstant partition selects a singleton or a pair. Singletons give equal gains $h$ or $u/(2-u)$. Opposite pairs give zero. Adjacent pairs send one sign and give $(1,c^2)$ or $(c^2,1)$. This proves the first row.

**Public schedule.** Revealing any remaining private coins can only reduce both losses. The deterministic gains sum to at most $1+c^2$, since $1+c^2-2h=(1-c)^3/(3-c)$. Mixing the two coordinate codes attains the whole upper chord. For $c<1$ its interior lies strictly above the private frontier, since $q+R(q)$ is convex and $2h<1+c^2$.

## A positive correlation and a boundary

Take $c=1/3$ and $B=2/5$. Then $h=1/2$ and $z=3/5$. Deterministic coding must send the second sign, giving $g_1=1/9$. Privately send 1 on $++$ and on one quarter of $-+$. This gives $p=3/8$ and the two decoded rows $(7/9,1)$ and $(-7/15,-3/5)$. The gains are $(49/135,3/5)$. A public choice sending the second sign with probability $11/20$ and the first otherwise gives $(23/45,3/5)$. The three minimum first **losses** are $8/9,86/135,22/45$ respectively.

For a centered Gaussian row of unit variances and correlation $0\le c<1$, keep exactly these two columns. In the [one-bit Gaussian theorem](one-bit-source.md) the two axes are unit vectors with inner product $c$. With $\alpha=2/\pi$, a projected sign explains $\alpha$ times the squared projections. The theorem gives the same optimum for all three randomness conventions. It is $\alpha$ for $z\le\alpha c^2$, infeasible for $z>\alpha$, and otherwise
$$
g_1=\left(c\sqrt z+\sqrt{1-c^2}\sqrt{\alpha-z}\right)^2.
$$
Indeed constrain the second projection to $\sqrt{z/\alpha}$ and point the orthogonal component toward the first axis. At the example budget the Gaussian first gain lies strictly between $1/9$ and $49/135$ by $3<\pi<16/5$. At $B=0$ even the public Gaussian rule is infeasible, while the sign source permits an exact second product. Covariance alone does not fix this operational tradeoff.

## A finite-source extension

Subtract the known mean from a finite row source and write $x_j$ for its $n\ge2$ distinct centered atoms, of masses $w_j>0$. Use $g_i=\operatorname{Var}(X_i)-D_i$. The same moment formula holds. Writing $b_j=\Pr(L=1\mid X=x_j)$ for the centered source, the private rules in moment coordinates fill the zonotope
$$
Z=\left\{\sum_j w_j b_j(1,x_j):0\le b_j\le1\right\},\qquad (p,a_1,a_2)\in Z.
$$
Each gain $a_i^2/p+a_i^2/(1-p)$ is convex by the quadratic perspective and extends continuously by zero at constant messages, since $|a_i|\le\max_j|x_{ji}|\min(p,1-p)$.

**One split suffices.** Any pair attainable with private randomness is weakly dominated by one on an edge or vertex of $Z$. In the relative interior of a face of dimension at least two, take a nonzero tangent direction orthogonal to the first gain's gradient, choosing its sign so the directional derivative of $g_2$ is nonnegative. Convexity keeps both gains at least as large all the way to the face boundary. Repeat in lower dimension. A linear functional exposing an edge sets each $b_j$ to 0 or 1 according to the sign of an affine function of $x_j$, except where that function vanishes. The tied generators span the edge direction, so only one distinct atom ties, since $(1,x_j)$ are pairwise nonparallel. A vertex needs no split.

There are $O(n^2)$ candidate edges. For each potential tie $x_j$, rotate a line through it. The other signs can change only at the $2(n-1)$ oriented events parallel to $x_k-x_j$, with simultaneous events handled together. Each open angular interval gives one pattern. Sorting and maintaining the moment sums across rotations costs $O(n^2\log n)$ arithmetic operations and comparisons. Along each edge $p,a_i$ are affine in the split probability. Intersect $[0,1]$ with $a_2^2\ge z p(1-p)$ for the required second gain $z$, checking constant messages separately. Convexity puts the maximum of $g_1$ at an interval endpoint. This gives a per-budget algorithm using quadratic roots, with no bit-complexity claim. For a public schedule, convexity bounds both gains by the same mixture of vertex gains. The upper convex hull of those gains is achievable, using at most two vertices per budget.

**Why deterministic enumeration differs.** There can be $2^{n-2}$ distinct deterministic Pareto pairs. Take $m=n-2\ge1$, $w_j=2^{-j-4}$, $d_j=1+w_j$ for $1\le j\le m$. Give $(d_j,-d_j)$ mass $w_j$. Write $\delta=\sum_j w_j<1/16$, $\mu=\sum_j w_jd_j<2\delta$. Give the two remaining atoms
$$
A=\frac{(1-\mu,1+\mu)}{1-\delta},\qquad
C=\frac{(-1-\mu,-1+\mu)}{1-\delta}
$$
mass $(1-\delta)/2$ each. The row is centered. Any partition separating these anchors selects, up to complement, $A$ and a subset $J$ of the small atoms. Its moments are
$$
p=(1-\delta)/2+\sum_{j\in J}w_j,\qquad
a_1=1/2+v,\quad a_2=1/2-v,\quad v=\sum_{j\in J}w_jd_j-\mu/2 .
$$
All subset masses are distinct. In increasing order of $p$, every secant slope $\Delta v/\Delta p$ exceeds one. The first differing index determines the signs of both $\Delta p$ and $\Delta(v-p)$ because each weight and each squared weight exceeds the sum of its own finite tail. Along the segment between any two such points $|v|<1/16$, so the logarithmic derivatives of $(1/2\pm v)^2$ in $p$ have opposite signs and magnitudes greater than two. The logarithmic derivative of $p(1-p)$ has magnitude at most $4\delta/(1-\delta^2)<1$. Thus one gain increases strictly and the other decreases strictly. Both exceed $4(7/16)^2=49/64$. A partition keeping the anchors together can select only small atoms up to complement, so both gains are at most $4\delta/(1-\delta)<4/15$. This proves the count. It also shows why scanning only strict affine thresholds can miss a deterministic optimum. For $m=3$ and $J=\{2\}$ the selected small atom lies between the two rejected ones. Its pair is uniquely optimal at its own second-gain threshold. The full list can be exponential. Can a single deterministic budget be solved in polynomial time for rational inputs?

[Exact checks](binary_source.py) cover the worked example, a finite grid of private rules and small instances of the exponential family. Run `python3 -B binary_source.py` in this directory and compare with [the saved output](binary_source.txt). The continuous statements follow from the proofs.
