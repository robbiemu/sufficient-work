# What a flat selector must certify on a Walsh transcript

Consider the [unseeded grid](unseeded.md) with common outer Walsh, arbitrary inner sign Hadamards of order $t=2^r$ and $d=t^2$. Give a deterministic algorithm just $t$ and scalar sign access. For the all-ones input the [HS bound](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) is raw peak at most $\lambda t$, where $\lambda=\sqrt{2\ln(4d)}$. Exact flatness asks for absolute response $t$ on every row.

Run the algorithm on the ordinary sign Walsh table $W_d[x,j]=(-1)^{x\cdot j}$. Let $s$ be its returned mask and $dL$ its probe count, including setup. This is the [large-excess endpoint](coarse.md#two-endpoints) where the observed labels can be consistent with a single Walsh orbit.

**Necessary condition.** Suppose the algorithm works on every promised grid. For $t\ge16$, there exist a sign vector $u$ of length $t$ and a set $P$ of at most $8tL$ entries of $W_t$ such that
$$
 \frac1t\sum_y (W_tu)_y^4\le 8t^2,\qquad
 \frac1t\sum_y \left(\max_B(Bu)_y-\min_B(Bu)_y\right)\le 16\lambda.       \tag{1}
$$
Here $B$ ranges over **all** order-$t$ sign Hadamards agreeing with $W_t$ on $P$. The completions attaining the extrema may depend on $y$. With an exact-flat algorithm the second bound improves to zero. In both cases $u$ and $P$ are a restriction of the actual mask and a projection of the actual probes. At least a quarter of the random choices below work.

The scale in (1) matters. Parseval gives mean square $t$, so the fourth-moment bound implies $|(W_tu)_y|\ge\sqrt{t/2}$ on at least $1/32$ of the rows. Indeed these rows carry at least half the second moment and one can use Cauchy–Schwarz there. Hence the mean absolute response has order $\sqrt t$. For every completion the mean absolute change from $W_tu$ is at most $16\lambda=O(\sqrt{\log t})$.

## Every hidden split constrains the ranges

Use any invertible linear map $T$ on $2r$ bits. Write physical column $j=T(b,v)$ and physical row $x=T^{-\mathsf T}(a,y)$, with each coordinate in $\mathbb F_2^r$. This preserves the dot product, giving the decomposition
$$
 W_d[x,j]=(-1)^{a\cdot b} W_t[y,v].
$$
For block $b$, put $u_b(v)=s_{T(b,v)}$ and $X_b(y)=(W_tu_b)_y$. Project every probe in this block to the inner address $(y,v)$, discarding $a$ and repetitions, to form $P_b$. Thus $\sum_b |P_b|\le dL$.

Independently in every block replace $W_t$ by any sign Hadamard $B_b$ agreeing with it on $P_b$. These choices preserve all answers. By induction on the adaptive probes they preserve the entire run, including $s$. The new response at $(a,y)$ is
$$
 \sum_b (-1)^{a\cdot b}(B_bu_b)_y.
$$
Let $R_b(y)$ be the range length of $(B_bu_b)_y$ over the allowed completions. For fixed $y$ the maximum and minimum at $a=0$ can be attained by choosing each block separately. Both scores must lie in $[-\lambda t,\lambda t]$. Consequently
$$
 \sum_b R_b(y)\le 2\lambda t                                      \tag{2}
$$
for every $T$ and $y$.

For exact flatness fix $b,y$ and change only that block. If the inner response changes by $\delta\ne0$, every outer score at this $y$ changes by $(-1)^{a\cdot b}\delta$. Its old and new values are both in $\{-t,t\}$, so its old value must be $-(-1)^{a\cdot b}\delta/2$ with $|\delta|=2t$. Inverting Walsh over $a$ gives $|X_b(y)|=t$. Equality in a sum of $t$ signs means $u_b$ is a signed Walsh row. Thus **every** other $u_b$ forces $R_b(y)=0$ for every $y$.

## A spread input in a lightly probed block

Take $T$ uniform over the invertible maps and $b$ uniform independently. The column set $C=T(\{b\}\times\mathbb F_2^r)$ is a uniform affine $r$-flat. With uniform independent $y$,
$$
 \mathbb E_{T,b,y} X_b(y)^4 \le (3+\lambda^2/t)t^2.                 \tag{3}
$$
This is the [coset fourth moment](../kh-sprint-2026-12-19/h1/majority.md#dense-input-a-fourth-moment-construction-at-radius-od-log-d) with $t$ columns per coset. Here are the details. Averaging over $y$ retains ordered quadruples of columns in $C$ with binary sum zero, weighted by the product of their four signs. Repeated points contribute $3t^2-2t$. For distinct points, the first three are affinely independent and determine the fourth. Each such quadruple lies in $C$ with probability
$$
 p=\frac{t(t-1)(t-2)}{d(d-1)(d-2)}\le(t/d)^3.
$$
Across all $d$ columns the signed sum over distinct zero-sum quadruples is
$$
 d^{-1}\sum_x(W_ds)_x^4-(3d^2-2d)
 \le \lambda^2 d^2
$$
by the HS peak on the Walsh run and $\sum_x(W_ds)_x^2=d^2$. Multiplication by $p$ gives at most $\lambda^2 t$, proving (3).

For $t\ge16$ we have $\lambda^2\le t$. The expectations over $T,b$ of $|P_b|$, the mean range, and the mean fourth moment are bounded by $tL$, $2\lambda$ and $4t^2$ respectively, using (2) and (3). By Markov's inequality the three bounds in the claim fail with probabilities at most $1/8$, $1/8$ and $1/2$, respectively. The size bound holds automatically when $L=0$. A signed Walsh row has mean fourth moment $t^3>8t^2$, so the exact-flat conclusion applies on every successful choice.

## A cheap way to falsify a proposed algorithm

For one specified split $T$, call a block free at $y$ if $P_b$ contains no address in row $y$. Let $F_y$ be these blocks. In each free block one can independently negate that entire inner row. Maximizing the absolute response over these choices gives the necessary HS test
$$
 \left|\sum_{b\notin F_y}(-1)^{a\cdot b}X_b(y)\right|
       +\sum_{b\in F_y}|X_b(y)| \le \lambda t
 \qquad\text{for every }a,y.                                     \tag{4}
$$
Any failure gives an actual counterexample by aligning the free contributions with the retained sum. For fixed $T$ the test costs $\widetilde O(d+dL)$, with no new probes. Project the recorded addresses, transform $u_b$ in each block, then for each $y$ transform the list of retained entries in $b$ with zeros on the free blocks.

At $t=16$ take $T=I$, $q(w)=(-1)^{w_1w_2+w_3w_4}$ and $u_b(v)=q(b)q(v)$. Since $W_{16}q=4q$, the initial peak is exactly $16$. Take $y=(1,0,0,0)$. If the six blocks with $q(b)=-1$ are all free there, negate that row in those six blocks. The score at $a=0$ becomes $16\cdot4=64$, above $16\sqrt{2\ln 1024}$. Thus even this exact Walsh mask can fail under a change preserving the transcript.

One query per $(b,y)$ for a **known** split makes $F_y$ empty and (4) automatic on any successful Walsh run. This check then says nothing about other changes to the inner tables.

## A limit on testing whole columns and rows

At the large-excess endpoint one might read some rows to interpolate column labels and [test selected labels](unseeded.md#forcing-a-rectangle-in-every-block) on additional rows. Here is a transcript on which this shape of test cannot justify any mask, even if the selected columns are read in full. The proof uses the [coset switches](../kh-sprint-2026-12-19/h1/majority.md#dense-input-a-fourth-moment-construction-at-radius-od-log-d) and keeps a common outer Walsh stage.

Suppose all probes on the Walsh run lie in rows $I$, columns $J$, or an additional set of cells $P_0$. For some power of two $g$ assume
$$
 \max(t,64\lambda^2)\le g\le d,\qquad
 |I|\le \frac{d}{64g},\qquad |J|\le\frac{g}{128},\qquad |P_0|\le\frac{d}{128}.        \tag{5}
$$
Then the algorithm fails HS on some promised input. The covering sets may depend on the whole adaptive run. In particular $\operatorname{polylog}(t)$ rows and $t\operatorname{polylog}(t)$ columns cannot suffice at large $t$. Take the least power of two at least $\max(t,64\lambda^2,128|J|)$. Its product with $|I|+1$ is $o(d)$.

Assume the returned $s$ passes on $W_d$. Take a uniform linear subspace $V$ of size $g$ in the row cube and an independent uniform target row $x$. For each of the $g$ column cosets $C$ of $V^\perp$, set
$$
 X_C=\sum_{j\in C} s_j(-1)^{x\cdot j},\qquad S=\sum_C |X_C|.
$$
For a uniform one of these cosets, of size $n=d/g$, the calculation of (3) gives
$$
 \mathbb E X_C^2=n,\qquad
 \mathbb E X_C^4\le 3n^2+(n/d)^3\lambda^2 d^2=n^2(3+\lambda^2/g).
$$
Indeed the uniform $x$ retains exactly the zero-sum quadruples, and for $n<3$ the distinct-point term vanishes. By Hölder, $(\mathbb E X_C^2)^3\le(\mathbb E|X_C|)^2\mathbb E X_C^4$. Hence
$$
 \mathbb E S\ge\frac{\sqrt{gd}}{\sqrt{3+\lambda^2/g}},
 \qquad \mathbb E S^2\le g\,\mathbb E\sum_C X_C^2=gd.
$$
Discard choices with $(x+V)\cap I\ne\varnothing$. The probability is at most $|I|g/d$, so the loss in $\mathbb E S$ is at most $\sqrt{gd}\sqrt{|I|g/d}$ by Cauchy–Schwarz.

Block every coset meeting $J$ and every coset with a cell of $P_0$ in $(x+V)\times C$. The number $N$ of blocked cosets satisfies $\mathbb E N\le |J|+|P_0|g/d$ since each fixed row lies in $x+V$ with probability $g/d$. Their expected total absolute contribution is at most
$$
 \mathbb E\sqrt{N\sum_C X_C^2}
 \le\sqrt{gd}\sqrt{|J|/g+|P_0|/d}.
$$
This bound needs no independence from $X_C$. Under (5) the two losses together cost at most $\sqrt{gd}/4$, and the initial expectation exceeds $\sqrt{gd}/2$. Some surviving choice therefore has
$$
 \sum_{C\ \mathrm{unblocked}} |X_C|>\sqrt{gd}/4>\lambda\sqrt d.
$$
Negate a selection of the unblocked rectangles $(x+V)\times C$ so that at $x$ the free contributions align with the sum of the blocked ones, taking either sign if that sum vanishes. This preserves all probes and violates HS.

**Why the changed table is a grid.** Choose any $r$-dimensional row subspace $D\le V$, possible since $\dim V=\log_2 g\ge r$. Take dual coordinates as above with $D$ the $a$-directions. The map from physical rows to $y$ has kernel $D$. Thus $x+V$ is the full preimage of $y_0+U$ for some $U$ of dimension $\log_2 g-r$. Its annihilator direction $V^\perp$ consists of columns $(0,v)$ with $v\in U^\perp$, so every $C$ is contained in one block $b$ and there has inner form $v_0+U^\perp$. The outer factor $(-1)^{a\cdot b}$ is unchanged. Within the block we negate the Walsh signs on $(y_0+U)\times(v_0+U^\perp)$ for the chosen cosets. Each rectangle has rank one before negation because all cross differences pair to zero. Two rows on the same side of $y_0+U$ keep all products. For rows on opposite sides their difference lies outside $U$, so the product character sums to zero on each negated coset. This proves inner orthogonality for any selection. Whole-row or whole-column normalizations are unnecessary. If the probes include both anchor lines then these stay fixed as well.

For instance, $t=2^{20}$ and $g=128t$ allow $128$ full rows, $t$ full columns and $d/128$ additional probes in (5). The resulting inner rectangles have height $128$, width $t/128$ and area $t$. Their physical height is $128t$.

This excludes a concentration of probes. A more dispersed near-linear schedule can escape (5). The small-range condition (1) still applies, with no procedure here to find a good split or certify the extrema efficiently. Can a near-linear list of entries force such small ranges for a spread sign input against arbitrary Hadamard completions?
