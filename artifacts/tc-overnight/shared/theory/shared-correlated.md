# Two products with a reused random weight matrix

This note treats a finite-rate version of [Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10). It gives the whole expected squared-error tradeoff for prescribed scalar or vector rounding laws, a sharp count of how many shared rows can be needed to witness a conflict, and an overload example. A [second note](nuclear-axes.md) treats free outer axes in a distinct product-unbiased model. All claims here concern the stated encoders. No distributional or asymptotic rate-distortion claim is intended.

## Model and accounting

A stored matrix $A$ of shape $m\times k$ multiplies two known input blocks $B_t$ of shape $k\times n_t$. Allow a specified invertible common inner transform $G$ and, if specified, a common orthogonal left transform $L$ and orthogonal right transforms $R_t$. Quantize $LAG$ and $G^{-1}B_tR_t^\top$. The reference $T_t=LAB_tR_t^\top$ is always evaluated before clipping or reduction modulo a coarse grid. Undoing orthogonal maps preserves squared Frobenius error.

A decoded weight row $U_i$ has a prescribed law $p_i$ on finite row words. A decoded input block $V_t$ has a prescribed law $q_t$ on finite matrix words. These laws can depend on the transformed data. Every coupling of all those marginals is allowed. The same realization $U$ is used for both products. Define

$$
 c_{it}(u,v)=\|uv-(T_t)_{i,:}\|_2^2,\qquad
 D_t=\sum_i \mathbb E c_{it}(U_i,V_t).
$$

The objective is the minimum $D_1$ with $D_2\le b$. The fixed lengths are the sums of $\lceil\log_2 N\rceil$ over row and input-block decoder alphabets of size $N$, counting the weights once. Alphabet sizes count all available indices even when a particular source uses few of them. The decoder knows the codebooks and transforms. A menu of $H$ predeclared modes can use a further $\lceil\log_2 H\rceil$ bits. Any required scale or transform outside that menu must be charged or explicitly supplied. All examples here use the identity transforms and no data-dependent decoder side information.

The encoder knows the pair of inputs and the weights. Its randomization is uncharged. A constructed joint law can be sampled with the weights first by conditioning on their realized value. The decoder gets indices, without the sampling law or a random seed. Exact real probabilities mean ideal randomization. Rational tables can be sampled with a variable number of fair bits. Independent encoders for unknown future inputs, fixed random-bit limits, and a bound on every realized loss would change this model.

## The common coupling determines the exact budget curve

Write $a,b'$ for the sizes of the positive supports of $q_1,q_2$. Let $\Pi$ be their coupling polytope, of dimension $d=(a-1)(b'-1)$. Its coordinates $\gamma_z$ are indexed by $z=(v,w)$. For each row introduce a transport table $P_i(u,z)$ with marginals $p_i$ and the same $\gamma\in\Pi$. Then the **entire attainable loss set** consists of

$$
 \left(\sum_{i,u,z}P_i(u,z)c_{i1}(u,v),\quad
       \sum_{i,u,z}P_i(u,z)c_{i2}(u,w)\right).
$$

Necessity follows by projection. Conversely draw $z$ from $\gamma$ and draw each row conditionally from $P_i(\cdot,z)/\gamma_z$ whenever $\gamma_z>0$. Conditional independence gives every required table. There are $ab'\sum_i |\operatorname{supp}p_i|$ table entries. The reduction avoids a product of all the row alphabet sizes.

Let $\beta_t$ be the sum over rows of the minimum transport costs from $p_i$ to $q_t$ with costs $c_{it}$. This is the separate minimum for task $t$, since all rows can be drawn conditionally on $V_t$, and the unused input can be drawn independently. Thus $b<\beta_2$ is exactly the infeasible case.

For $b\ge\beta_2$ a matching lower certificate is the maximum

$$
 \sum_i\langle p_i,f_i\rangle+\sum_t\langle q_t,g_t\rangle-\lambda b
$$

over $\lambda\ge0$ and potentials satisfying, for each $(v,w)$,

$$
 g_1(v)+g_2(w)\le
 \sum_i \min_u\{c_{i1}(u,v)+\lambda c_{i2}(u,w)-f_i(u)\}.
$$

Summing this inequality under any admissible law proves the bound. Equality at the optimum follows from finite linear programming duality applied to the law with its marginal constraints and one budget inequality. Minimization over a row tuple separates into the displayed row minima. All optima are attained because the primal feasible set is a nonempty polytope. For a menu of modes chosen deterministically, take the smallest feasible value across modes. Randomized choice of mode, with the laws imposed conditionally in each mode, instead gives the convex hull of the mode loss sets.

The shared rows matter because their **joint** law is free. If the whole matrix law of $U$ were fixed, optimal task couplings to that matrix could always be glued conditionally on $U$, reaching both separate minima for that fixed matrix law. These minima may exceed the row-wise bounds. A tradeoff in the present model can arise even though every individual row law is fixed.

## Binary weight rows and two levels of preference

Suppose the row word index is a bit $X_i$ with $\Pr(X_i=1)=p$ for this row. Suppose

$$
 c_{it}(1,v)-c_{it}(0,v)=h_{it}-w_{it}\mathbf1_{E_{it}}(v),\qquad w_{it}\ge0 .
$$

This includes arbitrary two-word input laws. Write $r_t=q_t(E_{it})$, $m_t=\min(p,r_t)$ and $H_i=\gamma(E_{i1}\times E_{i2})$. The row's separate minimum in task $t$ is $\mathbb E c_{it}(0,V_t)+h_{it}p-w_{it}m_t$. Its excess is $w_{it}x_{it}$ where $x_{it}=m_t-\Pr(X_i=1,V_t\in E_{it})$.

For fixed $\gamma$ the exact efficient choices are covered by

$$
 x_{i1},x_{i2}\ge0,\qquad x_{i1}+x_{i2}=\ell_i(\gamma)
       =[m_1+m_2-p-H_i]_+ .
$$

Indeed the two overlaps sum to at most $p+H_i$. To maximize both together, fill $p$ probability mass in the four event cells in order $11,10,01,00$, splitting a cell when needed. This maximizes the first overlap and attains total overlap $\min(2p,p+H_i,r_1+r_2)$. Reversing the middle cells maximizes the second and preserves the total. Mixing the two orders gives every split. Any pair of larger shortfalls can be reduced coordinatewise to a split. When a weight is zero, place the full shortfall on that side.

Thus for each $\gamma$, start with all shortfalls on task 1. Transfer amounts up to $\ell_i$ to task 2 in descending order of $w_{i1}/w_{i2}$ until its excess budget $b-\beta_2$ runs out. Handle zero weights as above. This fractional knapsack rule follows by exchanging budget from a smaller saving per unit to a larger one. The conditional sampling construction attains the result.

For two binary input indices $\gamma$ is a scalar $q=\Pr(V_1=1,V_2=1)$ in its Fréchet interval $[\max(0,r+s-1),\min(r,s)]$ where $r,s$ are the input bit probabilities. Every $\ell_i$ is the positive part of an affine function of $q$. Take the two interval endpoints and all hinge knots, and at each take the at most $m+1$ knapsack vertices. **The lower convex hull of these $O(m^2)$ points gives the full frontier.** To see sufficiency, minimizing $D_1+\lambda D_2$ adds $\sum_i\min(w_{i1},\lambda w_{i2})\ell_i$ to the separate weighted minima. Between knots this is affine in $q$, so an endpoint is optimal. Every nonnegative supporting direction is covered, including the separate endpoints. The loss set is convex, and mixing two adjacent vertices gives any required point on its lower boundary. Beyond the last useful budget the task-1 minimum persists.

## A sharp obstruction size for general input alphabets

For each row define $K_i\subseteq\Pi$ to consist of the couplings for which some table $P_i$ attains both single-row separate minima. This is a compact convex projection and is nonempty by gluing the two optimal pairs conditionally on $U_i$. All separate minima can be reached at once exactly when $\bigcap_i K_i$ is nonempty. Any failure is witnessed by **at most $d+1$ rows**. Indeed, take a minimal failing subfamily and a point for each member that lies in all the others. With more than $d+1$ members the points have an affine dependence. Separating its positive and negative coefficients and normalizing gives two disjoint convex combinations with the same value. For each member one combination omits its exceptional point, putting that value in every member, a contradiction.

The size bound is sharp, even with unclipped unit-grid adjacent coefficient marginals and prescribed input-vector laws. Let $a,b'\ge2$, $\alpha=1/a$, $\eta=1/b'$ and $d=(a-1)(b'-1)$. Use two uniform input state indices. Label the $d$ interior rows by $(x,y)$ with $1\le x<a,\ 1\le y<b'$. Add one last row. Set $m=k=d+1$, $n_1=n_2=1$. For $0<\varepsilon\le\alpha\eta/(4d)$ use

| row | preferred task-1 states | preferred task-2 states | weight bit probability $p_i$ |
|---|---|---|---|
| $(x,y)$ | $\{x\}$ | $\{y\}$ | $\alpha\eta+\varepsilon$ |
| last | $\{a\}$ | $\{1,\ldots,b'-1\}$ | $\alpha(1-\eta)-(d-1/2)\varepsilon$ |

Take $A_{i,:}=p_i e_i^\top$ and $U_i=X_i e_i^\top$. The input code vector at a state has entry zero on rows preferring that state and one elsewhere. Set $B_t$ equal to its mean. Thus the decoder needs one bit per row for its fixed pair of words and $\lceil\log_2 a\rceil+\lceil\log_2 b'\rceil$ input bits. Every scalar marginal rounds between adjacent levels with the correct mean. A uniform input **vector** law is part of the specification.

Put $C_{it}=(AB_t)_i$. Choosing the weight bit on an undesired state adds $w_{it}=1-2C_{it}>0$ to the constant $C_{it}^2$. Each preferred probability is at least $p_i$, and $0<p_i<1/2$. Hence $\beta_t=\sum_i C_{it}^2$ and the row shortfall is $[p_i-H_i]_+$. The interior rows require $\gamma_{xy}\ge\alpha\eta+\varepsilon$. The last requires $\gamma_{ab'}\le\alpha\eta+(d-1/2)\varepsilon$. But fixed margins give

$$
 \gamma_{ab'}=\alpha\eta+\sum_{x<a,y<b'}(\gamma_{xy}-\alpha\eta).
$$

Thus the sum of all shortfalls is at least $\varepsilon/2$. In detail, before taking positive parts the interior deficits sum to $d\varepsilon-\sum(\gamma_{xy}-\alpha\eta)$, and the last deficit is $\gamma_{ab'}-\alpha\eta-(d-1/2)\varepsilon$.

Any one row can bear exactly the full deficit. Increase every interior entry from $\alpha\eta$ by $\varepsilon$ to place it on the last row. To place it on a chosen interior row, reduce that row's increment by $\varepsilon/2$. Complete the remaining entries by the prescribed margins. Each border entry outside the corner decreases by at most $d\varepsilon$, preserving nonnegativity. Therefore every proper subfamily succeeds.

Writing $w_t^*=\min_i w_{it}$, the exact lower boundary satisfies

$$
 \frac{D_1-\beta_1}{w_1^*}+\frac{D_2-\beta_2}{w_2^*}=\varepsilon/2,
 \qquad D_t\ge\beta_t .
$$

The lower bound follows by summing the shortfalls. To attain the endpoint paid by task $t$, place the deficit on a row with weight $w_t^*$ and protect the other task first in the greedy ordering. Mixing the two constructions gives the segment. As always the task-1 minimum applies for any larger task-2 budget.

For a concrete separation take $a=b'=2$. The first input is uniform on $(0,1),(1,0)$ and the second on $(0,0),(1,1)$. Both real inputs equal $(1/2,1/2)^\top$. Replace the second vector law by the first. Then the same decoded input can be used twice, and both separate minima are attainable by gluing the rows conditionally on it. The original pair has the positive excess proved above. If both encoders reserve the full four-word binary alphabet, the matrices, coefficient marginals, decoder alphabets and bit counts all agree. Only the prescribed dependence within the second input changes. If that dependence were freely optimizable, this particular obstruction would disappear.

## The full vector frontier has polynomial size at fixed input support sizes

This statement allows any number of decoded words per shared row and arbitrary costs $c_{it}$. The exponent depends on the input support sizes. No polynomial bound in their bit lengths is claimed.

Set $J=ab'$ and $n_i=|\operatorname{supp}p_i|$. For a support direction $s\in[0,1]$, put $C_i(u,z;s)=s c_{i1}(u,v)+(1-s)c_{i2}(u,w)$ and let $F_i(\gamma,s)$ be the minimum row transport cost. The following construction gives a polynomial-size list of achievable pairs in $\sum_i n_i$ for fixed $J$. Its lower convex hull suffices for every budget.

1. Split $[0,1]$ at the roots of the nonconstant alternating cost sums along simple cycles of each complete bipartite row transport graph, with sides of sizes $n_i$ and $J$. There are at most $\sum_i\sum_{h=2}^J(n_i J)^h$ such roots. At fixed $\gamma$ any optimal plan at an interior point of an interval is optimal throughout its closure. Indeed, a better plan elsewhere would give a signed difference with zero margins. Direct positive entries from the row side to the state side and negative entries in reverse. The balanced flow decomposes into simple directed cycles by repeatedly removing the smallest flow on a cycle. At least one cycle improves cost there. Its decreasing entries are positive in the original plan, so a small amount of this change is feasible. Its strict improvement persists at every interior point, which contradicts optimality. Consequently $F_i(\gamma,s)$ interpolates linearly between endpoints at each $\gamma$.

2. At a fixed endpoint, omit $s$ in the costs. Finite transport duality gives

$$
 F_i(\gamma,s)=\max_{y_1=0}\left\{\sum_z \gamma_z y_z+
 \sum_u p_i(u)\min_z(C_i(u,z)-y_z)\right\}.
$$

Partition price space by the hyperplanes $y_z-y_{z'}=C_i(u,z)-C_i(u,z')$. Each closed cell has no line since all pair differences are compared and $y_1=0$. A finite maximum on a cell containing an optimum can be taken at a vertex, since the objective there is affine. Thus $F_i$ is a maximum of at most $(1+n_iJ^2)^{J-1}$ affine functions of $\gamma$, obtained by taking intersections of $J-1$ independent planes. For $J=1$ the single price is zero.

3. For each interval, partition $\Pi$ by equality planes between those affine functions within each row at each endpoint. There are at most $H=J+2\sum_i(1+n_iJ^2)^{2(J-1)}$ planes including the nonnegative-coordinate boundaries, ignoring trivial equalities. In the affine hull of dimension $d$ there are at most $(1+H)^d$ candidate vertices. Throughout each closed cell the sum $\sum_iF_i(\gamma,s)$ is affine in $\gamma$ for every $s$ in the interval, by step 1. Thus a minimizing vertex suffices. At each vertex take the row plans for the interval midpoint and glue them to obtain a single achievable pair that works there for all directions in the interval.

Every supporting minimum is covered by this list. Taking adjacent mixtures on its lower hull gives the sharp optimum. This controls the number of candidates via the two input alphabets, even though the unconditioned joint weight alphabet can grow exponentially in the number of rows.

## A 25-bit clipping and finite nested-grid example

One explicit nested encoder for a block of length $l$ uses a public step $h>0$, integer $r\ge1$, fine grid $h\mathbb Z^l$ and coarse grid $Mh\mathbb Z^l$, $M=2r+1$. In units of $h$, round each coefficient to one of its two adjacent integers with probabilities giving its mean. Send only the residue vector modulo $M$. Decode each coordinate as $h$ times its representative in $[-r,r]$. The fixed-length index needs $\lceil l\log_2 M\rceil$ bits. The decoder gets no quotient, original scale, correction signal or dither beyond the fixed public grid. For a definite finite vector law one can use a single uniform threshold within each block to select the upper integer whenever the fractional part exceeds that threshold. This gives at most $l+1$ active words. Couplings between blocks remain free.

The comparison encoder instead clips in units of $h$ to $[-r,r]$ and then uses the same adjacent rounding and word lengths. These are distinct overload rules. Both give fixed finite word laws to which the preceding results apply. In particular, it would be incorrect to compare rates by counting only the active words of a chosen input while assuming its location within the grid is known.

Take $h=1$, $M=3$, $s\ge1$ and

$$
 A=\begin{pmatrix}
 1/2&-s&-s\\
 1/2&0&s\\
 1/2&s&0
 \end{pmatrix},\qquad B_1=(1/2,1,0)^\top,\quad B_2=(1/2,0,1)^\top .
$$

Use all $s\ge1$ for clipping and $s=2$ for the nested encoder. Each of the three weight rows and the two input vectors uses $\lceil\log_2 27\rceil=5$ bits. Storing the matrix twice would add 15 bits. The two decoded products still require two matrix-vector evaluations. No inference-speed improvement follows from the index count.

Write $u=1$ for the clipped positive endpoint and $u=-1$ for the decoded residue of $s=2$. Define $\delta=s-u$. Each block has only its first coefficient random, a fair bit. Write those bits as $X_i,Y_t$. The error in an output entry is $X_iY_t-z$ with

$$
 (z_{it})=\begin{pmatrix}
 1/4-\delta&1/4-\delta\\
 1/4&1/4+\delta\\
 1/4+\delta&1/4
 \end{pmatrix}.
$$

Its expected squared error is $z^2+(1-2z)\Pr(X_i=Y_t=1)$. The separate minima are equal, $\beta_1=\beta_2=\beta$, with

$$
 \beta=\begin{cases}
 2\delta^2+3/16 &0\le\delta\le1/4,\\
 2\delta^2-\delta+7/16 &\delta>1/4 .
 \end{cases}
$$

Until $\delta=1/4$ inclusive, a single fair bit $Y_1=Y_2$ and all $X_i=1-Y_1$ attain both minima. Above $1/4$, put $q=\Pr(Y_1=Y_2=1)$. Row 1 prefers the complement of both bits and rows 2 and 3 each prefer one bit and the complement of the other. The unavoidable shortfalls are $1/2-q,q,q$ with weights

$$
 (w_{it})=\begin{pmatrix}
 1/2+2\delta&1/2+2\delta\\
 1/2&2\delta-1/2\\
 2\delta-1/2&1/2
 \end{pmatrix}.
$$

For any weighted objective $D_1+\lambda D_2$ with $\lambda\ge0$, the summed shortfall coefficient of rows 2 and 3 is at most $2\delta\min(1,\lambda)$, strictly below row 1's coefficient for $\lambda>0$. Therefore $q=1/2$ suffices throughout. Equivalently, use $Y_1=Y_2$ and $X_1=1-Y_1$, and choose for each other row whether its bit equals or complements that common bit. The two remaining rows offer the two opposite exchanges of $1/4$ against $\delta-1/4$. Taking the better exchange first gives the exact polygonal boundary above the separate minima, in coordinates $(D_2-\beta,D_1-\beta)$,

$$
 (0,\delta),\quad (l,l),\quad (\delta,0),
 \qquad l=\min(1/4,\delta-1/4).
$$

Join adjacent points linearly by randomization, dropping the middle point if collinear. Budgets below $\beta$ are infeasible. For budgets at least $\beta+\delta$, $D_1=\beta$ is attainable.

| source and rule | $\delta$ | $\beta$ | vertices above the separate minima |
|---|---|---|---|
| $s=2$, clipping | $1$ | $23/16$ | $(0,1),(1/4,1/4),(1,0)$ |
| $s=2$, nested grid | $3$ | $247/16$ | $(0,3),(1/4,1/4),(3,0)$ |

The matrices, all target spectra, and the decoder alphabets are identical in the two rows of this table. Their overload rules differ. Even within clipping the clipped laws stay fixed for $s\ge1$, but at $s=5/4$ the two separate minima remain compatible and at every larger $s$ they conflict. As $s$ decreases to $5/4$ from above, the extra cost conditional on exactly minimizing task 2 tends to $1/4$. At $s=5/4$ it is zero because a coefficient of the overlap cost vanishes. No discontinuity of the underlying entry costs is required.

## A nuclear component and its exact equality test

For weights $\rho_t\ge0$, stack $T=[\sqrt{\rho_1}T_1\ \sqrt{\rho_2}T_2]$ and $V=[\sqrt{\rho_1}V_1\ \sqrt{\rho_2}V_2]$. Define $Z=UV$ and the fixed marginal energy radius

$$
 M=\left(\sum_i\mathbb E\|U_i\|_2^2\right)^{1/2}
   \left(\sum_t\rho_t\mathbb E\|V_t\|_F^2\right)^{1/2}.
$$

For every coupling $\|\mathbb EZ\|_*\le\mathbb E\|UV\|_*\le M$. The product inequality follows by writing the product as a sum of channel outer products and applying Cauchy–Schwarz, then applying it again to the expectation. Let $P$ be the Frobenius projection of $T$ on the nuclear ball of radius $M$. Singular alignment reduces it to projection of the singular values onto the nonnegative $\ell_1$ ball. It subtracts a common threshold and clips at zero when $0<M<\|T\|_*$, equals $T$ when inside, and is zero at radius zero. Then

$$
 \sum_t \rho_tD_t=\|T-P\|_F^2+
 \mathbb E\|Z-P\|_F^2+2\langle T-P,P-\mathbb EZ\rangle.
$$

The final term is nonnegative by the projection inequality. Hence the nuclear floor is sharp **exactly when $UV=P$ almost surely**. This is a support test. In each row table forbid the entries where the weighted pair of decoded output rows differs from the corresponding row of $P$. Existence of a common coupling of the remaining tables is necessary and sufficient. If this fails, compactness makes the extra cost strictly positive, and the transport certificates quantify it. This energy radius uses fixed second moments, so it can be smaller than a worst-case bound based on individual decoder radii.

For example, a scalar weight larger than one clipped to one and both inputs exactly one on a unit grid attain this positive nuclear floor for every nonzero choice of weights. In the minimal-row obstruction construction, even the decision whether the two separate minima are compatible involves the geometry of the codeword events. The target nuclear norms alone cannot capture this decision without a specified encoder and reuse rule.

## Replay and limits

Run `python3 -B check_shared.py` from the directory containing this note. The standard-library script checks 5,862 small integer event tables, the sharp obstruction examples for support sizes $2\times2,2\times3,3\times3,4\times5$, and ten clipping or residue cases using exact fractions. The last check for the separate axes note is a floating-point smoke check.

For each example with five fair bits the script directly enumerates the 16 complementary pairs of words. Complementing all bits preserves every two-bit intersection probability when both bits are fair. Consequently symmetrizing a feasible law preserves its costs, and every complementary pair with equal probabilities is feasible. Their convex hull is the entire loss set for these examples. This replay is independent of the shortfall formula.

These results concern an instance with fixed finite decoder words and prescribed marginal laws. They do not optimize the codebooks, solve separate-encoder source coding with unknown inputs, or bound the cost of obtaining the selected coupling in production. An immediate follow-up is to impose a causal weight law chosen before either input is known and measure how much of the two-input frontier remains available. The two model families in the notes use different assumptions on outer transforms and product means.
