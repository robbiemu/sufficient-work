# A deterministic bound on aggregate exponential mass

Fix a block of 128 original finite BF16 keys in dimension 128, a query, its exact original maximum, and a choice of four or sixteen local cells per coordinate. All integer dot units are dyadic. The logit is the integer dot times the product of the key and query units divided by the square root of 128. The prior frozen reader supplies the maximum, paid cell upper supports and any original keys already read. It can tighten a coarse support by buying one four-row low line. [Frozen coordinate support and maximum proof](../local-envelope/proof.md)

## One summary serves every query

Let $l_j,s_j$ be the original coordinate minimum and nonnegative span. Let $c_{ij}$ be the paid B-cell code, with $B=4$ or 16. For positive span set

$$
r_{ij}=2B(k_{ij}-l_j)/s_j-(2c_{ij}+1).
$$

At zero span take $r_{ij}=0$. Every entry lies in $[-1,1]$, including a coordinate at the upper endpoint. Publish the nearest integer $m_j$ to the block mean of $256r_{ij}$, with half ties upward. Let $A_{ij}$ be the nearest integer to $256r_{ij}$ with the same tie, minus $m_j$. Both roundings use integer numerators and denominators.

Put $G=A^T A$ and publish the unsigned integer

$$
R=\left\lceil\bigl\|G^2\bigr\|_\infty^{1/4}\right\rceil+64,
\qquad \|H\|_\infty=\max_i\sum_j|H_{ij}|.
$$

Let $D_{ij}=256r_{ij}-m_j$. Entrywise, $|D_{ij}-A_{ij}|\le1/2$. Thus $\|D-A\|_2\le\|D-A\|_F\le\sqrt{128\cdot128}/2=64$. The fourth power of $\|A\|_2$ equals the spectral radius of $G^2$, which is at most its induced infinity norm. The triangle inequality gives $\|D\|_2\le R$.

For a query $q$, write $v_j=q_js_j$, $F=2B\cdot256$, original dot $d_i=q^Tk_i$, and proxy

$$
p_i=Fq^Tl+\sum_j [256(2c_{ij}+1)+m_j]v_j.
$$

The integer score residual $x_i=F d_i-p_i$ equals $(Dv)_i$. Therefore $\sum_i x_i^2\le R^2\sum_j v_j^2$. The same physical ratio $r$ is obtained if a later prefix requires a finer key grid. Once an original key has been acquired for either head, its two exact dots are known. For each head, subtract the squared residual of every acquired block row. This gives a new integer budget $Q\ge0$ for the remaining rows. The index consists of the signed 16-bit mean vector, the unsigned 16-bit radius and a schema/count line. It has no query-dependent fields. A fixed count of 128 rows is material to the rounding increment 64. [Writer and decoder](moment.py)

## From a sum of squares to a mass upper bound

Let $M$ be the true maximum original dot for the head. Let $u_i$ be the already paid upper support in original dot units. Cut the support at $M$. Define the nondecreasing continuous function $f(z)=2^{53}\exp(\beta(z/F-M))$ with $\beta=2^{e}/\sqrt{128}$, where $e$ is the exponent of the product of the source and query grids. Put

$$
z_i(t)=f(\min\{F u_i, F M, p_i+t\}).
$$

Use 32 intervals with integer endpoints $t_k=\lceil k L/32\rceil$, where $L$ is the maximum of zero and $F\min(u_i,M)-p_i$ over the block. For a nonpositive true residual the baseline $z_i(0)$ is already an upper bound. For a positive residual, follow its increments through the first knot at or above it. Telescoping and monotonicity give

$$
 2^{53}w_i\le z_i(0)+
 \sum_{k=1}^{32}[z_i(t_k)-z_i(t_{k-1})]\,\mathbf1\{x_i>t_{k-1}\}.
$$

Whenever an integer $x_i>t$, its square is at least $(t+1)^2$. Among the currently unknown rows, at most $a_k=\min(N,\lfloor Q/(t_{k-1}+1)^2\rfloor)$ can contribute to bin $k$. Given any known nonnegative row multipliers $b_i$, sum the baseline $b_i z_i(0)$ and the largest $a_k$ values of $b_i[z_i(t_k)-z_i(t_{k-1})]$ in each bin. This upper-bounds the true weighted sum. Different bins may choose different subsets, which only weakens this certificate. Intersect with the independent sum $\sum b_i f(F\min(u_i,M))$. Add the resulting bounds over blocks, and add exact upper weights for known-but-unretained rows.

The ordinary gate uses $b_i=1$. The value-aware gate buys the complete optional norm-code channel for its sealed blocks. It uses the outward code $s_i^{(v)}$ satisfying $\|v_i\|\le s_i^{(v)}\le(129/128)\|v_i\|$. Multiplying every code by the same positive scale cancels in the value-aware gate. The fixed-stage energy diagnostic uses $b_i=(s_i^{(v)})^2$, so it also bounds original weighted value energy after restoring the recorded common norm unit. All three multipliers are fixed before considering hidden dots. [Norm representation and arithmetic](../norm-sampling/weights.py)

For example, suppose four integer residuals are in $\{-1,0,1\}$ and their squares sum to at most 1. Take the increasing test function $2^{1+x}$, which equals 2 at zero and 4 at one. Four independent upper caps sum to 16. At most one residual can be positive, so the aggregate upper is $4\cdot2+(4-2)=10$. This bound is attained by one positive residual and three zeros. If the squared budget grows to 4, all four positive residuals are feasible and the two uppers coincide. The finite fixture enumerates every completion. It illustrates the count argument independently of the native distribution.

## Directed arithmetic

The native replay uses exact signed 64-bit products only after checking a uniform absolute bound. The spectral products promote to Python integers when needed. An integer square root applied twice and an exact fourth-power test round the radius outward. A normalized zero-span coordinate contributes no residual. Integer-valued native support ceilings preserve the enclosing inequality.

The pinned exponential evaluator encloses $\exp(-g2^e/\sqrt{128})$ at 160 binary fraction bits by rational alternating Taylor bounds, repeated squaring, and an eight-digit radix-256 factorization. It checks agreement of both endpoint floors on the 53-bit grid before any mark decision. The aggregate routine uses that evaluator on the expanded integer grid $e-\log_2 F$. For an interior knot it divides the enclosing unshifted interval by the positive enclosure of $\exp(-\beta t/F)$. Floor the lower and ceil the upper quotient in ticket units. If the lower divisor vanishes, evaluate the remaining absolute gap directly. At an attained cap use its ticket enclosure. A gain upper uses the next upper endpoint minus the previous lower endpoint. Identical knots and already saturated rows contribute exactly zero. The native domain checks include finite source values, exact compact conversion and the fixed-width gap/factor tables. [Directed primitives](../review/local-envelope/common.py) · [Aggregate quadrature](moment.py)

## Correctness of complete decisions

At any checkpoint all candidate IDs, exact scores and unknown upper bounds used by the operator come from its purchased fields. To test a retained set $O$, set $a_i=\lfloor2^{53}w_i\rfloor$ on $O$ and zero elsewhere, with $A=\sum_i a_i$. For an upper $U$ on omitted scaled weights, the ordinary omitted mass is at most $U/(A+U)$. Thus $39U\le A$ certifies 1/40.

For the value-aware gate, let $E$ be $U$ plus upper retained rounding allowances. Let $B_v$ upper-bound the analogous norm-weighted omitted and rounding remainder. Put $S=\sum_i a_i s_i^{(v)}$ and $S_2=\sum_i a_i (s_i^{(v)})^2$. The prior proof bounds continuous output error divided by the original weighted value RMS by

$$
 (129/128)(A B_v+E S)/(A\sqrt{A S_2}).
$$

Its integer predicate bounds this expression by $23/500$, with $E\le A$ and positive retained mass and energy. Rounding the rational lower-weight mean once to FP32 adds at most $1/256$ in the same units, keeping the total strictly below 0.05. When all residual weight bounds vanish, the reviewed mass-RMS check may certify zero-energy and related cases. At these lengths a fully retained maximum contributes $2^{53}$ and total rounding allowances are at most $n$, ensuring the complete-retention fallback passes. [Original RMS, rounding and boundary proof](../local-envelope/proof.md)

The primary first checks the original tail plus shared fixed-tape hits. Each new K-only probe thereafter reveals both exact original dots. Once retaining all purchased keys is feasible, the reader tries the seed and successive prefixes of the remaining purchased keys sorted by exact head dot and increasing original ID. Every returned prefix passes the actual gate. The code tests prefixes directly, without assuming that the value-aware predicate is monotone in prefix length. A prior seed pass can return immediately. Each head keeps its own stopping checkpoint. The source bill comprises the union of exact K probes up to the later head and the union of the true retained V for their respective issued words. The selected output orders need not match the old eager issuer. The cold comparisons share its guarantee.

The separately registered per-key sensitivity preserves this proof. It updates only the block containing the new K, adds its directed unknown-bound change to the running totals, and tests the seed and all-purchased gates after that update. The no-mark version starts from the paid maximum and entire tail. It uses neither a random tape nor a ground-truth bulk score sum. [Primary implementation](run.py) · [Per-key implementation](incremental.py)
