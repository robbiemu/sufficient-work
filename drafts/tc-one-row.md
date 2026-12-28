# One retained row for a dense calibration matrix

For the [C question](../investigation/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md), a deterministic summary can recover the full sequential code bank with zero change in loss in $O(nd+md)$ arithmetic when the matrix test and all post-first strict margin tests pass. Here $n$ is the sample count, $d$ the input width and $m$ the number of output weight rows. A family with $n=d+1$ has a dense full-rank submatrix, long-range coupling and $2^{(d-1)/2}$ possible code banks invisible to the [adjacent signed summary](signed-suffix-rounding.md). One bit per independent sign suffices on this family and is necessary without more activation reads.

The result concerns a particular regime. It gives no guarantee of a short runtime for an arbitrary input, and the tests below are constructed. In particular, the matrix condition can fail before a second code is attempted.

## A certificate from the discarded rows

Use [C2's rule](tc-directional-prefix.md) with natural order and seven codes. The objective in grid units is $u^\top H u$, where $H=X^\top X+\lambda I$, $\lambda=\|X\|_F^2/(50d)>0$. At each step freeze $f_i=q_i-w_i$ for previous codes, minimize over the real free residuals and round the current corrected weight to nearest with even ties and clipping at $\pm3$. The grid unit is the raw row's largest magnitude divided by three, or one for a zero row. Squared reconstruction error in raw units has the corresponding row-scale factor.

Retain just the first row $y^\top$ of $X$ and one success bit. The remaining rows form $R$. Compute
$$
 b_j=\sum_i R_{ij}^2,\qquad
 g_j=\sum_i |R_{ij}|\big(\|R_{i,:}\|_1-|R_{ij}|\big).
$$
Set the bit if
$$
 \max_j\{|\lambda+b_j-1|+g_j\}\le \eta,\qquad \eta=1/20. \tag{1}
$$
The unit diagonal is a deliberately fixed proxy. If (1) fails, take the direct first code and restart with the full inputs.

**Why this suffices.** Put $D=R^\top R-\operatorname{diag}(b)$. For either sign,
$$
 z^\top(\operatorname{diag}(g)\pm D)z
 =\sum_i\sum_{j<k}|R_{ij}R_{ik}|
 \big(z_j\pm\operatorname{sign}(R_{ij}R_{ik})z_k\big)^2. \tag{2}
$$
Every coefficient and square on the right is nonnegative. Expanding identifies the diagonal coefficient with $g_j$, which the row sums compute **without enumerating pairs**. This is the useful combination of positivity and a cost bound. It follows that $H=H_0+E$, $H_0=I+yy^\top$, with $-\eta I\preceq E\preceq\eta I$. Construction requires a linear scan for the squared energy and diagonal contributions and two visits to each discarded row for (2), which can share a buffer. It uses $O(d)$ temporary scalars.

## Two constant-work decisions

Let $T$ be the suffix including the current position $j$. Keep
$$
 s=\|y_T\|^2,\qquad v=\sum_{i<j}y_i f_i,\qquad F=\sum_{i<j}f_i^2.
$$
The proxy minimizer on the free coordinates is $z_0=-v y_T/(1+s)$. If $z$ is the true minimizer, the normal equations yield
$$
 H_{TT}(z-z_0)=-[E(f,z_0)]_T.
$$
Since $s/(1+s)^2\le1/4$, $\|z-z_0\|\le\sqrt{F+v^2/4}/19$. Use the center and squared radius
$$
 c=w_j-y_j v/(1+s),\qquad r^2=(F+v^2/4)/19^2. \tag{3}
$$
No inverse is stored. After each certified code, update $v,F$ with its actual residual and subtract $y_j^2$ from $s$.

There is also a sharp interval for the relaxation to all such $E$. In the two forms $aI+yy^\top$ at $a=1\pm\eta$, the minimizing correction is $z_a=-v y_T/(a+s)$, the minimum is $m_a=aF+av^2/(a+s)$ and the first inverse diagonal of the suffix is $b_a=(1-y_j^2/(a+s))/a$. These follow by substitution. For $\ell=1-\eta$, $h=1+\eta$, applying [the two-form theorem](tc-directional-prefix.md) gives
$$
 c_*=w_j-\frac{y_j v}{2}\left(\frac1{\ell+s}+\frac1{h+s}\right),\qquad
 r_*^2=\frac{h-\ell}{4}\left(F+\frac{s v^2}{(h+s)(\ell+s)}\right)(b_\ell-b_h).
 \tag{4}
$$
The attainable interval (4) is contained in (3), since (3) covers the whole relaxation. It can be strictly smaller. Neither interval needs a square root for the decision.

Round the center to a clipped code. With $\mu$ the distance to the nearest finite boundary of that cell, require $\mu>0$ and $\mu^2>r^2$ (or $r_*^2$). Use direct even rounding at the first step. On failure, restart with the full objective at the shared shortest prefix among incomplete rows. For (3), the [rational proof](../lean/DecisionCertificates/Prefix/OneRow.lean) starts at the actual activations and raw weight row. The [squared-error proof](../lean/DecisionCertificates/Prefix/Squared.lean) handles a supplied squared enclosure, including (4) if justified separately. Induction preserves all codes, so both the damped objective and undamped loss are unchanged, even on a restart with exact continuation.

The overall work is $O(nd+md)$ plus any restart. Screening reads one retained row, with no more activation reads on complete passes. The input matrix must remain available if a restart is possible. With shortest prefix $p$ and $a$ incomplete rows one dense feature-space restart costs $O(n(d-p)^2+(d-p)^3+a(nd+(d-p)^2))$ operations, including frozen cross terms. With no restart and $n=d+1$, $m\le d$, this saves a factor of order $d$ against the conventional dense Gram and dense sample-space factorizations, both cubic here. This comparison does not imply a lower bound on an algorithm using the same structure. Storage for inputs, output and restart factors is separate from the summary.

## From the input to the last certified code in Lean

The [challenge](../lean/DecisionCertificates/Prefix/OneRow/Challenge.lean) fixes an arbitrary rational activation matrix with at least one row, the raw weight row and positive energy. These are the only input assumptions of `raw_certified`. Construction, the validity bit, even rounding, clipping, changing the cut and exact completion all refer to the same inputs.

* In the [discarded-row proof](../lean/DecisionCertificates/Prefix/OneRow/Discarded.lean), `build_eq` identifies the streaming state and validity bit. `quadratic` proves the two form bounds from (1).
* For arbitrary frozen codes, `enclosure` turns those form bounds into (3). Instead of introducing a real square root, polarize the form error on the concatenated proxy residual plus and minus 19 times the embedded suffix displacement. Bound the cross term by the two diagonal errors and use suffix curvature at least $19/20$. This gives $19^2\|z-z_0\|^2\le F+v^2/4$ over the rationals.
* In the [reader proof](../lean/DecisionCertificates/Prefix/OneRow/Reader.lean), `state_advance` and `run_eq` establish that the running scalars and reversed code list implement the test. If it returns $p$ codes, it examined $\min(d,p+1)$ positions when the matrix passed, $\min(d,1)$ otherwise. A failed matrix check still permits the direct first code.
* `raw_grid` and `raw_units` handle normalization, including the zero row. `run_certified` and `raw_certified` give prefix agreement and full equality after a restart at **any** earlier certified length. The theorem does not claim that the checked integer Python implementation has been compiled from Lean. The sharper relaxation (4), information count, operation and bit bounds are separate arguments.

## An unbounded family and an exact information bound

Choose $d=2h+1$, $h\ge1$, and
$$
 y=(\sigma_1,0,\sigma_2,0,\ldots,\sigma_h,0,1),\quad
 \sigma_i\in\{-1,1\}.
$$
Let $R$ be $d\times d$ with arbitrary signed unit diagonal and arbitrary signed off-diagonal entries of magnitude $\epsilon=1/S$, where $S$ is the least power of two at least $256d$. It is nonsingular by strict row diagonal dominance (apply a putative null vector's largest coordinate equation). In particular the matrix has full column rank. Here
$$
 b_j=1+(d-1)\epsilon^2,\quad g_j=(d-1)(2\epsilon+(d-2)\epsilon^2)<0.008,\quad
 \lambda=\frac{d b_j+h+1}{50d}<0.034.
$$
As $b_j-1<1/65536$, (1) holds for all signs.

Use $h$ raw weight rows. For row $i$ place 5 at coordinate $2i-1$, 60 at coordinate 2, 8 at coordinate $d$ and zero elsewhere. The corresponding grid weights are $1/4,3,2/5$. Up to the selected sign, all earlier residuals vanish. The selected coordinate rounds to 0. Until the last step $v=-\sigma_i/4$, $F=1/16$ thereafter, since all intermediate weights have integer grid values, the correction has magnitude at most $1/8$ and the radius is $\sqrt5/152<0.015$. At the last coordinate the center is $2/5+\sigma_i/8$. Its distance to the threshold $1/2$ is at least $1/40>0.015$. Thus the last code is $(1+\sigma_i)/2$ and every test succeeds. The first sign can affect a decision arbitrarily far away.

Hold $R$ fixed. All column energies and adjacent inner products are common to all $2^h$ sign choices, since every adjacent product of entries of $y$ vanishes. They determine all five adjacent tables. A deterministic fixed-width summary given these observations for free, with no further reads of $X$, must distinguish all $2^h$ different final-code banks. It therefore requires at least $h$ bits. Conversely on this promised family $h$ bits specify $y$ and (1) is automatic. To use that encoding without the promise, check the pattern of $y$ and (1) first. Store the dimensions and a validity bit, and fall back if either test fails. This is a tight count on the family, distinct from the [larger worst-case information bound](signed-suffix-rounding.md) on other matrices.

Using integer numerators over $S$ during setup bounds their bit lengths by $O(\log d)$ on this family. For example (1) uses sums of at most $d^2$ squared entries scaled by $S^2$ and $50d$. The weights and shared scale are fixed integers, and (3) uses only sums of at most $d$ bounded terms and products of a fixed number of those sums. Thus the linear arithmetic bound does not hide precision growing linearly with $d$ per operation in these examples. General rational inputs can incur higher bit costs.

## Small examples and controls

At $d=3$, $y=(1,0,1)$ and raw weights $(5,60,8)$, the last center is $21/40$. Changing the first sign gives $11/40$ instead. The same adjacent observations give opposite last decisions. With positive sign and weights $(50,600,73)$ the center from (3) is $0.49$, within its radius of the boundary. Formula (4) fits strictly below $1/2$ and certifies the last 0. In contrast, a zero first row over $R=I_3$ with raw weights $(1,-3,6)$ gives an exact first tie, handled directly, then an exact second tie, requiring fallback under the strict rule.

Two more tests distinguish the two kinds of equality. With $y=(0,3/2,3/2)$, $R=I_3$, raw $(19,19,120)$, (1) holds at equality and the reader accepts the matrix. At the second step $c=19/40$ and $\mu^2=r^2=1/1600$. The reader stops after the first code. With $X=((0,0),(3,1))$ and raw $(1,4)$, forcing the failed bit to pass would give code 3 at position two. The true scalar is $51/22$, giving 2.

A [collision checked by the Lean kernel](../lean/DecisionCertificates/Prefix/OneRow/Collision.lean) rules out blindly taking the center even when (1) passes and the center has **positive** clearance. Set $y=(1,0,1)$ and take $R=I_3$ with $(1,3)$ entry $\sigma/64$, $\sigma=\pm1$. Both signs have identical retained state, column norms, adjacent products and $\lambda=6827/204800$. For raw $(125,1500,188)$, both reach $(0,3)$ and report $c=501/1000$, $r^2=5/23104$. The exact scalar is $(25974419+100000\sigma)/52059625$. The two final codes are 1 and 0, respectively. Both guarded readers stop. This also proves that the validity bit together with the retained vector and adjacent statistics cannot universally replace further reads.

Run **python3.11 -B scripts/exact_tc_c2_row.py** with integer or Fraction activation entries throughout. Floating-point discarded rows can fail an equality check after rounding. The [rational replay](../scripts/exact_tc_c2_row.py) uses independent feature-space suffix solves and a sample-space completion from the common cut. Its small exact solves do not time the shared dense factorization priced above. The [output](../artifacts/tc-decision-sprint/c-row.json) checks the 30 sign instances through $h=4$, their common observations and 790 codes, then 48 random small banks and boundary controls. These tests combine (2) with the sharper conditional range instead of inferring speed from nonnegativity. The [rank obstruction](tc-rank-obstruction.md) tests whether adding directions or rescaling the diagonal could make the same spectral guarantee work on trained layers.


## Charged construction and reading

The [protocol](../artifacts/tc-decision-sprint/extensions.md) fixes four widths and seed 18029. The [replay](../scripts/replay_tc_c2_row.py) samples 16 distinct sign positions at each width. It fills the other free interior positions with arbitrary integer grid weights in $[-3,3]$. This leaves all their residuals zero by the same margin argument. All six methods start from the same resident binary64 arrays and return the full int8 bank. On one Spark CPU thread, rotate the order through one warm-up and five measured runs. Times are per-bank medians in milliseconds, with the setup column **included** in the checked total.

| Width | Checked setup | Checked total | Unchecked proxy | Dense feature | Dense sample | Adjacent | FD16 | Shortest adjacent and FD16 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 63 | 0.055 | 0.642 | 0.377 | 0.897 | 0.803 | 3.216 | 9.439 | 1 |
| 255 | 0.280 | 2.613 | 1.485 | 4.301 | 5.238 | 13.671 | 45.964 | 3 |
| 511 | 2.140 | 6.826 | 2.985 | 12.857 | 20.323 | 30.421 | 107.381 | 11 |
| 1023 | 5.740 | 15.196 | 6.091 | 56.394 | 105.253 | 87.931 | 308.954 | 77 |

The [receipts](../artifacts/tc-decision-sprint/c-row-bench.jsonl) cover 29,632 codes. The checked method completed every row without restart. All returns matched the family formula, with 35 differences from direct rounding. Construction of the fixture and checking the return against that formula are outside the timer. The proxy drops (1) and the margin check. It is faster on this promised family. The other controls use binary64 arithmetic, including their restarts, without general exact guarantees. The row implementation times successes only. A failed matrix or cell test returns no bank and would require the continuation described above. The [small test](../artifacts/tc-decision-sprint/c-row-test.json) covers both outcomes.

For the checked implementation, $n\le1025$, $d\le1024$, $|X_{ij}|\le1$, $y$ is ternary, the discarded entries are exact multiples of $1/S$ with $S\le2^{18}$, and raw weights are integral with magnitudes at most $2^{32}$. Scaling is exact. The nonnegative integer reductions for $b$ and $g$ are bounded by $2^{10}2^{10}2^{36}=2^{56}$. The last comparison in (1) and the entire scalar read use unbounded integers. Thus the timed path checks (3) on this restricted domain. It keeps $d$ int8 bytes plus shape and success metadata. It reads the activation source $(2n+2)d$ times in scalar units (range, first-row conversion and equality, first-row copy and discarded-row scaling) and the weight source $3md$ times (range, conversion and equality). It counts the retained entries during setup, then scans the vector twice at readout for the count and list, using that list once per output row. Vectorized setup allocates $\Theta(nd)$ temporary storage for scaled magnitudes, integers and differences, and reading copies $\Theta(md)$ weight data. These are source visits and array costs, separate from hardware traffic. The streaming space bound above describes the algorithm, not peak memory of this vectorized replay.

The [independent replay](../artifacts/tc-decision-sprint/c-one-review.py) found 7,941 complete returns and 1,320 abstentions in 9,261 ternary-row and integer-weight combinations. It also checked 185 small rational banks and 1,140 additional prefixes, with no wrong checked return. See the [receipts](../artifacts/tc-decision-sprint/c-one-review.txt) and the [cross-language controls](../scripts/check_tc_arithmetic.py).
