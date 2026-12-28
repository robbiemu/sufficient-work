# Checking the suffix with sample moments

The [joined packet](tc-complete-prefix.md) verifies a complete triangular table even if it will only be used once. When there are fewer samples than columns, a second possibility is to verify sample-space keys, then keep the current moment of the rounding errors in the sample space. This checks every returned code without forming all preceding-column coefficients. It requires the activations during the forward pass.

[Implementation](../scripts/tc_moments.cpp) · [Matched control and tests](../scripts/replay_tc_c2_moments.py) · [Fixed rounding rule](tc-directional-prefix.md)

## Exact identity and numerical obligations

Let $n$ be the sample count, $d$ the width, $m$ the output count, $p$ the shared certified prefix, and $w=d-p$ the number of remaining positions. The initial packed screen includes the direct first code, so $p\ge1$. For one weight row let $b_i$ denote raw weights, $W=\max_i|b_i|$ or 1 for a zero row, and $u_i=3b_i/W$. In zero-based natural order put
$$
 M_j=\lambda I+\sum_{i\ge j} x_i x_i^\top,\quad
 k_j=M_j^{-1}x_j,\quad
 P_j=\sum_{i<j}x_i(q_i-u_i),\quad v_j=u_j-k_j^\top P_j.
$$
Here $x_j$ is a column of $X$, $\lambda=\|X\|_F^2/(50d)>0$ and $v_j$ is the exact scalar to round. The [normal-equation argument](tc-rounding-audit.md) proves this formula. The singular values of $(\lambda I+TT^\top)^{-1}T$ for $T=X_{:,j:}$ are $\sigma/(\lambda+\sigma^2)$, so $\|k_j\|\le 1/(2\sqrt{\lambda})$.

Use the [binary64 assumptions](tc-fast-prefix.md) for the compiled checker, with $u=2^{-53}$ unit roundoff. Round scalar upper bounds outward, use $A\ge\|X\|_F$, and enclose the damping by $|\widehat\lambda-\lambda|\le d_\lambda$, $0<L\le\widehat\lambda-d_\lambda$. These use the same two-level energy reduction, constants and norm inflations as the packet verifier. Assume that the prefix given to the checker has already been proved on these exact inputs. The sample solver supplies arbitrary trial keys $y_j$. No property of its Cholesky or inverse updates is required.

### Block residual

Sweep backwards in blocks of $b=32$ columns, shortening the first block in feature order if necessary. In a block $B$, let $G$ be the sum of outer products of all **later** blocks. To get $M_j y_j$ use
$$
 \lambda y_j+G y_j+Bz_j,\qquad z_{ij}=
 \begin{cases}
 x_i^\top y_j & i\text{ in }B,\ i\ge j,\\
 0 & i\text{ in }B,\ i<j.
 \end{cases}
$$
Compute these three terms separately and subtract from $x_j$ in order to get $\widehat r_j$. Then update $G$ with $BB^\top$ for the next block. Each block outer product starts from zero and is added once. Neither $G$ nor the within-block product contains a frozen column.

Set $h=n+b+\lceil w/b\rceil+10$. Along any expanded dot term in the later-block contribution there are at most two multiplications, $b$ summands for an outer product, $\lceil w/b\rceil$ block additions, $n$ summands against the key and three subtractions. The within-block product replaces this by two dots of lengths $n$ and at most $b$. The damping product uses the computed scalar. Thus the coefficient errors are at most $\gamma_h=hu/(1-hu)\le 2hu$. The sum of absolute matrix-product terms over both disjoint parts has Euclidean norm at most $A^2\|y_j\|$ by replacing entries of $X$ and $y_j$ with absolute values. The discrepancy of $\widehat\lambda$ from exact damping contributes separately. Hence
$$
 \|k_j-y_j\|\le e_j=
 \frac{\|\widehat r_j\|+d_\lambda\|y_j\|
  +2hu\big(\|x_j\|+(\widehat\lambda+A^2)\|y_j\|\big)}{L}.
$$
The checker uses upward norm bounds throughout. This is a residual test on the keys before any weight row is processed.

### Forward moment

For each used raw entry the product by 3 is exact after widening binary32. The division incurs absolute error at most $3u$. Subtraction from a code of magnitude at most 3 gives a residual $\widehat f_i$ with absolute error at most $10u$ relative to $f_i=q_i-u_i$. This also handles a zero row. The moment update accumulates at most $d$ products per coordinate, with rounding on multiplication and additions. Therefore
$$
 \|\widehat P_j-P_j\|
 \le A\sqrt d\big(10u+(6+10u)\gamma_{d+1}\big)
 \le A\sqrt d\,(12+8(d+1))\,2u = D_P.
$$
This bound is on the moment for the actual codes used. The comparison inductively keeps them equal to the reference. In particular, it does not assume a floating-point forward sweep remains close after a wrong code.

In the computed center $\widehat v_j=\operatorname{fl}(\widehat u_j-\operatorname{fl}(y_j^\top\widehat P_j))$, the dot and subtraction cost at most $2(n+2)u(4+\|y_j\|\|\widehat P_j\|)$ in absolute error. For the model discrepancy split the difference using $(k_j-y_j)^\top\widehat P_j$ and $k_j^\top(P_j-\widehat P_j)$. The resulting total allowance is
$$
 E_j=4u+2(n+2)u(4+\|y_j\|\|\widehat P_j\|)
       +e_j\|\widehat P_j\|+\frac{D_P}{2\sqrt L}.
$$
Compare a lower bound on clearance in the clipped center cell with an upper bound on $E_j$, using strict inequality. At the first failure discard **every row** from this position on and restart with the [exact rational continuation](../scripts/check_tc_c2_boundaries.py) from this common prefix. This costs extra even for rows whose individual tests might have passed. In the timed replay a limit on the exact solve estimate stops an oversized repair without returning any codes. The unchecked control runs the same sample solver and moment update without the residual check or clearance rule and has no correctness guarantee.

### Finite range

The checker requires dimensions at most 1,024, nearest-even binary64 without reassociation or contraction, a positive finite activation energy, and finite normal binary32 inputs or zeros widened exactly. The nonzero activations and raw weights in this path have magnitudes in $[2^{-60},2^{60}]$, nonzero keys in $[2^{-80},2^{80}]$. The block residual uses the [same lattice estimates](tc-fast-prefix.md) as the packed verifier. In particular $X$, $y$, $\widehat\lambda$ have respective lattice steps at least $2^{-112},2^{-132},2^{-189}$. Both $Gy$ and $Bz$ are on the $2^{-356}$ lattice, and the residual square cannot underflow. A nonzero computed normalized weight lies on a grid of step at least $2^{-172}$. The forward residual is on that grid too, hence the moment is on the $2^{-284}$ lattice, with squared nonzeros at least $2^{-568}$. A key times a moment is on the $2^{-416}$ lattice. Rounding preserves lattice membership whenever results stay in range. The moment norm is below $2^{80}$, computed residual norms below $2^{230}$, and the reciprocal of $L$ below $2^{138}$. All squared sums and scalar allowances are bounded above by $2^{500}$ and nonzero bound calculations stay above $2^{-900}$. These conservative bounds leave room for outward neighbors, with a separate positive-clearance test before rounding a gap down. At a tie there is no call to the downward neighbor of zero. A violation of an input guard stops the checker. In particular, admissible $X$ alone does not ensure usable trial keys. With $X=((2^{-60},0,2^{60}),(-2^{60},2^{-60},0))$ and $p=1$, the sample proposal has an entry about $4.89\times10^{-53}$. This is below the nonzero key threshold. The run stops without returning a bank.

## Work

If $w=0$ there is no suffix. Otherwise let $b_i$ be block widths and $b_1$ the first in **feature order**. Key verification uses
$$
 n^2(2w-b_1)+2n\sum_i b_i^2
$$
dot terms, plus the energy pass, $O(n^2\lceil w/b\rceil)$ Gram additions, $O(nw)$ norm and copy work, and $O(n^2+nb+b^2+w)$ extra verifier storage. This includes $16w$ bytes for the key errors and lengths. At $n=248$, $b=32$ key verification also allocates 1,309,696 bytes of matrix buffers. The forward moment pass allocates 32,256 bytes for $m=16$. The sample proposal with block width 128 and its $8nw$ bytes of keys are extra. Moment readout is $O(mnd)$, with $O(nm)$ state, plus the code bank and one timed snapshot of the initial codes. The warm-up checks every initial prefix against the integer reader before testing the same slots after continuation. This includes entries beyond the shared cut that might get overwritten. The first packet is retained as in the [prefix comparison](tc-fast-prefix.md). The solver reads the suffix for the proposal. Verification rereads all columns for damping and copies the suffix once, then the forward moment uses each column up to the last necessary update. These are logical operand counts. The readout operand count omits packet serialization. The packet, floating workspace, weights, output and any rational restart cost more. When a prefix of width $K>1$ is constructed its verifier costs another $2ndK$ terms. The blocked continuation compares the same width-230 screen with the direct-first-code control and a separate unchecked direct path. Setup, both passes and fallback are included in per-bank times. The controls share evaluation order, data, scale and damping. Input pinning, validation, resident widening, warm-up checks and independent code hashes sit outside those timers.

## Matched results on new layers

On the earlier ten banks, checking the sample moments after the first code took a median **17.019 ms**. The same continuation after a packed prefix took **25.603 ms** in total. The unverified C++ control took **6.715 ms**. All three reached column 896 in every row and matched the [integer audit](tc-rounding-audit.md). These exploratory runs used the previous layers with three timed repetitions. [Development](../artifacts/tc-decision-sprint/c-moments-dev.jsonl) · [Layers 4 and 20](../artifacts/tc-decision-sprint/c-moments-held.jsonl) · [Layers 8 and 16](../artifacts/tc-decision-sprint/c-moments-fresh.jsonl)

We then [froze a nine-method comparison](../artifacts/tc-decision-sprint/matched-plan.md) for layers 1 and 22, unused in this sprint. The [capture](../artifacts/tc-decision-sprint/c-matched-capture.json) kept the same checkpoint, prompts, zero-based attention output, positions and first 16 output rows. The layer 12 transport control matched both splits. A [separate integer check](../artifacts/tc-decision-sprint/c-matched-audit.jsonl) certified all 57,344 codes on the four new banks in 27.199 seconds. Its smallest positive slack exceeded $1.10\times10^{-6}$ grid steps. The unblocked dense reference matched its digest. The [matched program](../scripts/replay_tc_c2_matched.py) checked every returned bank, every proposed prefix and the initial packets including overwritten slots. Digest comparison, the extra integer packet replay and recording are outside the method timers.

Each entry is the median of nine single-worker Spark CPU returns after one warm-up. Each method occupies every timing position once. Cyclic rotation does not balance every preceding method. The rightmost column is the median of the four bank medians, computed before display rounding. All times are milliseconds including input scaling, damping, construction, any restart and all repairs. [All samples and ledgers](../artifacts/tc-decision-sprint/c-matched.jsonl)

| Method | Prose 1 | Code 1 | Prose 22 | Code 22 | Median |
| --- | ---: | ---: | ---: | ---: | ---: |
| Unblocked full Gram | 28.800 | 28.838 | 28.830 | 28.826 | 28.828 |
| Blocked full Gram | 24.955 | 24.951 | 24.899 | 24.893 | 24.925 |
| Blocked sample | 19.738 | 19.768 | 19.765 | 19.765 | 19.765 |
| FD16 | 36.488 | 36.250 | 36.172 | 36.748 | 36.369 |
| Adjacent | 26.767 | 26.770 | 26.758 | 26.702 | 26.763 |
| Direct two-form, cap 115 | 31.077 | 31.174 | 31.111 | 31.174 | 31.142 |
| Sample moments without checks | 6.960 | 6.976 | 6.978 | 6.972 | 6.974 |
| Checked moments from first code | 17.220 | 17.246 | 17.268 | 17.264 | 17.255 |
| Checked moments from packet | 25.831 | 25.877 | 25.923 | 25.905 | 25.891 |

The checked paths both reached the last code without rational repair. The repair limit matters. Even one unresolved final column here costs $16\cdot248^2\cdot249=245{,}031{,}936$ units in the solver estimate, above the one-million-unit cap. Such a call would stop without an answer. The [small controls](../artifacts/tc-decision-sprint/c-moments-test.json) exercise the rational path and the budget stop. Outside the two checked paths, exactness here means comparison against the independent integer reference on these inputs. The very fast unchecked control shows why a speed difference across C++ and PyTorch implementations cannot be attributed to the algebra alone.

### What the prefix bought

Each row has 896 codes. The shortest initial prefixes were 1 for FD16 and adjacent, 115 for direct two-form, and 230 for the packet. The other baseline [read charges](tc-packed-prefix.md#reads-and-restart) are unchanged. FD16 and adjacent repeated 4 and 27 previously accepted codes respectively across these four banks. The packed read needs no activations. The sample-space continuation needs them again for both key verification and moment updates.

| Checked path | Retained prefix bytes | Prefix and suffix verifier terms | Suffix key bytes | Logical FP64 activation columns | Activation operand bytes | Continuation ms |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| First code | 16 | 122,375,600 | 1,775,680 | 4,477 | 8,882,368 | 17.079 |
| Packet | 107,188 | 193,033,280 | 1,321,344 | 8,728 | 17,316,352 | 12.918 |

The 230-column path uses 102,215,680 terms in the packet verifier plus 90,817,600 in the suffix verifier. The first-code path saves 70,657,680 terms. It verifies almost the entire suffix but avoids the separate prefix calculation. With the packet, a roughly 4 ms continuation saving did not pay for 12.518 ms median prefix construction. A cached packet can avoid that cost on a second weight bank. For a fair reuse comparison one would also have to let the direct method retain checked sample-space keys and price the extra storage. These single-bank results give no crossover for that comparison.

## Proof and subsequent reuse

The [rational model](../lean/DecisionCertificates/Prefix/Moments.lean) uses $E=\|X\|_F^2$ and $C=50d$. The decomposition
$$
 4E\|k_j\|^2+C\|e_0-2T^\top k_j\|^2=C
$$
follows from the normal equation for the **first column of this suffix**, with $e_0$ the first coordinate vector here. It proves the propagation factor. `sharp_example` uses $X=(10,7,1)$ with $\lambda=1$. On the final step $\|k\|=1/2$ attains the bound. A solver omitting the current column from the suffix would give 1. The [full operator identity](tc-fast-prefix.md#rational-proof-of-the-split-error) covers an arbitrary right-hand direction.

`trial_bound` derives a key-distance bound from its residual, `moment_append` proves the one-column update and `full_eq_moment` identifies the exact score with the unique damped solve. The numerical hypotheses of `Checked` separate the trial residual, observed moment norm, moment error, propagation, center calculation and total error allowance. `contains` derives enclosure. `ChecksFrom` requires those checks only on passing tests reached from an exact prefix. `suffix_certified` proves agreement through the screen's stop and exact completion from every earlier cut. Binary arithmetic, array traversal, time, the cap and the actual fallback implementation sit outside this theorem.

For the reuse comparison we [projected the checked keys](tc-projected-keys.md) during a necessary first request. This avoids the second proposal for a separate packet and allows an equal-budget comparison with retaining the checked keys themselves.


A later [short exact continuation](tc-short-tail.md) handles one or two remaining columns on these shapes using a different budget. Its forced-tie runs measure the cost on the original activations and on a coupled example. The earlier cap and the earlier timings above are unchanged.
