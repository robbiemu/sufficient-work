# Certifying packed rounding coefficients with two matrix products

The [replay](../scripts/replay_tc_c2_fast.py) replaces the per-column integer construction in the [packed prefix](../scripts/replay_tc_c2_packed.py) by a batched trial and a [fixed-order binary64 check](../scripts/tc_prefix.cpp). The check covers the stored coefficients under the arithmetic assumptions below. It makes no accuracy assumption on the trial solve. The suffix restart remains an FP64 calculation whose **observed** codes must match the separate [full-input integer audit](tc-rounding-audit.md).

## What the verifier bounds

Use the [fixed grid and damping](../artifacts/tc-decision-sprint/plan.md), $\lambda=\|X\|_F^2/(50d)>0$, with $X$ of shape $n\times d$. At zero-based step $j$ write $X=[F\ T]$ with $T$ starting at $x_j$, and set $H=\lambda I+TT^\top$. By the [conditional solve identity](tc-rounding-audit.md), the scalar to round is $w_j+g^\top f$ for previous grid residuals $f_i=q_i-w_i$ and

$$g=-F^\top H^{-1}x_j.$$

For a proposed key $y$ compute $z=\operatorname{fl}(X^\top y)$ and $r=\operatorname{fl}(x_j-\widehat\lambda y-Tz_T)$. Across the $K$ trials these are two products, $X^\top Y$ followed by $X$ times the result with entries above the diagonal zeroed in each retained column. The first unrepresentable column and the remaining columns may be only partly masked. No such output contributes to a retained record. Let $\delta=z-X^\top y$, $s=x_j-\lambda y-Tz_T$. Then

$$g+z_F=\delta_F-F^\top H^{-1}s-F^\top H^{-1}T\delta_T.$$

The singular values of $H^{-1}T$ are $\sigma/(\lambda+\sigma^2)\le1/(2\sqrt\lambda)$. This keeps the tail dot errors from paying the larger factor $\|T\|_F/\lambda$. Take $A\ge\|X\|_F$, $0<L\le\lambda$, $\|\delta\|\le D_z$ and $\|s-r\|\le D_r$. All vector norms are Euclidean. The packed integer vector $t$ and unit $U=2^{27}$ therefore satisfy

$$
\|t-Ug\|\le
\|t+Uz_F\|+U\left[
\left(1+\frac{A}{2\sqrt L}\right)D_z+
\frac A L(\|r\|+D_r)\right].
$$

Store the ceiling of an upper bound on the right as $e$. The verifier truncates the summary **before** the first record that cannot fit signed 32-bit coefficients or an unsigned 64-bit radius.

**Where the trial comes from.** Let $P$ denote the first $K$ columns in reverse order, $B$ the rest and $M=\lambda I+BB^\top$. Form $V=M^{-1}P$ and $CC^\top=I+P^\top V$ with $C$ lower triangular. Column $h$ of $VC^{-\top}$ divided by $C_{hh}$ is the corresponding suffix key in real arithmetic. Indeed, restricting to the first $h$ reversed columns (one-based), $C_h^{-1}e_h=e_h/C_{hh}$ and $V_h(I+P_h^\top V_h)^{-1}=(M+P_hP_h^\top)^{-1}P_h$. Reverse the columns back. This explains the proposal even though its floating-point error plays no role in acceptance.

## Arithmetic assumptions and checks

Require IEEE binary64 round to nearest, correctly rounded basic operations and square root, adjacent-value `nextafter` and the source operation order without reassociation or contraction. The provided flags and rounding-mode check are part of the model. The C++ products tile independent outputs and reduce each dot in increasing index order. Library matrix products occur only in the proposal and FP64 baseline work.

Write $u=2^{-53}$. A term traversing at most $p$ rounding operations acquires relative perturbation at most $\gamma_p=pu/(1-pu)$ by expanding the product of its rounding factors. Sum absolute term bounds even when the result cancels. The verifier recomputes the squared activation norm with one sum per row, then a sum over rows and division by $50d$. With $p=n+d+2\le2050$, the damping error relative to the **computed** value is at most $\gamma_p/(1-\gamma_p)\le2pu$. Take $\Delta=2pu\widehat\lambda$ and $L=\widehat\lambda-\Delta$, rounded outward. For the two products use

$$
\begin{aligned}
D_z&=2(n+1)u\,A\|y\|,\\
D_r&=2(d+3)u\,(\|x_j\|+\widehat\lambda\|y\|+A\|z_T\|)+\Delta\|y\|.
\end{aligned}
$$

These follow from the path lengths, $\gamma_h\le2hu$ here and $\||X|\,|v|\|\le\|X\|_F\|v\|$ for conforming $v$, also for the transpose. $D_r$ uses the computed $z_T$ so its error is charged only through $\delta$. The squared norm reductions have depth at most 2050. Multiplication by $1+2^{-40}$ before taking their square roots covers downward error since $(1-\gamma_{2050})(1+2^{-40})>1$. For packing, $t$ is nearest to $-Uz_F$ and each difference $t_i+Uz_i$ is exact by Sterbenz's lemma or $t_i=0$. The scalar bounds round nonnegative operations up one representable step, preserving zero. The lower damping and its square root round down.

**Range check.** Dimensions are at most 1024. The wrapper widens normal binary32 inputs and zeros exactly. Nonzero verifier inputs must have magnitudes in $[2^{-60},2^{60}]$ for $X$ and $[2^{-80},2^{80}]$ for $Y$. Thus their binary64 lattices have steps $2^{-112}$ and $2^{-132}$ or coarser. The computed $\widehat\lambda$ lies between $2^{-137}$ and $2^{141}$, so its step is at least $2^{-189}$. Products and sums for $z$ are multiples of $2^{-244}$ and those for $r$ of $2^{-356}$, including after rounding. Hence even the smallest nonzero residual square is at least $2^{-712}$. Upper bounds on $|z_i|,|r_i|$ are $2^{151},2^{224}$, respectively. The squared sums stay below $2^{460}$. In the scalar bounds $A/L<2^{210}$, nonzero norms are at least $2^{-356}$, and nonzero intermediates stay between $2^{-800}$ and $2^{500}$. Unsupported verifier inputs stop the replay.

## Integer decision and boundary

The little-endian header is four unsigned 32-bit fields for $d$, stored width, fractional bits and total bytes. Each following record $j=1,\ldots,K-1$ contains $j$ coefficients followed by $e$, without padding. The state is trusted as the verifier's output. For raw weights expressed as integers $b_i$ on a common dyadic lattice, put $W=\max_i|b_i|$ or 1 for a zero row. Define $a_i=Wq_i-3b_i$, $c=3Ub_j+t^\top a$ and $N=UW$. By Cauchy–Schwarz the true scalar differs from $c/N$ by at most $e\|a\|/N$. For the nearest even-tie code clipped to $[-3,3]$, let $g_0$ be the distance from $2c$ to the nearest finite boundary in units where the boundaries are $(2q\pm1)N$. Accept when $g_0>0$ and $g_0^2>4e^2\|a\|^2$. The first code uses direct rounding, including ties. Induction preserves an exact prefix through the last accepted cell.

The native reader requires the weight tensor to be the exact widening of the same raw matrix used on retry. The replay constructs both from a single input. It scales the row peak into $[2^{33},2^{34})$ by a power of two unless zero. It checks integer representability for the peak and every used entry. Then $|a_i|<2^{37}$, $\|a\|^2<2^{84}$ and $|c|<2^{79}$. For $e\le2^{20}$ the squared test's right side is below $2^{126}$. A gap of at least $2^{63}$ passes immediately. Smaller gaps square safely in signed 128-bit arithmetic. Unsupported scales or radii trigger a full retry with the original unbounded Python integers.

For $X=(1,1,0)$ and raw weights $(1/4,3/8,3)$, the first code is 0. The exact second scalar is $189/304$. A binary64 proposal of $75/76$ gives $(t,e)=(-132451705,1)$ and certifies code 1. A zero proposal gives $(0,14235939844)$ and stops after the first code, even though the unchecked center would round to 0. With $X=I_3$ and weights $(1/2,3/2,3)$ the direct tie gives 0 and the strict test abstains at the second tie.

## Cost and reproduction

The trial costs $O(n^2(d-K)+n^3+n^2K+nK^2+K^3)$ operations. Verification uses $2ndK$ dot terms plus $O(nd+nK+dK)$ scans and $O(K^2)$ packing, with two workspace matrices of $8K(n+d)$ bytes combined, an 8192-byte loss array and the output buffer. Trial factors, resident inputs, a transient copy of the packed bytes and restart workspace cost extra. At $K=230$ with no storage truncation the retained state is 107,188 bytes. The native screen revisits records per row, using $O(m(d+K^2))$ work including output initialization and the row peak scans and at most $16+m(107188-16)$ logical summary bytes at that cap for $m$ rows without retry. Receipts separate distinct bytes and repeated reads.

Under the [logical operand convention](tc-directional-prefix.md), common preparation reads $d$ activation columns, trial $2d$, verification at most $3d+K-1$, and shared restart $3(d-p)+p$ if needed at shortest prefix $p$. Screening reads no activations. It scans each weight row for its peak, then revisits entries through the first failed test or stored cap. Restart recomputes $d-p$ codes per incomplete row, including any successes past $p$. The clock starts with resident inputs before scaling and damping, includes all construction, screening, retries and shared FP64 restart, and ends with the int8 bank. Compilation, loading, input validation and widening, hashing, warm-up replay of the Python screen and the full integer audit are separate. This is an exploratory follow-up to the [packed protocol](../artifacts/tc-decision-sprint/packed-plan.md).

~~~sh
c++ -std=c++17 -O3 -fPIC -shared -fno-fast-math -ffp-contract=off \
  scripts/tc_prefix.cpp -o "$SCRATCH/tc_prefix.so"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B scripts/replay_tc_c2_fast.py \
  --lib "$SCRATCH/tc_prefix.so" --self-test
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B scripts/replay_tc_c2_fast.py \
  --lib "$SCRATCH/tc_prefix.so" --k 230 --repeats 3 \
  --trace "$DEV/calibration_in_p0.npz" "$DEV/calibration_shift_p0.npz" \
  --audit artifacts/tc-decision-sprint/c-dev-audit.jsonl
~~~

The synthetic self-test compares coefficient vectors and conditional intervals against [rational feature-space solves](../scripts/exact_tc_c2_schur.py). The trace command requires matching input and output digests from a complete pinned audit. The next question is how much of the two products can be avoided while retaining a useful residual bound.

## Rational proof of the split error

The [Lean check](../lean/DecisionCertificates/Prefix/Split.lean) derives the operator bound without an SVD. Write $E=\|X\|_F^2$, $C=50d$ and $B=EI+CTT^\top$. For **any** vector $q$ and $Bk=CTq$, pairing with $k$ gives
$$
 4E\|k\|^2+C\|q-2T^\top k\|^2=C\|q\|^2.
$$
Dropping the last square controls the action on the tail error $q=z_T-T^\top y$. The bound for a single suffix column is a special case. `split_trial_bound` combines this estimate with the computed-tail residual bound. `split_valid` adds the frozen dot and integer packing allowances to give the stored coefficient condition. Its hypotheses are inequalities on the actual numerical errors. The operation order, lattice argument and outward scalar bounds above remain separate obligations.

Both products need checks. For $X=(1,1,0)$ and the trial $y=0$, a spurious $z_T=(1,0)$ makes $s=0$ although $\|z_T-T^\top y\|^2=1$. A zero slope and zero radius then return $[0,0]$ in the earlier example instead of $[0,1]$. `unchecked_tail` verifies this adversarial rational example. It illustrates what an omitted hypothesis permits.
