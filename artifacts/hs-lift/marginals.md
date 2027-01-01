# What population counts can reveal on the first signing call

Fix one [packet-only call](../hs-flags/clipping.md#how-large-a-subtotal-suffices) at the initial state with a single flat input, full support and a public bin and layout. Vary the one supplied raw sign Hadamard $A$ at a sufficiently large dyadic order $d$. Consider all tables for which that call is promised.

* With just **one** extra wrong bit, the convex hulls of legal physical replies have a common point. No fixed real affine threshold on the bits can be forced to give opposite answers.
* With $\lfloor N^{3/4}\rfloor$ extra wrong bits there is a common **exact transcript** of subset counts whenever the queried sets split the $N$ bits into at most $\sqrt N/256$ membership classes. This includes adaptive queries up to that bound.

The sets or coefficients may depend on a common prior transcript of raw reads. These conclusions apply to both extensions of any such transcript with the same public call. They obstruct the [two-population test](../hs-flags/identification.md) here. They give no charged algorithm for the flags or for [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

## The physical request

Write the input as $u_j=\sigma_j/\sqrt d$ with public signs $\sigma_j$. In the [initial grid](../hs-cube/lift.md#implementing-the-request-in-the-walk) the offsets vanish, weights $1/(2d)$ are exact, and the rounded multiplier is $V_j=\beta\sigma_j$, with $\beta\sim e^{-4}/\sqrt d$ and $\sqrt d\,\beta\le1$. Thus the Gram is $\beta^2 I$ by column orthogonality. Both [screens](../hs-cube/equations.md#data-for-a-trial) keep every position, the score is zero and the only nonzero test block is
$$
       Ev=\beta A\operatorname{diag}(\sigma)v .
$$
In each trial $F=fI$ with $f=-\lambda'/\omega$. These data and the diagonal require no private information. The [compiler](../hs-actions/dense.md#compiling-linear-constraints) uses at most one original sign per simulated scalar entry.

Use the packet parameters $k=d$, $M=2d$, $h'=2$, $n=4M$, $\ell=\lceil\ln(4n)\rceil$ and
$$
 s_0=\frac{M\mu\delta}{16\ell},\quad W_*=(300\ell)^c,\quad
 P=\lceil 1+D_0+1024W_* M/s_0\rceil,\quad S=P s_0,\quad
 W_N=(100\ln(4N))^c .
$$
Here $c\ge1$ is fixed, $D_0$ counts the [scale and edge registers](../hs-flags/lift.md#one-signed-subtotal-despite-bad-edge-information), and $N=\widetilde O(d)$ is the compiled half-side. The packet is two repetitions of $v$. Keep all $P$ copies. The other main registers store the scales, both edge signs and orders on the full grid, $Fv$, $Ev$ with zero offset and padding, and a free vector taken zero below. Each scale and edge measurement fits the unit box for boxed $v$. The kernel dimension is $d+M$ from $v$ and the free vector. The polynomial gap follows by the same graph correction as in the packet construction, recomputing the registers from these variables. This dimension also suffices for the full leverage bound.

Use the [physical copies and scaling](../hs-actions/flags.md#parameters-and-the-common-construction) throughout. Each main entry and its halvings occur in the tied variables, equal slot pairs and both copies of $u$ in the doubling $((u,0),(0,u))$ of the compiler, where $u$ here denotes the slot array. All unused allowed entries vanish. The internal signals after the chains are below $\tau$ on boxed main data by the prescribed polynomial scaling and inverse-log threshold. Always clear them. On every other copy or halving set the bit exactly at magnitude **at least** $2\tau$, clearing the gray band. This gives formal bits even on draws outside the box. We will use actual witnesses only on feasible draws.

The bin containing $2\mu$ in the [geometric schedule](../hs-actions/dense.md#scored-motion-with-no-wide-output-test) has $|f|\le5/8$. It is promised for every $A$. Indeed for independent fair signs $\varepsilon$ take $v=\sqrt{s_0/M}\,\varepsilon$. The packet copies supply $S$, and the probability of test overflow is at most $2d\exp(-M/(2s_0))<1$. In **any** promised bin, including ones missing the spectrum, the [boxed length bound](../hs-flags/first.md#legal-failure-on-every-promised-bin) gives
$$
 P s_0\le24P M/\max(1,f^2)+36M+1,\qquad
 \max(1,f^2)\le25M/s_0 .
$$
This uses the promise before the length loss. No assertion about replies is needed on unpromised calls.

## Exact common means

Put $a^2=s_0/(MW_N)$ and take $v=a\varepsilon$. The packet copies alone give $S/W_N$ and $\max(1,|f|)a\le5/\sqrt{W_N}$. Only $Ev$ can overflow. Its failure probability satisfies
$$
 p_A\le 2d\exp(-1/(2a^2))=d^{-\omega(1)}
$$
by the sign tail bound and $M/s_0=16\ell/(\mu\delta)$. Every formal bit outside the test register and its copies and chains is a public function of $\varepsilon$. At each test row the unscaled value has law $\beta a\sum_j\varepsilon_j$ for every $A$. Thus the unconditional mean vector $q$ of **all** bits is common.

Condition on feasibility for $A$. Independently of the feasible draw choose at most one index, assigning probability $p_A$ to each $i$ and $1-Np_A$ to no index. On choosing $i$ replace only that bit by a draw from its law on failure for $A$. Omit the replacement if $p_A=0$. Each marginal now has exactly its original mean, and every outcome is legal with at most one error on one common witness. Thus $q$ belongs to every convex hull. Opposite forced values of an affine threshold, with either fixed tie decision, would strictly separate one finite set of replies from the other at that threshold.

## A common transcript of counts

For this claim instead take independent centered Gaussian $v_j$ of variance $2a^2$. The probability that $\|v\|^2<da^2$ is at most $e^{-d/16}$ by the lower tail of a sum of squared normals. Otherwise the repeated packet supplies the required length. The input and residual boxes fail with probability at most $2d e^{-W_N/100}\le d/(2N)$ combined. The $d$ test values are independent centered normals by row orthogonality, each of variance $2a^2d\beta^2\le2a^2$. Their overflow probability is at most $2d e^{-1/(4a^2)}$. Feasibility therefore holds with probability tending to one. Again the formal means are common.

Let $B$ count the slots before doubling, including the ties and all chains. The [two outer Walsh factors](../hs-cube/equations.md#one-raw-sign-hadamard-with-selected-equations) give $N\ge2dB^2$ after doubling. Each public bit depends on at most two input normals. Each input occurs in at most $8B$ such bits, allowing two repetitions, both roles in an edge permutation and two halves per slot. Each test normal occurs in at most $2B$ further bits. There are at most $10dB$ nonconstant bits altogether.

For a class with $q_1$ nonconstant public bits and $q_2$ nonconstant test bits let $Y$ be its set count. The public part has variance at most $4Bq_1$, since each bit shares an input with at most $16B$ bits counting itself, disjoint inputs give independence, and absolute covariance is at most $1/4$. The test part has variance at most $Bq_2/2$ by the same reasoning with independent rows. Between parts use Cauchy–Schwarz, giving $\operatorname{Var}Y\le5B(q_1+q_2)$.

For $C$ classes choose each target to be either floor or ceiling of its common expected count. The expected total absolute discrepancy is at most
$$
 C+\sqrt{C\sum\operatorname{Var}Y}
 \le C+\sqrt{50dB^2 C}\le C+5\sqrt{NC}.
$$
At $C\le\sqrt N/256$ this is below $N^{3/4}/2$ eventually. Markov's inequality gives a feasible draw within the error budget for each $A$. Flip exactly the discrepancy in each class. These are simultaneous counts on one legal reply per table.

For adaptive subsets start with a rounded total. At each query split the current classes by membership, rounding the two child expectations to sum to the chosen parent integer. This is possible since the expectations add. Reply with the sum over the included children. The final partition proof realizes the whole path, including each earlier count. In particular any $\lfloor(\log_2 N)/2\rfloor-8$ adaptive subset counts admit such a common path. Arbitrary other access to the flags between queries is outside this argument.

## A boundary

Common means alone need not imply a common word. The sets $\{00,11\}$ and $\{01,10\}$ both average to $(1/2,1/2)$ and are disjoint. Even on our sign draws there is real dependence. At order four, conditioned on a raw row sum of magnitude four, the signs agree with that row up to reversal. A cancellation edge between its first two positions then reveals their row-sign product. Negating the first column reverses the product without changing the row-sum law. This illustrates the dependence before errors. The [quadratic argument](quadratic.md) addresses it for joint moments on the full call.
