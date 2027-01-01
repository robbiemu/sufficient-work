# Recovering row sums with unmarked errors

Suppose every supplied raw sign Hadamard admits a deterministic row-sum computation in charged near-linear work, except that it can give **arbitrary wrong answers on a polylogarithmic number of rows**. The bad rows can be unmarked and change adversarially on every call. Then exact row sums and all polynomially bounded integer products are possible in charged near-linear work. This includes determining which outputs were wrong.

The same equivalence holds in scalar probes alone, or using just calls to noisy products at sufficiently large orders in the oracle version below. A noisy routine on *one* fixed orientation with no access to its transpose does not meet the premise. In the universal row-sum problem, transposition and column signing are free to specify and cost one original cell per simulated read.

The argument relies on the complete product vector. A bound on the largest errors, a peak oracle or a circuit for the supplied table is unnecessary. Compare [rowwise prediction](../hs-cube/syndrome.md), where the errors were in the entries of a predictor with a supplied circuit. Here the errors are in the product and no consistent predictor across requests is needed.

## A correction step

Let $A$ be a raw sign Hadamard of order $n$. Allow products by $A$ and $A^\top$ on polynomially bounded integer inputs, each with at most $t\ge1$ wrong coordinates. Use any known common upper bound $t$. On integer responses clamp to the true magnitude bound and round by comparisons when needed. All exact entries survive. Keep the original predictions too if the original wrong sites are wanted. We assume $n\ge32t^2$. Otherwise a scan costs at most $32nt^2$.

Given an integer $x$ with $\|x\|_\infty\le B$, $B\ge1$, get an integer prediction $p$ of $Ax$ this way, bounded by $nB$. Keep the error
$$
 e=p-Ax,\qquad M=\|e\|_\infty,\quad L=\|e\|_1\le tM
$$
implicit. All subsequent iterations will preserve its support or shrink it. Query a noisy transpose product on $p$ and subtract $nx$. This gives $q$ equal to
$$
 r=A^\top p-nx=A^\top e
$$
outside $t$ entries, with $\|r\|_\infty\le L$. This cancellation is the main use of orthogonality.

Clip $q$ symmetrically at the $(t+1)$-st largest entry magnitude $U\le L$, writing $z$ for the result. No assumption on the distribution of $r$ is needed. We have
$$
 \|z-r\|_1\le t(L+U)+t(L-U)=2tL.
$$
The first term covers corruptions. At most $t$ clean magnitudes are strictly above $U$, giving the second.

For a small group $I$ of row indices, query the noisy transpose on $1_I$ and clip at $|I|$, obtaining $w$. Then $\|w-A^\top1_I\|_1\le2t|I|$. It follows that
$$
 \left|\frac{z^\top w}{n}-\sum_{i\in I}e_i\right|
 \le\frac{2t(L+U)|I|}{n}
 \le\frac{4t^2 M|I|}{n}.
 \tag{1}
$$
Indeed $r^\top A^\top1_I=ne^\top1_I$. Pair $z-r$ with $A^\top 1_I$ and $w-A^\top1_I$ with $z$. In particular $|I|\le n/(16t^2)$ gives error at most $M/4$ even if every call is corrupted differently.

### Locating the error

Number the rows from zero. Use all residue groups for each of $2t\lceil\log_2 n\rceil+1$ distinct primes greater than $32t^2$. Each group has size at most $n/(32t^2)+1\le n/(16t^2)$. For every index $i$, strictly more than half the primes separate it from every other member of $\operatorname{supp}e$. Indeed each nonzero difference has at most $\log_2 n$ distinct prime factors. This works at clean indices too. Thus the median $m_i$ of (1)'s estimates for groups containing $i$ satisfies
$$
 \|m-e\|_\infty\le M/4.
$$
One may use $2t\lfloor\log_{p_{\min}}(n-1)\rfloor+1$ primes instead when the smallest one is $p_{\min}$.

For a single repair, $U=0$ already implies $M=0$ by (1) and the median bound. Indeed then every estimate vanishes. More generally if $F=\max_i |m_i|$ is zero then $M=0$. Otherwise read an actual row attaining $F$ and correct that output. Indeed $3M/4\le F\le5M/4$ and the chosen error has magnitude at least $M/2$. It need not be a largest error. Repeat at most $t$ times.

For a simultaneous repair **without scalar reads**, change every $p_i$ with $|m_i|>F/2$ by subtracting the nearest integer to $m_i$, then clamp to $[-nB,nB]$. Clean indices never change. The errors at unchanged indices are at most $F/2+M/4\le7M/8$. At a changed index the new error is at most $2|m_i-e_i|\le M/2$ because $e_i$ is itself integral and clamping cannot hurt. Thus $M$ contracts by $7/8$ on every nonzero iteration. It starts at most $2nB$ and is integral, so $O(\log(2nB))$ iterations suffice. No test of numerical equality on noisy real answers is needed.

The primes and number of groups cost $\mathrm{poly}(t,\log n)$. For example take $R=32t^2+2t\lceil\log_2 n\rceil+2$ and sieve through $4R^2$. For $a=2R^2$, each prime contributes at most $2a$ to $\binom{2a}{a}$, since each prime power up to $2a$ contributes at most one to the valuation by subtracting the factorial sums. Thus $(2a)^{\pi(2a)}\ge 2^{2a}/(2a+1)$ gives more than $R$ primes. We only need ordinary polynomial-size indices and numbers. Each round costs $\mathrm{poly}(t,\log n)$ oracle calls and $n\,\mathrm{poly}(t,\log n)$ other work for polynomial $B$, including sorting, group generation and dot products. Group answers could be reused. Only the call on $p$ changes after the initial prediction.

## From row sums, or a freely chosen action

Take the family of **all** order-$n$ raw sign Hadamards. Here are equivalent deterministic near-linear requirements, in either charged work or probes.

1. Exact bounded-integer products for polynomial input bounds.
2. Row sums with $\mathrm{polylog}(2n)$ unmarked exceptions.
3. For every prescribed nonempty dyadic-size support $S$, choose any $v$ supported there with $\|v\|_\infty\le1$ and $\|v\|^2\ge\rho |S|$. Return an estimate of $Av$ within $1/(4T)$ in raw units except at $\mathrm{polylog}(2n)$ unmarked coordinates. Here $1/\rho$ is polylogarithmic and $T$ is the [rounding budget](../hs-structure/motion-products.md#rounding-with-an-arbitrary-source-of-motion).

The first supplies both others directly, taking $v=1_S$. For clarity, at unrestricted dyadic orders **repetition alone** also converts the second to exact row sums. Tensor $A$ with a raw Walsh of order $r=4^a$ and sign the extra columns by paired-bit signs on $2a$ bits. The extra signed row sums all have magnitude $\sqrt r$, with known signs. Every original output has $r$ copies after rescaling, so choose polylogarithmic $r>2t(nr)$ and take their median. The correction step is useful for a different reason. It stays at the **same order on the same table**, including a fixed pair of product oracles without scalar access. It applies even if there is no oracle at orders $nr$.

For that same-order approach to the second, multiply a sign vector by column signing. Differences with the all-ones product give indicator products, hence $O(\log n)$ calls give products of bounded integers. Transpose as needed. Taking the union of the bad coordinates in these calls still gives a polylogarithmic $t$. Apply the correction step with that budget. For input bound $B$ it uses transpose inputs of magnitude at most $nB$, so the simulation has no recursive increase of the exponent.

From the third, first run [fractional rounding and parity removal](../hs-structure/motion-products.md#rounding-with-an-arbitrary-source-of-motion). The signs and supports in that construction depend only on the returned directions and the integer input. The image is used in the final arithmetic. At each parity level a signed indicator is within $\ell_1$ distance $1/16$ of a combination of at most $T$ chosen directions with coefficients of magnitude at most $1/2$. Away from the union of bad entries at this level the corresponding image estimate therefore has error at most $1/16+1/8<1/2$. Clamp before integer rounding and perform the bounded residue reconstruction as there. Assign an arbitrary default if a bad residue has no bounded representative. After $O(\log n)$ levels with polynomial inputs, outside a union of only polylogarithmically many bad entries the result is exact. Apply the same correction step. Everything applies also to $A^\top$. The converse and the reductions account for all adaptive calls, setup, original reads and arithmetic in the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement).

In particular this weakens the image part of the problem without relying on a fast circuit or learning a template. It does not supply the initial routine. A super-near-linear scalar-probe lower bound even for the second task would give a negative answer to [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) by [amplification](../h-geometry/amplification.md). Exact products alone are only a necessary probe consequence there.

## A small example

At order 64 take raw Walsh with $x=\mathbf 1$. Change output 3 of the exact product from 0 to 10. Then $r$ is ten times row 3. A noisy transpose can put any value at one position, yet $U=10$. Take the first group containing 3 to be $\{3,40\}$ modulo 37. Its true indicator product has entries of magnitude zero or two. Even with one more wrong entry, (1) bounds the group error by $80/64$. A second prime 41 and a third 43 guarantee a strict majority separating every index from 3. The correction needs no knowledge of the true Walsh layout.

## A sharp product-only threshold

There is a second proof that gives a sharp boundary. Allow at most $u$ errors per forward call and $v$ per transpose call, both positive integers. If
$$
                          4uv<n ,
$$
exact recovery requires no scalar reads and uses $\mathrm{poly}(u,v,\log n)$ calls and $n\,\mathrm{poly}(u,v,\log n)$ additional work. In particular this is a near-linear algorithm in the noisy oracle model at polylogarithmic error budgets. At the endpoint the guarantee fails on dyadic rectangles even with unlimited product calls. This is a worst-case statement over tables.

Start with a clamped and integer-rounded forward prediction $p$ as before. It has at most $u$ erroneous entries. Keep a positive integer bound $C$ on $M$, initially $2nB$ with integer $B$. Use the same prime construction with $u$ in the collision count, now taking primes larger than $32uv$. Each group of size $g$ has
$$
   g\le g_*=\max(1,\lfloor n/(8uv)\rfloor).
$$
For $n<32uv$ the groups are singletons. Otherwise $\lceil n/(32uv)\rceil\le n/(8uv)$. Ignore empty groups.

For each group $I$, call the transpose on
$$
                   (2g+1)p+1_I .
$$
Round and clamp the replies within the obvious polynomial bound. Write each integer answer as $(2g+1)a_j+b_j$ with $-g\le b_j\le g$. On **the same clean entries** we have $a_j=(A^\top p)_j$ and $b_j=(A^\top1_I)_j$. The estimate
$$
 \frac1n\sum_j \operatorname{clip}_{uCg}\big((a_j-nx_j)b_j\big)
$$
is within $\delta=2uvCg_*/n$ of $\sum_{i\in I}e_i$. Indeed the clean terms are exact since the true factors obey $|(A^\top e)_j|\le uC$ and $|(A^\top1_I)_j|\le g$. Each of at most $v$ substitutions costs at most $2uCg$ in the numerator. Taking medians gives $|m_i-e_i|\le\delta$ as before.

Simultaneously subtract
$$
      \operatorname{sgn}(m_i)\max\big(0,\lceil |m_i|-\delta\rceil\big)
$$
from $p_i$. When this is nonzero the sign is correct, and integrality of $e_i$ prevents overshooting. The remaining error is at most $2\delta$, including when the correction is zero. No clean index changes. Set $C\leftarrow\lfloor 2\delta\rfloor$. All quotient and rounding operations, including these floors, can use comparisons and binary search in polynomial ranges.

If $n\ge8uv$ the new bound is at most $C/2$. Otherwise it is at most $4uvC/n$ with $n/(n-4uv)\le 1+4uv$. After $O((1+uv)\log(2nB))$ rounds the bound is zero. The prime count proof applies with $32uv$ in place of $32t^2$. The largest new input is at most $(2n+1)nB+1$ in magnitude.

### Endpoint

For dyadic $2u,2v$ and $n=(2u)(2v)$ take a raw Walsh on pairs. Use the rows whose first coordinate is zero and columns whose second coordinate is zero, with $2u$ rows and $2v$ columns in this rectangle. Flip the whole rectangle. It is all positive. The changed rows retain their mutual inner products. Each unchanged row sums to zero on the flipped columns by orthogonality in the first factor. Both tables are Hadamard and their row sums differ. Return the first table's product on half the affected indices and the second's on the rest, independently in each orientation. This one answer rule meets both promises for either hidden matrix. For general dyadic $n$ the same obstruction holds whenever both budgets cover half the respective sides of any such nontrivial dyadic rectangle of area $n$. No scalar-entry lower bound follows.
