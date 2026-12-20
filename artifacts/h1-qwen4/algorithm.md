# What runs when the table arrives as entries?

[H1](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) asks for one deterministic sign per input position. The theorem in the [third edition](../../drafts/shared-signs-from-a-table-or-circuit-v3.tex) covers any supplied sign table in $\widetilde O(d^2+md)$ exact-real operations, including setup. The bound meets the requested time when $m\ge d$. Its guaranteed schedule is much too long to run. The experiment uses the paper's **final certificate** as an early exit and supplies that exit with a small, deterministic search. This section gives the algorithm, its proof obligations and the point at which the implemented fallback and the theorem differ.

## Pay for the failing rows

Let $A$ denote the actual array of signs, with $H=A/\sqrt d$. Keep the full bank size $m$ when computing $\lambda=\sqrt{2\log(4md)}$, $Q=\lceil32d(1+\lambda)\rceil$ and the integer rows $r_i$ from the [coordinate rule](fallback.md). Let $b=\lceil m/d\rceil$.

1. Start with all pluses and an empty list of protected input vectors. In the [second experiment](followup.md) start with $b$ specified activation rows and choose signs by the same integer rule used for repairs.
2. Compute $Z_{ip}=\sum_j A_{pj}s_j r_{ij}$ for every input and output. Accept if $\max_p |Z_{ip}|+d\le\lfloor Q\lambda\rfloor$ for every $i$. This is the degree-one request in the scan paper with one block. Each normalized coordinate was rounded toward zero with error at most $1/Q$. Therefore acceptance proves $\|H\operatorname{diag}(s)x_i\|_\infty \le \lambda\|x_i\|_2/\sqrt d$ on the **original** vectors. Zero vectors require no division. Failure of the sufficient check can be conservative.
3. After a failed check, append up to $b$ failing **input vectors** in bank order. Recompute signs on the whole protected list. Try at most three such repairs and check the full bank after each one. Never infer success on omitted vectors from the smaller computation.
4. If the fourth check fails, the executable runs the [integer coordinate rule](fallback.md) on the full bank and checks again. The theoretical variant invokes the scan theorem here.

For any protected set $I$, the weight bound in the coordinate proof uses $2|I|d$ in place of $2md$. This can only decrease the upper bound on the peak at the **same** $Q,\beta,\lambda$. Thus every protected vector passes the sufficient test. The list always grows on a failed round. The finite implementation also checks this invariant. The width-512 schedule uses at most $4b$ protected rows in any one early call. The same counting argument holds at general widths.

**Consequences.** An early exit is a certified decision about every supplied vector, even if the candidate was proposed using very little data. Neither the proposer nor the verifier needs a Walsh circuit, a group action or any promise about the differences between tables. Orthogonality enters when preserving products. If $R=H\operatorname{diag}(s)$ and $H^\top H=I$, then $(Rx)^\top (Rw)=x^\top w$. A sign table with one broken cell still admits a peak certificate and can fail this identity. The experiment verifies the product premise separately.

## One packed query

For degree one no products of packed sums are needed. Use the elementary radix specialization below in place of the paper's general polynomial remainder engine. Let $L$ be a power of two strictly larger than $2dQ$ and put

$$
C_j=\sum_{p=0}^{d-1} A_{pj}L^p,\qquad
P_i=\frac L2\sum_{p=0}^{d-1}L^p+\sum_{j=1}^d s_j r_{ij} C_j.
$$

Every digit of $P_i$ is $L/2+Z_{ip}$, lying strictly between zero and $L$. The bias prevents carries and borrows between final digits. Negative intermediate integers are permitted. For example, take rows $(1,1)$ and $(-1,1)$, signed numerators $(3,-2)$, $Q=4$ and $L=32$. The packed columns are $-31$ and $33$. The biased sum is $528-93-66=369$. The two digits are 17 and 11. Removing 16 gives 1 and $-5$, exactly the two signed sums.

**What a digit costs.** In the paper's model build $1,2,4,\ldots,L^d$ by doubling and the columns by $O(d^2)$ additions and subtractions of the appropriate powers. For each input form the signed sum using $d$ scalar multiplications and additions. Walk through the powers of two in descending order, testing and subtracting if possible. This recovers all digits in $O(d\log L)$ comparisons and subtractions per input. It uses no unit-cost floor, encoded lookup or bit extraction. For general dimensions choose the smallest admissible power of two. A packed value needs $O(d\log(dQ))$ bits. This direct layout is useful on large banks. For smaller banks it may use longer registers than the paper's table construction.

Reading the table, normalizing the bank, computing and rounding the scale, building the columns and running a constant number of checks costs $\widetilde O(d^2+md)$ in all. Bounded integer choices in the [coordinate rule](fallback.md) can be found by comparisons in polylogarithmic work. For general dimensions choose a power-of-two denominator greater than $16(1+\lambda)$ for the downward rounding of $\beta$. Each repair processes $O(b)$ vectors and costs $\widetilde O(bd^2)=\widetilde O(d^2+md)$. A mask accepted by this point has the desired selection cost when $m\ge d$. Scoring a dense matrix product or testing orthogonality is outside this selection bound. The problem supplies a promised Hadamard, and peak selection only needs signs.

The [implementation](select_mask.py) specializes to $1\le d\le512$, $1\le m\le16384$, $L=2^{32}$ and CPU binary32 inputs. It uses GMP integers and pays for encoding, all operations on the limbs, and decoding back to words. At width 512 the packed result holds **16,384 bits**. A scalar times that register is real work on a CPU. Conventional dense evaluation via a binary64 matrix product is exact on these small integers, since every absolute partial sum is at most $dQ<2^{31}$. This is a useful control for machine time.

## From binary32 to exact integers

In the arithmetic model the log and square root are available directly. For the recorded runs, the code instead bounds the log by rationals. Write $4md=2^k a$ for $1\le a<2$. For $x=2$ and $x=a$ use $v=(x-1)/(x+1)\in[0,1/3]$. After $n$ terms of $2\sum_{j\ge0}v^{2j+1}/(2j+1)$ the missing tail lies between zero and $2v^{2n+1}/((2n+1)(1-v^2))$. Double $n$ until integer square roots agree on all three scaled floors at both endpoints and the bound on $\lambda^2-\beta^2$ holds. The lower endpoint for $\lambda^2$ is strict because $k>0$. The ceiling used in $Q$ is the agreed floor plus one. These intervals eventually separate the integer thresholds since $\log(4md)$ is irrational. Here $\lambda<6$, so rounding down to a multiple of $1/4096$ leaves ample slack.

For an ordinary nonzero binary32 row, widening, squaring and multiplying an input by $Q\le2^{20}$ are exact in binary64. Assume round-to-nearest binary64 with correctly rounded basic operations. A sum of at most 512 nonnegative squares has relative error bounded by $511u/(1-511u)$, where $u=2^{-53}$. No nonzero ordinary intermediate comes close to overflow or underflow in binary64. Even allowing $1024u$ relative error after the square root and division gives absolute error at most $2^{-23}$ on a normalized coordinate scaled by $Q$. The code uses the wider $2^{-20}$ guard around integers. Outside it, truncation agrees with exact arithmetic.

For a whole row with a near tie at a nonzero computed value, or with **any** binary32 subnormal input, read the raw bit patterns and write $x_j=n_j2^{-149}$. The magnitude of the required numerator is

$$
\operatorname{isqrt}\!\left(\left\lfloor\frac{Q^2n_j^2}{\sum_\ell n_\ell^2}\right\rfloor\right).
$$

Apply the original sign. A zero row stays zero. Checking the bits matters on systems that flush subnormals to zero. The separate [bank replay](check_banks.py) computes the rounded inputs independently. The [control cases](controls.py) exercise exact ties, the smallest subnormal, zero rows and nonstandard memory order.

## The wider and binary64 cases

[The benchmark](benchmark.md) keeps the authors' binary64 inputs and reaches order 1,024. The second Qwen product has order 2,048. For these, [wide.py](wide.py) requires $1\le m\le8193$, $1\le d\le2048$ and nonzero magnitudes between $2^{-400}$ and $2^{400}$. It checks $3\lceil m/d\rceil\le16$ up front to bound the number of protected rows. It checks the three integer scales using 28 terms and rejects uncertain bounds. At the largest geometry $\lambda=6.003657\ldots$, so the small-width shortcut $\lambda<6$ no longer applies. The explicit squared difference for $\beta=24590/4096$ is below $1/8$.

These exponent limits keep nonzero products, squares, sums and normalized entries in the normal binary64 range. Counting rounded multiplications as well, the standard sum-of-squares bound is $2048u/(1-2048u)$. Allowing $4096u$ through multiplication by $Q$, the root and division gives absolute error at most $2^{-21}$ when $Q\le2^{20}$. This is inside the $2^{-18}$ guard. For an ambiguous row take the greatest denominator of the exact binary fractions, scale them all to integers and apply the integer rule above. The [independent replay](check_wide.py) uses exact integer normalization on **every** row and encloses original maxima with rational comparisons.

Here $B\le32768$ and the protected weight sum is at most $2\cdot16\cdot2048(32768+2048)<2^{32}$. Partial scores are below $2^{47}$ in magnitude and update numerators below $2^{48}$. The coefficient calculation uses Python integers. A width-2,048 packed query uses 65,536 bits per final word. This harness reports a failed fourth check explicitly and has no full-bank fallback.

## An exit that cannot be guaranteed

For the all-positive start fix $m,d$ with $4b\le m$ and $\sqrt d>\lambda$. Start with $s^{(0)}=\mathbf 1$. For each $j=0,1,2,3$ put $b$ copies of $A_{0,:}\odot s^{(j)}$ in the next rows. Obtain the next candidate from the preceding groups including the one just added. Fill any remaining rows with zeros. This defines one fixed bank before running the algorithm.
Each new group has peak $\sqrt d$ in units of its original root mean square for its targeted mask. It must fail. All previous groups are protected. Later groups cannot displace the first $b$ failures. Consequently the initial check and all three repairs fail. At $m=d=128$ the [recorded example](evidence/controls.json) forces exactly these four failures, then a successful full coordinate call.

This construction separates the implementation's worst-case $O(md^2)$ coordinate fallback from the certified short path. Replacing just that fallback by the paper's walk gives the stated worst-case exact-real bound. The walk was never needed on the measured banks and was **not implemented or timed**. The new proposer, packing specialization and finite-precision handling have written checks and computational replays. The existing Lean formalization covers the paper's theorem.
