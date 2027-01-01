# A mask-only lower bound on one prescribed half

For every sufficiently large power of two $d$ and **any prescribed set of $d/2$ coordinates**, a deterministic [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) selector for its indicator must make
$$
 \Omega\big(d(\log d)^{3/2}\big)
$$
scalar sign probes in the worst case. Only the mask is requested. Setup is charged, all probes may be adaptive, and all computation between them is free. The promise can be limited to the explicit compositions below, with the public factors and all partitions disclosed. In particular a first proof for exact *unsigned* products is unnecessary for this conclusion.

The [previous adaptive argument](../kh-sprint-2026-12-19/h1/adaptive.md) gave $\Omega(d\log d)$ on a positive ramp. The [fixed-batch obstruction](../kh-sprint-2026-12-19/h1/hidden.md) gives stronger exponents with a fixed limit on the number of batches. Our exponent improves the former with unrestricted adaptivity. Like that result it still permits the near-linear time asked for in HS.

## The interface to the signed-product proof

An order-$t$ signed task returns **both** a choice of signs on a prescribed support (zero elsewhere) and their exact raw Hadamard product. We first prove the lower bound for this task with a half support. The [direct sum](amplification.md#the-direct-sum) will then require this much information inside most blocks of a mask-only problem.

Here is the precise part of the [signed-product argument](signed-lower.md) used below. Take a sufficiently large power of two $T$, let $k=\lfloor\sqrt{(\log_2 T)/4}\rfloor$, $r=k$, $n=4^k$, $h=(\log_2 n)^2$ and $M=T/n$. The two parties have independent private choices in each of $r$ pairs of stages. The per-line alphabet size is $K=\lfloor 2^{\rho n h}\rfloor$ for a sufficiently small constant $0<\rho\le10^{-6}$. A **baseline** is one complete pair of private inputs. All baselines in this proof have equal probability.

* For a fixed baseline there are at most $rK^{2M}$ linear tests on the input vector of length $T$. A test fails if the vector belongs to its kernel. Each has real rank at least $T/2500$. Good means that all tests pass. The list can depend on the baseline. It is independent of the vector.
* On a rectangle of private inputs where one fixed vector has a constant product, the fraction of the entire baseline space lying in that rectangle **and good for that vector** is at most $2^{-cTrh}$ for some absolute $c>0$. The proof counts choices from Alice's suffixes and Bob's prefixes. It also works with $W$ independent copies, requiring goodness on a fixed set of $l$ copies and constant products there, giving $2^{-c l Trh}$.

For clarity, the last extension does not require the rectangle to factor across copies. Project Alice's side onto copy $w$ and do likewise for Bob's side. Any two projected choices at $w$ have separate lifts into the respective sides. The two lifts coexist in the original rectangle, so the product in that projected rectangle is fixed. Contain the good part of the original rectangle in the product of the good parts of these projected rectangles, using independence of **unrestricted** baselines across copies. At a transcript leaf the vectors can depend on the transcript. We will ensure that most copies are good for *every* signing of the original support on many baselines.

## A public first digit

Set $p=T$, $q=p^2$ and $W=pq$. There is a single order-$W$ sign Hadamard $P$ with a support of $p$ columns on which every signing produces a vector with each value occurring at most $8W/\sqrt p$ times. In fact take
$$
 P[(a,y),(b,j)]=W_p[a,b]\,\eta_{b,y}\,W_q[y,j],
$$
where $W_p,W_q$ are the ordinary sign Walsh tables, and use all columns $(b,0)$. This is a grid of independent row sign changes followed by the outer Walsh transform. Orthogonality follows by summing over $a$ and then $y$.

Choose independent fair signs $\eta_{b,y}$. For a given signing $s_b$ and a fixed $a$, the outputs over $y$ are independent copies of a sum of $p$ fair signs. Its largest atom is at most $2/\sqrt p$ by the [central binomial estimate](product-lower.md#a-single-fixed-half). For each value, the probability of at least $8q/\sqrt p$ occurrences is at most
$$
 \binom qj(2/\sqrt p)^j\le(e/4)^j,\qquad j=\lceil8q/\sqrt p\rceil .
$$
This follows by a union over $j$ positions. Union over $2^p$ signings, $p$ outer rows and $p+1$ possible values still gives probability below one for large $p$, since $q/\sqrt p=p^{3/2}$. Fix a successful $P$. The upper bound after summing over outer rows holds for every signing. The free row signs matter. For example with all $\eta=1$ and all signs positive, all rows with $a\ne0$ would give zero.

## Enough good copies at once

Use $T$ copies of this first digit, one at each spectator address $j$ of the later order-$T$ problem. Each has independently permuted output rows. For each new first-digit row $w$ apply a separate order-$T$ private matrix $A_w$ from the signed-product proof. The order-$WT$ table is
$$
 C[(w,i),(v,j)]=A_w[i,j] P[\pi_j(w),v].
$$
It is a raw Hadamard by the two orthogonal stages, and one probe uses the public $P,\pi_j$ and one entry of $A_w$. The support has $pT$ positions. Write $u_w(j)$ for the signed first-digit sum at $(w,j)$. The answer at $w$ is exactly $A_w u_w$.

Fix any full baseline of the $W$ private matrices and any signing of the $pT$ positions. Temporarily draw $\pi_j$ as independent uniform permutations. Reveal any given list of at most $W/2$ distinct $w$'s in order. Conditional on all earlier revealed rows, the $T$ coordinates of the next $u_w$ are independent with atom bound $16/\sqrt p$. Indeed there remain at least $W/2$ rows in each permutation. An equation of rank $b$ has conditional probability at most $(16/\sqrt p)^b$ by conditioning off $b$ pivot coordinates. Thus the conditional probability that this copy fails any of its tests is at most
$$
 rK^{2M}(16/\sqrt p)^{T/2500}
 \le 2^{-c_1 T\log_2 T}
$$
for an absolute $c_1>0$ and sufficiently large $T$. Here $2\rho h\le2\cdot10^{-6}\log_2 T$, while the atom contributes $-(\log_2 T)/5000+4/2500$ per coordinate.

The chance that **some** signing has at least $W/2$ bad copies on this fixed baseline is at most
$$
 2^{pT+W}\, 2^{-c_1 WT\log_2 T/2}=o(1).
$$
This is a union over signs and lists of $W/2$ copies in increasing order. It uses conditional probability along each list, without assuming that the copies' vectors are independent. Averaging over baselines, fix public permutations for which at least half of all baselines have fewer than $W/2$ bad copies **for every signing**.

On any transcript rectangle for the signed task the signing and hence all $u_w$ are fixed, as are all answers. The measure of the baselines just guaranteed in that rectangle is at most $2^W 2^{-c WTrh/2}$ by the projected-rectangle argument and a union over choices of good copies. These baselines have total measure at least $1/2$. The two bits per probe protocol therefore needs $\Omega(WTrh)$ probes in the worst case. Such reasoning could fail for an arbitrary choice among signings if the exceptional set were small for each signing separately. This is why the bound above includes all $2^{pT}$ choices.

## Padding the support and returning only a mask

Use the preceding matrix $C$ in one of two blocks of width $WT$, put a fixed public Walsh matrix in the other and mix the two output blocks by $W_2$. Fill $WT-pT$ arbitrary positions of the second block to get a half support at width $t=2WT=2T^4$. The two output blocks determine both inner answers by addition and subtraction. Probing the doubled table still costs at most one probe of $C$. Thus the signed task requires $\Omega(t(\log t)^{3/2})$ probes since $rh=\Theta((\log T)^{3/2})$.

Finally, given $d=2^D$ take $T=2^{\lfloor D/20\rfloor}$ and $B=d/t$. The integer $B$ is a power of two and $B\ge4\lambda^2t^3$ for all sufficiently large $D$, where $\lambda^2=2\ln(4d)$ since $d/t^4\ge2^{D/5-4}$. Use the known outer $W_B$ with independent inner order-$t$ instances and the repeated half support. The [direct sum inequality](amplification.md#the-direct-sum) gives at least $B/2$ times the signed-task depth. Only the inequality $t\lambda\sqrt{B(t/2)}\le B/2$ is needed here. Since $\log t=\Theta(\log d)$ this gives the asserted mask-only bound. A public column permutation sends this half support to any designated half without adding a probe.

The distinct uses of orthogonality matter. The first digit supplies spread, the private stages mix different coordinates in a way that can be tested by crossing inputs within a common transcript, and the final outer Walsh row converts small peak into near-total agreement on exact integer responses. No factorization is supplied for the private transforms. The result concerns scalar access to their composed sign table, including all setup.
