# From partial projections on requested subsets to sharp signing

At a [transcript](../../records/84d75d8b-94f4-457c-8443-2dd70bbeb688.md) let $R$ contain the physical rows of **all** compatible raw sign Hadamards. Put $1\le m\le d$, $u_i=x_i/\|x_i\|_2$ or zero, and $\mathcal P=\{u_i\odot r:i\le m,\ r\in R\}$. For larger banks a scan is affordable in probes. Count every scalar entry read including setup, with unrestricted computation.

Consider the following task on a requested nonempty $S\subseteq[d]$ and diagonal $0\le D\le I$. Use at most $q$ more probes to reach a transcript at which, for $n=|S|$ and $g$ standard Gaussian on $S$, there exists a matrix $G$ satisfying
$$
 0\preceq G\preceq I,\qquad \operatorname{tr}G\ge\rho n,\qquad
 \mathbb E\max_{p\in\mathcal P}|g^\top G^{1/2}(Dp)_S|\le w .              \tag{1}
$$
Here $\mathcal P$ uses the **new** transcript. For example an orthogonal projection of rank at least $\rho n$ and small Gaussian width works. There is no renormalization on restriction. Assume $0<\rho\le1$ and $1/\rho,w$ are at most polylogarithmic in $2d$. A tree for each request from the original promise suffices, since additional observations can only remove tests.

**Result.** Suppose each request admits a deterministic tree of depth at most $q$ satisfying (1). If a deterministic forward product by a polynomially bounded integer vector costs $Q$ probes, the [HS threshold](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) costs
$$
                        \widetilde O(q+m Q)
$$
additional deterministic probes. In particular one can spend $\widetilde O(md)$ on each request under the near-linear product hypothesis. Only polylogarithmically many requests are made. They can depend on previous answers. There is no need for a single leaf to certify [small hereditary discrepancy](factorization.md) before starting the walk.

One way to meet (1) is to leave **at least $\exp(\delta n)$ passing ternary vectors** on the requested set, at a polylogarithmic peak on the entire surviving family, with $\delta>0$ and $1/\delta$ polylogarithmic. Zeros are allowed anywhere. This can be an exponentially small fraction even of the number of full signs. A separate sufficient condition uses Gaussian probability. We prove both below.

## Getting variance at every position

Fix $D$ for one step and write $a_p=Dp$. For a positive semidefinite matrix $K$ on all $d$ coordinates write $W(K)=\mathbb E\max_p|g^\top K^{1/2}a_p|$ with $g$ standard Gaussian in dimension $d$. This width is monotone in positive semidefinite order by adding an independent Gaussian and applying Jensen. Adding matrices costs at most the sum of their widths by the same representation and the triangle inequality.

For inverse-polylogarithmic $0<\beta<1/2$, start $K=0$ and use
$$
 \eta=\beta\rho/8,\qquad
 F(K)=K(K+\eta I)^{-1}=I-\eta(K+\eta I)^{-1}.
$$
This is a positive contraction increasing in $K$, since inversion reverses positive definite order. Let $U$ be the positions with $F(K)_{jj}<1-\beta/2$. If $U$ is empty stop.

Use $b=\lceil64/(\eta\rho^2)\rceil$ bins and $L=\lceil 4b\ln(2d)\rceil$ partitions of $U$ into at most $b$ bins each. Choose them so every pair of distinct coordinates shares a bin in at most $4L/b$ partitions. Independent uniform assignments work with positive probability by the binomial upper tail and a union bound over pairs. Exhaustive search is allowed.

Request (1) on each nonempty bin. In partition $\ell$ take the block diagonal sum $G_\ell$ of its answers, zero outside $U$. Every bound still holds on the final residual family. For $M=L^{-1}\sum_\ell G_\ell$ and $N=|U|$ we have
$$
 0\preceq M\preceq I,\quad \operatorname{tr}M\ge\rho N,\quad
 \sum_{j\ne k} M_{jk}^2
    \le \frac4{bL}\sum_\ell \operatorname{tr}(G_\ell^2)
    \le 4N/b.                                                       \tag{2}
$$
Indeed each off-diagonal entry averages at most $4L/b$ nonzero terms, so Cauchy gives the first inequality on the sum. The projections or contractions inside bins can depend arbitrarily on all the partitions.

At least $\rho N/2$ positions in $U$ have $M_{jj}\ge\rho/2$. At most $\rho N/4$ have $\sum_{k\ne j} M_{jk}^2>\eta\rho/4$ by (2). For a position passing both tests the Schur complement in $M+\eta I$ gives
$$
 1-F(M)_{jj}
 \le \frac{\eta}{M_{jj}+\eta-\eta^{-1}\sum_{k\ne j} M_{jk}^2}
 \le 4\eta/\rho=\beta/2 .
$$
Add $M$ to $K$. Monotonicity keeps every earlier success and fixes at least $\rho N/4$ additional positions. After $O(\rho^{-1}\ln(2d))$ rounds all positions pass. Each round adds at most $\sqrt L\,b w$ to $W(K)$. Since $F(K)\preceq K/\eta$, the resulting $F=F(K)$ satisfies
$$
 0\preceq F\preceq I,\qquad \min_j F_{jj}\ge1-\beta/2,\qquad
 W(F)\le O\!\left(\rho^{-1}\ln(2d)\sqrt{L/\eta}\,b w\right).         \tag{3}
$$
Both the number of requests and the width in (3) are polylogarithmic.

## Using the variance in the walk

Take the [relative walk](converse.md#spending-the-products) with its parameters $C,\beta$ and $\lambda=\sqrt{2\ln(4md)}$. At every state $s$ use a fresh construction (3) with $D=(\lambda/C)\operatorname{diag}(1-s_j^2)$. As in the [linearization](factorization.md#one-projection-works-across-the-bank), each required test $a=c/C$ has norm at most one and is $Dp+z$ up to an orientation, with $\|z\|_1\le(1+e^4)\lambda^2/C$. Consequently the width of the tests and coordinates after applying $F^{1/2}$ is at most
$$
 W(F)+\left(1+(1+e^4)\lambda^2/C\right)\sqrt{2\ln(2d)} .
$$
Indeed all coordinates of $F^{1/2}g$ have variance at most one. Invoke the [Gaussian comparison and coordinate tails](factorization.md#one-projection-works-across-the-bank) on these transformed vectors, adjoining zero. A polylogarithmic list of directions $v_\ell$ exists with
$$
 \operatorname{avg}_\ell(a^\top v_\ell)^2\le\|a\|^2+\beta,\qquad
 1-\beta\le\operatorname{avg}_\ell v_{\ell j}^2\le1+\beta .
$$
In that argument sample $v_\ell=F^{1/2}g_\ell$. The upper bound uses only contraction and the lower bound uses (3). Fix a uniform list length using the stated width bound, so the walk parameters are set before any states are visited.

The multiplier, survival and rounding bounds of the relative walk use just these inequalities. Testing its proposals against the actual supplied table takes $\widetilde O(m)$ forward products altogether. Future answers preserve all previous inequalities. This proves the claimed cost and the original peak $\lambda$. Existence of a deterministic tree suffices here. One can even search the finite entry trees of the claimed depth and check every terminal mask against every compatible matrix. No fast arithmetic construction follows.

## Obtaining a partial projection from many passing vectors

For one request put $\mathcal T=\{(Dp)_S:p\in\mathcal P\}\subseteq B_2^n$ and $\|x\|_{\mathcal T}=\max_{t\in\mathcal T}|t^\top x|$. Call $x$ passing if this seminorm is at most $B\ge1$. We give two ways to couple passing points to a standard Gaussian $g$ so that
$$
 X=f(g)\text{ passing almost surely},\qquad
 \mathbb E\|X\|_2^2\le n,\qquad
 \mathbb E[g^\top X]\ge an.                                          \tag{4}
$$
We first show that (4) with $a>0$ gives a projection of rank at least $a^2 n/4$ and width $O(a^{-1}(B+1)\ln^2(2n))$.

Let $T=\mathbb E[Xg^\top]$. Bessel gives $\|T\|_F^2\le n$. The singular values sum to at least $\operatorname{tr}T\ge an$. Thus at least $a^2 n/4$ singular values are at least $a/2$, by Cauchy. Project onto their left singular vectors to get $G\preceq 4TT^\top/a^2$. By Gaussian covariance comparison it suffices to bound $\mathbb E\|Tg\|_{\mathcal T}$.

Write $f_k$ for the degree-$k$ part of the orthogonal Hermite expansion of $f$ in Gaussian $L_2$, so $f_1(g)=Tg$. For independent standard $g'$,
$$
 \mathbb E_{g'} f(tg+\sqrt{1-t^2}\,g')=\sum_{k\ge0}t^k f_k(g).
$$
This identity follows on Hermite polynomials by averaging their generating function $\exp(z^\top g-\|z\|^2/2)$, then by $L_2$ approximation. The left side has $\mathcal T$ seminorm at most $B$ almost surely for fixed $t$. On $|t|\le1/2$ truncate at $h=\lceil\log_2(2n)\rceil$. The omitted tail has expected Euclidean norm at most $2^{-h}\sqrt n\le1$ by orthogonality. The polynomial $P(t)$ retained therefore has $\mathbb E\|P(t)\|_{\mathcal T}\le B+1$ on that interval.

Expand $P((\cos\theta)/2)$ in cosines of order at most $h$. Each coefficient has expected seminorm at most $2(B+1)$ by the cosine integral formula. Differentiate at $\theta=\pi/2$ to bound $\mathbb E\|P'(0)\|_{\mathcal T}$ by $4(B+1)\sum_{j=1}^h j$. Since $P'(0)=Tg$, this proves the width claim.

### Ternary vectors

Suppose at least $\exp(\delta n)$ distinct vectors of $\{-1,0,1\}^n$ pass. Draw $X$ uniformly among them by generating each coordinate from $g_j$ through the increasing quantile map of its conditional distribution given the earlier outputs. We claim (4) with $a\ge c\delta^2$ for an absolute $c>0$.

For one such conditional law write $Y$ for its ternary output, $Z$ for the scalar Gaussian and $Y',Z'$ for an independent copy. Let $H$ denote entropy in nats. For probabilities $p_i$, the inequality $\ln(1/p)\le 2\sqrt{(1-p)/p}$ and Cauchy give
$$
 H(Y)^2\le12\sum_i p_i(1-p_i)
 =12\Pr[Y\ne Y']\le12\mathbb E|Y-Y'|.
$$
By monotonicity, $\mathbb E|Y-Y'|=2\mathbb E[Y(2\Phi(Z)-1)]$ with $\Phi$ the normal distribution function. The function $2\Phi-1$ has mean zero and Lipschitz constant at most one. Applying the Lipschitz bound to its difference on $Z,Z'$, multiplied by $Y-Y'$ of the same sign, gives $\mathbb E|Y-Y'|\le 2\mathbb E[YZ]$. Average over prefixes and sum. By Jensen and the entropy chain rule,
$$
 \mathbb E[g^\top X]\ge H(X)^2/(24n)\ge \delta^2 n/24.
$$
The squared norm bound holds pointwise. Thus inverse-polylogarithmic $\delta$ and polylogarithmic $B$ suffice. All these vectors have to pass on the same transcript of this request.

### Gaussian probability

Alternatively suppose $p_0=\Pr[\|g\|_{\mathcal T}\le B]\ge\exp(-An)$. It suffices for this probability to hold with a **choice of signs** on the Gaussian magnitudes. Fair orientations then give the condition with $A+\ln 2$. We prove (4) with $a=\exp(-A-1/2)$ for the stated $p_0$, so even $A=O(\ln\ln(4d))$ works.

Let $X$ have the law of $g$ conditioned on passing. Then $\mathbb E\|X\|_2^2\le n$ since the fraction of allowed directions decreases with radius. Use the same successive increasing quantile construction. With $\varphi$ the scalar standard normal density and $h_j$ the conditional output density, the diagonal derivative is $\partial_j f_j=\varphi(g_j)/h_j(X_j)$ almost surely. Indeed the conditioning body is convex with interior. For almost every prefix the next density is positive on the interior of its interval of support, so differentiating the conditional distribution identity gives this formula. Multiplying over $j$ cancels the conditional densities against the joint density, giving
$$
 \sum_j\ln\partial_j f_j
 =\ln p_0+\tfrac12(\|X\|_2^2-\|g\|_2^2).
$$
Gaussian integration by parts for each increasing coordinate gives $\mathbb E[g_j X_j]\ge\mathbb E\,\partial_j f_j$. For this inequality integrate the positive Stieltjes derivative against $\varphi$, dropping any singular part. The boundary terms vanish by monotonicity and finite second moment. Arithmetic-geometric mean followed by Jensen gives $\mathbb E[g^\top X]\ge n\exp(-A-1/2)$.

## A boundary at the unknown Walsh pairs

For the [paired columns](pairs.md) take $d=2n$, one constant positive input $u_j=1/\sqrt d$, all orientations free, $S=[d]$ and $D=I$. Projection onto vectors constant on each pair has rank $n$. It kills all odd rows and leaves just the $n$ known even rows, so its width is at most $\sqrt{2\ln(2n)}$. At least $2^{n-1}$ full masks constant on each pair pass at $B=2\sqrt{\ln(4n)}$ by the fair-sign tail on the $n$ independent pair signs and a union bound.

In contrast, a passing Gaussian would require $\sum_{j=1}^n |Z_j|\le B\sqrt n$ for independent standard normals $Z_j$ given by normalized pair differences. The probability is at most $(C_0 B/\sqrt n)^n$ by the maximum Gaussian density times the volume $2^n(B\sqrt n)^n/n!$. Thus the ternary criterion can hold where the Gaussian criterion fails even for polylogarithmic $B$.

Take instead just the first position of each pair, still with the original normalization. Hereditary discrepancy on the initial transcript is at least $n/\sqrt d$ by this restriction. If $h$ orientations have been revealed, independent choices on the others give width at least
$$
 \sqrt{2/\pi}\ d^{-1/2}\sum_{j\ {\rm free}}\sqrt{G_{jj}}
 \ \ge\ \sqrt{2/\pi}\ d^{-1/2}(\rho n-h)
$$
for any positive contraction with the required trace. For example on four pairs the first projection averages the two entries of each pair, while a mask supported on the first positions lets an odd row align all four signs. A single successful full-support projection does not settle later requests. This example permits learning every orientation in $n$ probes. Whether bounded product trees on arbitrary supplied Hadamards can answer the adaptive requests cheaply remains open.
