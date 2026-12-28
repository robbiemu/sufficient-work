# One shared bit at every moment order

I support the [revised separation](../../moments/separation.md) at the digest in [inputs.sha256](inputs.sha256). This is an internal mathematical audit. I used a separate weighted-loss proof and [exact checks](check.py). I did no external source verification or replay of the author's code.

## All allocations and ceilings

Write $L_i=D_i-d_i$. For $\lambda\ge0$ the joint minimum of $L_1+\lambda L_2$ is

$$K(\lambda)=4E[\mathbf1_{\{S=-1\}}\min(Z,\lambda T)]\le\min(C,\lambda Q).$$

The shared signs with $V=W=1$ attain this by correcting agreements and choosing the cheaper error on each reversal. Taking $V=W=-1$ just relabels the shared signs. At magnitude $z$, zero and a wrong sign cost $2z-1$ and $4z$ extra. The following bounds cover every other book.

* A singleton shared book leaves one product constant. A zero fixed private word also makes its product constant. By sign symmetry the weighted cost is at least $H_1$ or $\lambda H_2$.
* With two shared words missing a sign, each task misses a sign half the time at each magnitude. The cost is at least $(H_1+\lambda H_2)/2\ge K$.
* Opposite private signs with both shared signs cost at least $\min(1,\lambda)(4\mu-C)$ on agreements alone since $T\ge Z$. This dominates $K$ even with the third inequality weakened to $C+Q\le4\mu$, using $C\le H_1<2\mu$.

Every feasible first excess is at least $K(\lambda)-\lambda b$. For $0<b<Q$ choose a threshold with $\nu(r>\lambda)\le b\le\nu(r\ge\lambda)$ for $r=Z/T$ under $d\nu=4T\mathbf1_{\{S=-1\}}\,dP$. Switch above it and randomize at equality to spend $b$. This meets the bound in one book, including when the ratios have no maximum. The endpoints use $\lambda=1$ at $b=0$ and $\lambda=0$ for $b\ge Q$. Negative $b$ is infeasible.

When $S$ is measurable from $Z$, $X$ suffices for these switches. For independent reversals of probability $1/8$, separate private indices alone cannot predict $R$, so a singleton shared book costs at least $H_1$ in first excess. Otherwise the conditional first target mean is $3X/4$, of magnitude at least $9/16$. Sending $R$ minimizes first loss and attains the second floor.

## Moments and prices

The reversal integral of $Z^j$ is one eighth its marginal moment under either law whenever the parity moments agree. Odd powers of $R$ vanish. The remaining signed monomials reduce to powers of $Z$ with at most one $S$. All five individual marginals agree by the common magnitudes, fair $R$ and common sign marginal. The specified scalar spectra depend only on $Z$. In the overloaded lift the sorted concatenated spectra are $(Z,1)$ and $(Z^2,Z)$, so mixed moments with entries also agree. The public tied diagonal and fixed coordinate lines preserve both observations and losses. The scalar overloaded concatenations have nonlinear square roots.

For the binomial laws the alternating difference kills degrees below $m$. In the angle example averaging over the $m$ rotations kills the nonconstant frequencies below $m$, and the cosine test is measurable from $Z$. Both give $\mu=7/8$ and $C=Q=7/16$. Adding the variance of $Z$ to $1/64$ gives the respective floors $(1+1/m)/64$ and $3/128$. Thus $B=1/2$ permits all switches. The separate gap forces worst absolute error at least $7/32$. The varying sign test matters since compact support makes all joint polynomial moments determining for a fixed pair.

For the first $n$ Bernoulli factors write $I_n$ for the sum. Cancellation gives

$$E[2^{k I_n}]=\frac{\prod_{i=1}^k(1+2^i)}{\prod_{j=n-k}^{n-1}(1+2^{-j})},\qquad 0\le k\le n.$$

Monotone convergence gives the limiting numerator. Now $2^{kI}$ dominates the signed variables $(-1)^{I_n}2^{k I_n}$, whose expectations vanish once factor $j=k$ is included. For $k=0$ this proves equal parity masses. The first four moments of $2^I-1$ are $2,10,98,1834$, giving the stated $d_i,C,Q$. The last inequality of (1) follows from $5+8a-10a^2>0$ on $[0,1]$. The original law has masses $u>1/6$ and $2u$ at $I=0,1$. Hence capacities $7u/8$ and $2u(1+a)^2$ both exceed $1/8$. The initial ratios $1$ and $1/(1+a)$ give the claimed reversal at that spend. For $a=1/16$ the budget is $13269/32768$, A costs $61/128$ jointly and $77/128$ separately, and B costs $1053/2176$ either way. Joint values coincide at both endpoints.

## Boundaries and replay

* With $Z=T=1$ and independent reversal probability $1/8$, at $b=1/8$ the deterministic joint minimum is $1/2$. Switching one quarter of reversals gives $3/8$ using coins.
* Dropping the third condition entirely can fail. Let $Z=1,8,32$ have masses $(495,16,1)/512$, $T=Z^2$, and reverse just at $8$. Then $C=1\le H_1$, $Q=8\le H_2$, and $C+Q>4\mu$. Use $(V,W)=(-1,1)$ and $U=R$ except at $1$, where $U=-R$. Both contracts attain excesses $(1/4,495/128)$, beating (2)'s $529/1024$ first excess at that spend.

The [transcript](check.txt) checks all 108 books by minimizing weighted loss within each observation group at every reversal ratio and at slopes zero and two. The fixed shared signs attain each support value. Intermediate budgets follow by the threshold argument. Ten-factor laws test finite controls only. The infinite prices use the separately proved moment identity.

This strengthens the [earlier finite-order result](../../../tc-overnight/shared/theory/one-bit-moments.md) for specified summaries under exact observation and fixed public ternary books. The [OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) also covers clipping, other codebooks, rounding laws, nested lattices and charged transforms. Their optima remain open here. A further question is how finite observation precision affects the bounded gap.

Run from the project root with Python 3.11.15 and its standard library.

~~~sh
bundle=artifacts/tc-followup/reviews/every-order
shasum -a 256 -c "$bundle/inputs.sha256"
(cd "$bundle" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$bundle/check.py" | diff -u "$bundle/check.txt" -
~~~
