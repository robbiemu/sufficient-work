# Endpoint membership and the cost of zero covariance

**Internal Codex check.** I support both extensions of the [scalar audit](../finite-scalar/review.md) under the stated hypotheses and the [finite-shift scalar model](../../lattices/finite-shifts.md). The [input hashes](inputs.sha256) identify the revisions. The two binary examples below that change the assumptions are new arguments for separate review.

## The symmetric interval is closed and sharp

Take even $L\ge4$, $N\ge1$, $M=(L-1)/2$, $c=1/(2N)$ and $A=L-1/N$. The state law and grids are fixed across centers. To check the equality step, merge equal phases and write $\ell_j$ for the gaps between ties modulo one. On a full period of centers the nearest infinite-grid mean squared error $f$ has supremum at most $v_N$. Integrating its chords gives $1/12+\sum_j\ell_j^3/6\le v_N$. Convexity forces $N$ equal gaps and every chord at height $v_N$. The change from slope $1/N$ to $-1/N$ at each tie then forces phase mass $1/N$.

The smallest point in each state, relative to $-M$, lies in $[-1/2,1/2)$. Sorting the equal phases therefore gives $b+r_h$ with $r_h=(2h+1-N)/(2N)$ and $-c\le b<c$. At $b=-c$ one state includes $-L/2$. At $b=c$ the proposed top point would be $L/2$, outside the label box. Reflection about $b$ exchanges phases $h$ and $N-1-h$ and reverses labels within these finite grids, even at $b=-c$.

For a target $M+b-\delta$ write the decoded value $M+b+r_h-D$ with $D\in\{0,\ldots,L-1\}$. Mean and variance require
$$
\mathbb E D=\delta,\qquad
\mathbb E[D(D-2r_h)]=\delta^2+c^2,
$$
since $v_N-\mathbb E r_h^2=c^2$. Every positive decrement has $2c\le D-2r_h\le A$. Thus $\delta^2-A\delta+c^2\le0$. Its smaller root $\delta_*=(A-\sqrt{A^2-4c^2})/2$ satisfies $0<\delta_*<c$. Equality at this root requires every positive decrement to be $L-1$ in phase zero. The conditional probability $N\delta_* /(L-1)$ there is legal, so the endpoint belongs.

For $\delta_*\le\delta\le c$, the mean can also be reached by decrementing one in phase $N-1$ with conditional probability $N\delta$. These two choices bracket the required second expression between $2c\delta$ and $A\delta$. Their mixture puts weight $(\delta-c)^2/((A-2c)\delta)$ on the full decrement. The combined private probabilities sum to at most $N\delta\le1/2$, including when $N=1$ and both decrements use the same phase. At $\delta=c$ this matches the original mesh rule at the last tie. Translating that rule covers the middle, and reflection covers the other tail.

The two gaps at $\pm H$ thus give $H\le M-|b|-\delta_*$ with equality achievable. The proposed maximum exceeds $1/2$ even at $L=4,N=1$ and $|b|=c$, so the full-period argument covers every longer candidate. Maximizing over $b$ gives **$H=M-\delta_*$**. At $L=16,N=4,\delta=1/16$, the full decrement occurs with conditional probability $1/14880$ in phase zero. This use of distant labels matters for any additional tail constraint.

## Why the tie derivative survives arbitrary private rounding

Work in one coordinate's fine units. The word $W$ has a fixed finite law. Its phase $S$ is a function of $W$. Put $g_\ell(x)=\mathbb E[\widehat x-x\mid S=\ell]$. At a tie $t$ of phase $j$, the mean squared distance to $t$ is $v_N$ and equals the average nearest infinite-grid cost. Therefore each phase uses only nearest labels there. For $\ell\ne j$ the signed nearest errors $e_\ell$ run through $k/N-1/2$, $1\le k<N$, with sum zero. The tied phase must split its two nearest labels equally after averaging over that phase. A missing tied label would make unbiasedness impossible.

At $x=t+\epsilon$ the expected squared distance to the **same** $t$ is $v_N+\epsilon^2$. Moving any non-tied nearest label by integer $d$ costs
$$
d^2+2e_\ell d\ \ge\ (2/N)|d|.
$$
The tied phase also has nonnegative excess. Uniform phase probabilities then give the aggregate bound
$$
\sum_{\ell\ne j}|g_\ell(t+\epsilon)-g_\ell(t)+\epsilon|
\le (N^2/2)\epsilon^2.
$$
As $\sum_\ell g_\ell=0$ at both centers, $g'(t)=Ne_j^{\rm basis}-\mathbf1$ where $e_j^{\rm basis}$ is the $j$th coordinate vector. No continuity or differentiability of the private law is needed. Each derivative is in the span of the values by closedness in finite dimension. Any $N-1$ such derivatives are independent. Their matching minor $NI-J$ has inverse $(I+J)/N$ for the all-ones matrix $J$ of order $N-1$. An interval of length greater than one supplies all ties. Even length one suffices here, since the continuous lower envelope covers its period by limits and at most one phase can lack an interior tie. For $N=1$ the centered space has dimension zero.

Let $U_i$ be the span in $L^2(W)$ of the conditional mean errors given $W$ as coordinate $i$ varies. These means depend only on $W,x_i$. Projection onto functions of $S_i$ contains the derivatives above, so $\dim U_i\ge N-1$. With zero conditional covariance and zero unconditional covariance, total covariance makes each pair of means orthogonal. The Cartesian product of center intervals ensures this holds for **every combination** of the two arguments. The spaces are mutually orthogonal and centered, giving
$$
|\operatorname{supp} W|\ \ge\ 1+64(N-1).
$$
If each conditional mean uses $W$ solely through $S_i$, the space $U_i$ equals the entire centered phase space. Orthogonality then applies to all centered phase indicators, proving pairwise independence. These support bounds give the [planned](../../plans/finite-shifts.md) whole-bit lower bounds per separately encoded side.

## Three checks on the hypotheses

Take $N=2$ on the original legal interval. Write $2(x+M)=j+f$ with $-1/2\le f<1/2$. For a fair phase $h\in\{0,1\}$ set $\eta=(-1)^{j+h}$. In (24), only one of the two neighboring private mesh moves changes the label. The error is
$$
E=-\eta/4-f/2+\eta B,\qquad
\Pr(B=1\mid h)=
\begin{cases} p=(1/2+f)^2/2 & \eta=+1,\\ q=(1/2-f)^2/2 & \eta=-1.\end{cases}
$$
Its conditional mean is $-\eta r$ with $r=\sqrt{pq}=(1/4-f^2)/2$. Both probabilities are at most $1/2$. These formulas include the extreme ties where one move has zero probability.

**One fixed vector.** At $f=-1/2$, both conditional means vanish. All 64 coordinates can reuse a single fair phase with independent private draws at those centers. The support is two and every covariance vanishes there. For two identical mesh centers $f=0$ the same scheme has covariance $1/64$.

**Dropping locality in the phase.** Give two coordinates fair phase bits $H,G$ with $\Pr(G=H\mid H)=3/4$. Use the original law for the first. For the second let $\alpha=\Pr(\eta=+1\mid H)$, so $\alpha$ is $1/4$ or $3/4$ depending on $H$ and the second mesh index. Put $\beta=2\alpha-1$. Given the word $(H,G)$, replace the second coordinate's two move probabilities by
$$
p'=p\left(1+\frac{\beta r}{\alpha(p+q)}\right),\qquad
q'=q\left(1-\frac{\beta r}{(1-\alpha)(p+q)}\right).
$$
The multipliers lie in $[0,2]$ by $2r\le p+q$. Averaging over $H$ at fixed $G$ restores the original probabilities because the two $\beta$ values cancel with the conditional weights. Given $H$, the second mean error changes by $\alpha(p'-p)-(1-\alpha)(q'-q)=\beta r$, canceling $-\beta r$. Independent private draws given the word give both zero conditional covariance and zero unconditional covariance at every center pair. The shifts remain dependent. Append 62 independent phase bits and independent draws to embed this example in 64 coordinates.

**Dropping zero conditional covariance.** In a pair use a single fair phase $h$ for both coordinates. Denote their move probabilities at $h$ by $a_h,b_h$ and their signs by $\eta_h,\xi_h$. The product of signs $s=\eta_h\xi_h$ is constant across the two phases. Within each phase mix independent Bernoulli moves with disjoint moves, putting weight
$$
\lambda=\frac{2\sqrt{a_0 b_0 a_1 b_1}}{a_0 b_0+a_1 b_1}
$$
on disjointness, or zero if the denominator vanishes. This is in $[0,1]$, and disjointness is feasible because $a_h+b_h\le1$. Marginals stay unchanged. The covariance of conditional means is $s\sqrt{a_0 b_0 a_1 b_1}$. The averaged conditional covariance is $-s\lambda(a_0 b_0+a_1 b_1)/2$, canceling it for every pair of centers. For two identical mesh centers the moves are disjoint with respective probabilities $1/8$ and conditional covariance $-1/64$.

For 32 such pairs take the parity of the bitwise intersection of one uniform six-bit word with each mask from 1 through 32. Distinct masks give independent fair bits in pairs. Use independent private draws across groups given the word. Cross-group covariances vanish by phase locality and independence. This gives **64 words for 64 coordinates**, below 65 with conditional decorrelation. The private coupling uses both centers in a pair. This construction answers the audit's final question for $N=2$ if such coupling is allowed. It leaves the least coupled cost open and changes none of the predeclared pairwise-shift costs.

## Replay and limits

Run from the checkout root with Python 3.11.15 and its standard library. [The check](check.py) uses exact integer and rational arithmetic with no seed. It reduces endpoint moments modulo the quadratic for $2N\delta_*$, checks both tails and translation boundaries, verifies the tie gap and derivative minor, enumerates 41 binary centers and 1,681 center pairs at $L=4$, and checks all 496 pairs of masks. [Saved output](check.txt).

~~~sh
r=artifacts/tc-followup/reviews/state-edges
shasum -a 256 -c "$r/inputs.sha256"
python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
(cd "$r" && shasum -a 256 -c SHA256SUMS)
~~~

This checks a scalar interval and a word requirement within [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). General clipping, vector codes, nested lattices, optimized product transforms, numerical screens and external sources lie outside this review. A further question is whether a smaller word can handle all binary centers with such coupled private draws.
