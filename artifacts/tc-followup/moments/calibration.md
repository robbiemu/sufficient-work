# How much can calibration tell us about a shared bit?

One bit stores a sign for two products. If the encoder sees both requests, two freely chosen calibration totals per magnitude bin price **every second budget** with worst error of order $1/m^2$ using $m$ totals. No deterministic adaptive choice of $m$ totals can improve that order. If the encoder stores the weight before either request arrives, **any finite number of exact expectation queries leaves the worst price error exactly where it started**. A Lipschitz bound of four in the normalized magnitude coordinate restores order $1/m$.

This is a finite-rate subproblem of [Sao et al., OP4](https://arxiv.org/html/2609.05641v1#S10). The source is bounded, the full magnitude law is public, and no limit in dimension or transmitted rate is taken. The phrase “totals” below has a precise information model. The gap is in *what the sender can see*. It holds with all the same reconstruction words, clipping rules and bit charges.

## Fixed problem and scope

Let $\ell=7/8,\ L=1-\ell,\ q=1/16$. Write $Z=\ell+Lx$ with $x$ uniform on $[0,1]$. Let $S\in\{-1,1\}$ have conditional probability $p(x)$ of a minus, with $\int_0^1 p=q$. This integral is known. An independent fair sign $R$ gives
$$
 X=RZ,\qquad Y_1=S,\quad Y_2=Z,\qquad
 F=RZS,\quad G=RZ^2.
$$
The marginal laws of the inputs, of each target, and the joint law of their magnitudes (including concatenated singular values) are fixed. Vary only the **dependence** of the reversal on the magnitude.

Use the book, observation and loss rules of the [one-bit contract](separation.md#the-one-bit-contract). The second magnitude here is $Z^2\le Z$, so the ordering assumption in that note does not apply. We prove the allocation claim below. Fix three ternary books before the draw with cardinality product at most two and return $(UV,UW)$. Pay one bit for the whole draw. Install at most four ternary entries and a split. No rescaling, clipping, side information, extra bits or randomized installations. Joint random selection sees all inputs. Under separate selection each index sees its own input alone. Source-independent coins are allowed in either case. Minimize the first expected squared loss with the second expected squared loss at most $B$.

**Calibration oracle.** One query returns the exact expectation of one specified integrable real function of a **single draw**. The function can use the input entries, products, spectra and any fixed features. The calibrator can choose queries deterministically from previous replies. After at most $m$ replies it must estimate the entire optimal price curve. Each reply is a real scalar of unlimited precision. Loss is the supremum of the absolute price error over all feasible budgets and allowed $p$. We give the infimum of that loss over calibrators, or its order with matching upper and lower bounds. This says nothing about arbitrary nonlinear functionals of the law as primitives, a supplied conditional table, or queries involving several draws. Selector randomness and deterministic choice of queries are different assumptions.

| Sender | Class | Worst absolute error of the best calibration with $m$ queries |
|---|---|---|
| Joint | Measurable $p$ | $\Theta((m+1)^{-2})$ |
| Separate | Measurable $p$ | **$127/1024$ for every finite $m\ge0$** |
| Separate | $p$ is 4-Lipschitz in $x$ | $\Theta((m+1)^{-1})$ |

The two rates have constructive upper bounds using the **same totals**. The middle row concerns estimating the price. Its midpoint estimate need not be attainable. The lower bound for that row already holds if the only budget requested is $B=1$.

## Exact curve when the law is known

The second budget is feasible precisely for $B\ge d_2$, where
$$
 d_1=\mathbb E(1-Z)^2,\qquad d_2=\mathbb E(1-Z^2)^2,\qquad
 b=B-d_2,\qquad C=4\mathbb E[Zp].
$$
The optimum first loss is $d_1+P(b)$. To compute $P$, start at excess $C$ and buy savings from the following table. Integrate each entry against the public law of $x$. One may take any fraction in $[0,1]$ at each $x$.

| Sender | Cost in second excess | First saving |
|---|---:|---:|
| Joint | $4Z^2p$ | $4Zp$ |
| Separate | $4Z^2$ | $4Z(2p-1)$ |

Buy only positive savings, from highest to lowest saving per cost, up to $b$. Include a fraction of a tied level if needed. In terms of a nonnegative multiplier $\lambda$, define
$$
 H_J(\lambda)=4\mathbb E[p\min(Z,\lambda Z^2)],\qquad
 H_S(\lambda)=4\mathbb E[Z\min(p,1-p+\lambda Z)] .
$$
For either row, with its own $H$,
$$
 P(b)=\max_{\lambda\ge0}\{H(\lambda)-\lambda b\},\qquad
 H(\lambda)=\min_{b\ge0}\{P(b)+\lambda b\}.                          \tag{1}
$$
In particular
$$
            \sup_b|P_a(b)-P_c(b)|=\sup_\lambda|H_a(\lambda)-H_c(\lambda)|   \tag{2}
$$
for two possible laws in a given row.

**Proof including the book choice.** Correct unit signs give pointwise lower bounds $d_1,d_2$ in expectation. Relative to the corresponding correct sign a zero costs $2u-1$ extra at magnitude $u$, and the wrong sign costs $4u$. Both magnitudes are above $1/2$. With the two shared signs and $V=W=1$, send $R$ to get $(d_1+C,d_2)$. Jointly flip only on reversals. Separately flip based on $x$ and a coin. Averaging over $R$ gives the two rows. Even an unrestricted joint sender has no benefit from flipping an agreement in this book.

Here $C\le1/4$. Any first product missing a sign pays at least $(2\ell-1)/2=3/8$ extra by fairness of $R$. A constant second product pays at least $2\ell^2-1=17/32$ extra by symmetry. All profitable switches fit at $b=1/2$, since the joint spending is at most $4q$ and $\Pr(p>1/2)\le2q$ in the separate case. If the second product is constant, a joint first-private bit can at best reach $d_1$, already available jointly there. A separate first-private bit knows nothing about $R$ and has excess at least $2\ell-1$. A shared bit with zero second prediction can only choose the same first signs that the shared construction already optimizes without a spending restriction.

There remain shared signs with nonzero fixed private signs. Equal orientation gives the table. Opposite orientation for $b<1/2$ has summed excess at least $4\ell^2(1-q)$ on average since agreements incur one wrong sign. Subtracting $b$ still exceeds $C$. For $b\ge1/2$ there is already a first-optimal choice between the two signs for each observation. This covers all allocations.

Subtracting the positive part of saving minus $\lambda$ times cost from $C$ gives $H$. Every feasible choice has first excess at least $H-\lambda b$. Equality uses the threshold on saving per cost, taken at a quantile of the cost measure with partial use of equality. Take $\lambda=0$ if all profitable switches fit. Conversely for each $\lambda$ take the budget spent by its strict maximizers to recover $H$ from $P$. This proves (1). Each transformation changes a sup norm difference by at most that difference, giving (2).

## Why unlimited finite calibration can fail

Define
$$
              M=4q(1-Lq)=127/512,\qquad Q_0=4\ell^2 q.
$$
Then for **every** separate law and $b\ge0$,
$$
                 (Q_0-b)_+\ \le\ P(b)\ \le\ (Q_0-b)_++M.             \tag{3}
$$
The midpoint is a zero-query estimator. To prove the lower bound, even the joint row at $\lambda=1$ has $H_J(1)=4\mathbb E[Z^2 p]\ge Q_0$. For the upper bound, put $r=\min(p,(1+\lambda Z)/2)$. Then
$$
       \min(p,1-p+\lambda Z)\le r,\qquad
       \int r\le q,\qquad \tau=\int(r-1/2)_+\le\lambda q .
$$
Indeed $r\le(1+\lambda)/2$ gives $(r-1/2)_+\le\lambda\min(r,1/2)$. Truncate to $1/2$ and redistribute the removed mass $\tau$ in the remaining capacity under $1/2$. This decreases the $Z$-weighted integral by at most $L\tau$. Under the cap and total at most $q$ the greatest weighted integral puts $1/2$ on $1-2q\le x\le1$. Four times this integral equals $M$. Hence
$$
 H_S(\lambda)\le M+4Lq\lambda\le M+Q_0\lambda,
$$
using $L\le\ell^2$. For $0\le\lambda\le1$ this gives $H_S(\lambda)-\lambda b\le M+(Q_0-b)_+$. For $\lambda\ge1$ use $H_S(\lambda)\le C\le1/4\le M+Q_0$ and $-\lambda b\le-b$. Taking the maximum in (1) proves (3).

**Matching converse for every finite adaptive procedure.** Run it on $p_0=1/2$ on that upper interval, zero elsewhere. This gives $P_0(1-d_2)=M$. Each query expectation is affine in $p$ by conditioning on $x$ and summing over the two signs. Split the upper interval into $n$ equal pieces. Replace $p_0$ there by unknown constants in $[0,1]$. Require the same $m$ or fewer query replies and the same total $q$. The resulting polytope contains the original point. At any vertex at most $m+1$ coordinates are strictly between the endpoints, since otherwise a nonzero perturbation in both directions preserves every equality. The same transcript follows by induction. These are valid integrable replies even for queries integrable only under the original law, since the new sign probabilities are dominated by twice the old ones.

At $B=1$ all profitable switches fit. In the new law the excess is
$$
        4\mathbb E[Z\min(p,1-p)]\le4q(m+1)/n .
$$
The two prices approach a gap of $M$ as $n$ increases. Every estimator must therefore incur worst error at least $M/2$. The argument permits any finite number of queries on $p_0$, even without a uniform bound on their number. It does not require an exact optimum at a vertex with **no** fractional cell.

## Just two totals per bin

Partition $[0,1]$ into $n$ equal bins. For each bin $I$ query
$$
             a_I=4\int_I Zp,\qquad c_I=4\int_I Z^2p .
$$
Both are expectations using the observed indicator of reversal, with no conditional-probability oracle. The sum of $a_I$ is $C$. Solve the table on bins, integrating the entries first. For separate encoding the public integrals of $4Z,4Z^2$ over a bin complete the calculation. Use one common switching fraction per bin. These policies satisfy the true second constraint for every budget.

* **Joint.** The ratio $1/Z$ is ordered. Only one bin ever needs a partial switch. Replace the exact threshold inside it by a common switching probability with the same spend. The ratio varies by at most $L/(\ell^2 n)$ there and the bin has cost at most $4/n$. Thus the excess over the optimum is at most $4L/(\ell^2 n^2)$.
* **Separate, regular.** If $p$ is $K$-Lipschitz in $x$, then $(2p-1)/Z$ has Lipschitz constant at most $2K/\ell+L/\ell^2$. Replace the optimal switching rule in **each** bin by its cost-weighted mean. This is a feasible binned policy, so optimizing over those policies loses no more. The resulting error is at most $4(2K/\ell+L/\ell^2)/n$ since total possible cost is at most four.

Use $n=\lfloor m/2\rfloor$ for $m\ge2$ and the trivial bounded range for smaller $m$. For an explicit finite weighted table the totals require a single scan and $O(n)$ stored scalars. Prefix costs and gains take $O(n)$ work for the joint ordering or $O(n\log n)$ for the separate sort. A budget lookup takes $O(\log n)$ comparisons with a stored prefix table. The model charges a real expectation as one query regardless of evaluation cost. Empirical frequencies from noisy samples are a different input. To apply a stated Lipschitz constant to a finite conditional table one must know those probabilities, sort by magnitude and check adjacent slopes, with $O(N\log N)$ comparisons for $N$ unsorted magnitudes. The totals by themselves do not establish regularity between unseen points.

## Why the two rates cannot be improved

We give matching deterministic lower bounds for **arbitrary** expectation queries. All null space arguments fix the query functions on a base transcript first. Equality of each reply forces the same next query.

**Joint.** Start with $p=q$ and split the unit interval into $n=m+1$ cells. On each cell let $t$ be the local affine coordinate from $-1$ to $1$. Use
$$
             V(t)=(35t^4-30t^2+3)/8 .
$$
It has $|V|\le1$, is orthogonal to the powers of $t$ up to degree three and integrates against $|t|$ to $-1/24$ on $[-1,1]$, all by direct calculation. Perturb $p$ by $q\theta_i V(t)$ on cell $i$. Choose a nonzero vector preserving all the replies and scale to $\max|\theta_i|=1$. This preserves $q$ and stays in $[0,1]$. Let $u$ be the midpoint magnitude on a cell with $|\theta_i|=1$ and take $\lambda=1/u$. On every other cell $\min(Z,Z^2/u)$ is polynomial of degree at most two. On the chosen cell use
$$
     \min(Z,Z^2/u)=\big(Z+Z^2/u-(Z/u)|Z-u|\big)/2 .
$$
The odd part in $t|t|$ vanishes. Since $Z=u+Lt/(2n)$ and $dx=dt/(2n)$, the absolute change in $H_J(1/u)$ is $qL/(48n^2)$. Equation (2) gives at least this gap somewhere on the price curve. The worst estimation error is at least half the gap.

**Separate.** Start with $p_0=1/2$ on $[0,a]$, $a=1/16$, falling linearly to zero by $3/16$ and zero thereafter. This has integral $q$ and Lipschitz constant four. Divide $[0,a]$ into $n=2(m+2)$ equal cells. In each use the tent function $v_i$ increasing from zero with slope one to the midpoint and decreasing with slope minus one to zero. Its area is $a^2/(4n^2)$. Put
$$
                    p=p_0+\sum_i \theta_i v_i .
$$
Choose a vertex of $[-1,1]^n$ subject to preserving all replies, $q$ and $C$. There are at most $m+2$ equalities, so at least $n/2$ coordinates have absolute value one. If necessary negate the vector to have $\sum_i(\theta_i)_+\ge n/4$. The perturbed law still has Lipschitz constant four and stays in $[0,1]$. At $B=1$ no switch benefits the original law. The new excess is lower by
$$
            8\mathbb E[Z(p-1/2)_+]\ \ge\ \ell a^2/(2n).
$$
Again any estimate must miss one price by at least half this amount.

## Boundary and interpretation

With $p\le1/2$ known, the separate row never benefits from flipping and **one** total $C$ suffices. The lower construction places the uncertainty exactly where the conditional majority can change. Without a bound on that change, even a very fine fixed partition can hide almost entirely predictable reversals. The public magnitude distribution is continuous in this theorem. A known finite support of fixed size can be exhausted by conditional counts. The one-bit quantizer rate, the number of expectation replies and the cost of obtaining them are three different resources.

[Plan](../plans/encoder-information.md) · [Exact arithmetic controls](calibration.py) · [Transcript](calibration.txt)
