# The two-case linear score needs order d log d adaptive probes

For the final gap test of the H1 scalar reduction, let $d=2^K$, $t=d/2$, $\lambda=\sqrt{2\ln(4d)}$, and fix **any** active half $S$ of the columns. Take $u=1_S/\sqrt t$. Given raw sign access to a sign Hadamard $A$, distinguish
$$
 F(A)=\frac{1}{d}\sum_p
 \frac{\cosh(\lambda (Au)_p)}{\cosh(\lambda/\sqrt t)^t}
 \ \le 1
 \qquad\text{from}\qquad
 2\le F(A)\le4.
$$
Only inputs in these cases need be answered. The bank has one row.

For every sufficiently large $K$ there is a fixed vector of **disclosed** signs $c_j$ for which every correct deterministic fully adaptive algorithm uses more than $dK/300$ scalar probes on a constant fraction of all permutations $\pi$ of $G=\mathbb F_2^K$, counting only permutations in the low case. The entire input family has the form
$$
 A[p,j]=c_j\chi_p(\pi(j)),\qquad
 \chi_p(y)=(-1)^{p\cdot y}.
$$
Physical column indices are identified with $G$ and row labels are known. Arbitrary computation is allowed. The signs can be chosen independently of the algorithm. In fact, conditional on the low case the probability of needing that many probes is at least $1-\exp(-\Omega(d^{2/3}))$.

The matching upper order on this family is immediate. Read the $K$ coordinate rows at each active column to obtain its label. Insert $c_j$ on the resulting labels and zero elsewhere. An ordinary Walsh transform and $O(d)$ further scalar operations give $F$ in the exact arithmetic model of the H1 scan. This leaves the general $\widetilde O(d)$ gap test open. A selector need not call this test.

## Typical colors and low scores

Put $a_j=c_j1_S(j)$ and call $a_j$ the color of column $j$. Use reference frequencies
$$
 b_0=1/2,\qquad b_{+1}=b_{-1}=1/4,\qquad \epsilon=1/200.
$$
Call $(c,\pi)$ regular if for every affine subspace $C\subseteq G$ of size at least $d^{2/3}$, the fraction of its labels $y$ of each color $a_{\pi^{-1}(y)}=a$ is at most $b_a+\epsilon/2$.

For independent uniform $\pi$ and independent uniform active signs, irregularity has probability $\exp(-\Omega(d^{2/3}))$. Indeed, the label colors have the law of independent colors with frequencies $b$ conditioned on exactly $d/2$ zeros. The conditioning event has probability at least $1/(d+1)$ by the central binomial coefficient. For any fixed large affine space and color, the unconditioned upper tail is at most $\exp(-\epsilon^2|C|/2)$ by the elementary bounded-sum inequality. There are at most $2^{K(K+1)}$ affine spaces by listing an offset and $K$ possibly redundant generators. The union bound suffices.

Here is a constant lower bound on the probability of the low case for those same random active signs, even with $\pi$ fixed arbitrarily. For each $p$ and orientation $\sigma=\pm1$, the variable $Z=\sigma\sum_j a_j\chi_p(\pi(j))$ is a sum of $t$ independent uniform signs. Put $\beta=\lambda/\sqrt t$. Then $F$ is the average of the $2d$ variables $Y=\exp(\beta Z)/\cosh(\beta)^t$ of mean one. If $Z\ge\lambda\sqrt t$ then $Y\ge4d$, since $\cosh(\beta)\le\exp(\beta^2/2)$.

Under the probability measure with density $Y$, the summands of $Z$ are still independent, each of mean $\tanh\beta$. Write $\mu=t\tanh\beta$ and $X=Z-\mu$. We have
$$
 0\le\lambda\sqrt t-\mu\le t\beta^3/3=o(\sqrt t),
 \qquad \mathbb E_Y X^2\ge t/2,\qquad \mathbb E_Y X^4\le 4t^2
$$
for large $d$. The first bound follows by integrating $\tanh^2 x\le x^2$. For the last two, each variance is $1-\tanh^2\beta$ and the fourth moment of the centered sum is at most $16t+3t(t-1)$. Interpolation gives
$$
 \mathbb E_Y X_+ =\tfrac12\mathbb E_Y|X|
 \ge \frac{(\mathbb E_Y X^2)^{3/2}}{2(\mathbb E_Y X^4)^{1/2}}
 \ge \sqrt t/12.
$$
The contribution to this first moment from $Z<\lambda\sqrt t$ is $o(\sqrt t)$. Cauchy and $\mathbb E_Y X^2\le t$ give $\Pr_Y(Z\ge\lambda\sqrt t)\ge 1/24^2$ for large $d$.

Whenever at least one term is high, $F\ge2$, and then $(F-1)_+\ge F/2$. Consequently
$$
 \Pr(F\le1)\ge\mathbb E(1-F)_+=\mathbb E(F-1)_+
 \ge\frac1{4d}\sum_{p,\sigma}\mathbb E[Y1_{\{Z\ge\lambda\sqrt t\}}]
 \ge\frac1{1152}.
$$
No independence between different terms is needed. By averaging and Markov, fix $c$ for which the probability of the low case over $\pi$ is at least $1/2304$ and irregularity still has probability $\exp(-\Omega(d^{2/3}))$. For example, exclude the signs whose conditional irregularity exceeds the square root of its overall bound.

## A short cycle that changes the score

Fix a terminating transcript on a regular low permutation. For each column $j$, let $C_j$ consist of labels consistent with all its replies and let $n_j=|C_j|$. Each reply imposes one binary linear equation, so $C_j$ is affine and $n_j\ge d2^{-q_j}$ for $q_j$ probes to that column. Every permutation using only these allowed labels gives exactly the same transcript by determinism. This holds even if some intermediate permutations below fall outside the promise.

Call $j$ heavy if $n_j<d^{2/3}$. When the transcript has at most $dK/300$ probes, fewer than or equal to $d/100$ columns are heavy since each uses more than $K/3$ probes.

Start with all light columns. Repeatedly remove a remaining column $j$ if the currently remaining labels $Y$ satisfy
$$
 |C_j\cap Y|\le(b_{a_j}+\epsilon)n_j. \tag{1}
$$
The remaining labels are precisely the images under $\pi$ of the remaining columns. Delete $\pi(j)$ at each removal. Choose the least eligible column whenever there is a choice.

If removal stalls on a nonempty set, put an arc $j\to k$ there whenever $\pi(k)\in C_j$ and $a_j\ne a_k$. Regularity and the failure of (1) give every remaining vertex more than $\epsilon d^{2/3}/2$ outneighbors. There is a directed cycle of length at most
$$
 L=\left\lceil (4/\epsilon)d^{1/3}\ln d\right\rceil.
$$
Indeed a uniform sample of $L$ remaining vertices with replacement hits every outneighborhood with positive probability by a union bound. The induced directed graph on the sampled set has minimum outdegree at least one. Record a simple cycle, remove all its vertices and labels, and resume (1). Continue until empty.

Each recorded cycle independently permits reassignment of each member's label to its successor's label. The cycles are disjoint. For a cycle $D$ of length $l$, let $\Delta_D(p)$ be the change in $\sum_j a_j\chi_p(\pi(j))$ on applying it. This is a Walsh sum whose $l$ nonzero coefficients are differences of distinct colors and have magnitudes between one and two. Orthogonality and the direct bound imply
$$
 \mathbb E_p\Delta_D(p)^2\ge l,\qquad
 |\Delta_D(p)|\le 2l,\qquad
 \mathbb E_p|\Delta_D(p)|\ge 1/2.
$$
If there are more than $4\lambda\sqrt t$ recorded cycles, some $p$ has $\sum_D|\Delta_D(p)|>2\lambda\sqrt t$. The maximum and minimum attainable values at that row differ by this sum, so some subset gives absolute value greater than $\lambda\sqrt t$. Its score exceeds two.

Apply that subset one cycle at a time starting from the original low permutation. Each move multiplies $F$ by at most $\exp(2\lambda L/\sqrt t)\le2$ for sufficiently large $d$, by bounding the change of each signed exponent. At the first crossing of two the score belongs to $[2,4]$. This is another promised input with all the original replies, contradicting correctness. Thus the total number of vertices removed by cycles is at most
$$
 R=\left\lceil 4\lambda\sqrt t\, L\right\rceil
 =O(d^{5/6}(\ln d)^{3/2})=o(d/\ln d). \tag{2}
$$

## Counting the transcripts that can stop

For a fixed short transcript, count regular low permutations on which a correct algorithm terminates there. List the set $E$ of vertices removed by cycles in (2). There are $\exp(o(d))$ possible sets since $\sum_{i\le R}\binom di\le (R+1)d^R$. Assign the labels of heavy vertices and $E$ first, with at most $n_j$ choices each. Now (1) alone can delete all other vertices, testing against the labels still unused.

To check this last point, take the original order of removals by (1), omitting the cycles. Moving every cycle earlier only shrinks the available label sets, so this order still works. The least eligible vertex rule also works. After any such removal the remaining original order still works by the same monotonicity. The decoder can therefore choose each next vertex from the transcript, $E$ and previously assigned labels, without knowing any future labels. At this step there are at most $(b_{a_j}+\epsilon)n_j$ choices by (1).

The resulting count is at most
$$
 \exp(o(d))\left(\prod_j n_j\right)
 \exp\left(
  \tfrac d2\ln(0.505)+\tfrac d2\ln(0.255)
  +(d/100+R)\ln4\right).
$$
Indeed exactly half the colors are zero and the other half use the same threshold regardless of sign. Every exceptional column forfeits at most $\ln4$ in the exponent. The coefficient
$$
 -\tfrac12\ln(0.505)-\tfrac12\ln(0.255)-\tfrac1{100}\ln4
 >1.010
$$
strictly exceeds one. This is where using two signed active colors pays for the permutation count.

The Cartesian products $\prod_j C_j$ of distinct terminal transcripts are disjoint even among arbitrary, possibly nonbijective label assignments. Their first differing answer is forced by the common next probe. Summing $\prod_j n_j$ over them therefore gives at most $d^d$. The total regular low permutations stopping after at most $dK/300$ probes number at most $d^d\exp(-(1+\Omega(1))d)$, an exponentially small fraction of $d!\ge(d/e)^d$. Combining with the initial choice of signs proves the claim.

## Limits of the test

One recorded cycle already has a direct interpretation. If its two vertices have colors zero and one, switching them changes a Walsh row by zero or two in absolute difference, with equal frequency. Many disjoint cycles let one choose a different subset for each proposed target row. For a monochromatic cycle every change is zero, and if all active signs coincide the entropy used in the count falls to $\ln 2<1$. In the present known-label convention an all-positive active support would also make row zero enormous. Column signs are part of the supplied Hadamard and are disclosed in this lower bound.

The transcript counting step is related to the ramp argument in the H1 permutations note. That argument uses a proposed output mask and a bound on all admissible matchings. Here the columns have only three colors, a promise excludes very high scores, and only short moves through a common transcript are used to reach the second promised interval.
