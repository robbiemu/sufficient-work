# Polylogarithmic randomness for the scored mask

The [structured mask](mixed.md) and [one score](score.md) can be obtained from **$O(\log^4 n)$ random bits** with $\widetilde O(n)$ generator work on all sufficiently large dyadic orders. Allow also [odd binary width](odd.md). For each fixed list of $n\le J\le n^2$ real tests of norm at most one the probability of any failure at $\lambda=\sqrt{2\ln(4J)}$ tends to zero. One fixed real quadratic score is at most its trace with joint probability bounded below by an absolute constant. Every generated mask has Walsh peak $2^{\lceil(\log_2 n)/2\rceil}$.

The generator is independent of the list, table and score. Checking the tests and choosing a seed deterministically are separate costs. Even if one could cheaply check the [one-bit weighted inequality](smooth.md#one-bit-or-a-piecewise-quadratic-weight), enumerating these seeds would still be too expensive.

## How close a permutation is enough?

Keep the random linear split for now. For $k=\log_2 n$, use $K=128k$. Use independent sources for $K$-wise uniform signs and a permutation of the $N$ frequency slots such that the joint law on any at most $K$ specified arguments is within $n^{-4K}$ in total variation of uniform distinct images. Repeated frequencies are assigned after this permutation. Thus each monomial in at most $K$ mask entries changes in expectation by at most $2n^{-4K}$ conditional on the split. The signs and permutation here refer to the second factor in [formula (1)](bent.md).

The [even](score.md) and [odd](odd.md) score arguments transfer immediately. From the symmetric part remove the diagonal and, for even width, the displacement means, since exact bent autocorrelation still holds on **every** seed. Scale the remaining matrix to Frobenius norm one, unless zero. The coefficient $\ell_1$ norm of the quadratic form is then at most $n$. Thus its first, second and fourth moments change by $O(n^{4-4K})$. The negative part still has constant expected magnitude and the sign probability bound follows.

Write $S=\langle f,q\rangle$. For polynomial tests in $S$ through degree $K$ with ordinary coefficient sum in absolute value at most $n^K$, conditional expectation changes by at most $2n^{-4K}n^K n^{K/2}$ since $\|f\|_1\le\sqrt n$. We will majorize the tail event by such polynomials. The important point is to save a **vanishing factor** even at the base variance, where an ordinary power bound would lose it.

## Transferring the sharp tail

Work conditional on one split passing the cuts of [the mixed proof](mixed.md#two-exceptional-ranks). Write $\mathbb E$ for full randomness after this split. Set
$$
     C_z(t)=\sum_{j=0}^{16k}\frac{(zt)^{2j}}{(2j)!}.
$$
For $z=\lambda/V$ in that proof, $C_z(\lambda)\ge e^{z\lambda}/4$ for large $n$. Indeed $z\lambda\le 2\ln(4n^2)\le4k$ eventually, so the exponential series after $32k$ has negligible tail by the ratio bound and $m!\ge(m/e)^m$. At $V>1$, $4e^{-z\lambda} C_z(t)$ majorizes the event. Its expectation is $O(J^{-1/V})$ by the previous moment comparison and transfers as above. The exceptional split probabilities are unchanged.

On the base split use the finite measure on $Y=|S|-\lambda$ given by
$$
             \mu(I)=e^{-\lambda^2/2}\mathbb E[e^{\lambda |S|}1_{Y\in I}].
$$
It has bounded mass and, for $0\le b\le\lambda$,
$$
         \int e^{b|Y|}\,d\mu\le O(1)e^{b^2/2}.
$$
Indeed apply the mixed product estimate at $\lambda\pm b$. Its log bound $z^2/2+o(1)$ holds throughout $0\le z\le2\lambda$ by the identical group estimates. Also, uniformly for $0<\delta<1$,
$$
                 \mu([-\delta,\delta])=O(\delta+1/\lambda)+o(1).
$$
To see this, the strict hot saving or a forced exceptional edge costs $o(1)$ after this tilt as in the [base calculation](mixed.md#at-the-base-level). For the remaining matchings of variance at most $1/2$, the exponential moment costs at most $2e^{\lambda^2/4}$. For larger variance the [tilted sign kernel](score.md#losing-vanishing-probability-on-linear-tests) gives $O(1/\lambda)$ on each interval of length $1/\lambda$ under the conditional tilt of either sign. Cover the two intervals and average with the conditional moment weights.

Take odd $r\sim\ln k$, $D=100\sqrt r$, $X=(t^2-\lambda^2)/(2\lambda)$ and
$$
 H_r(X)=\left(\frac{T_r(X/D)}{r X/D}\right)^2,
$$
a polynomial with the removable value one at zero. Here $T_r(\cos u)=\cos(ru)$. On $|X|\le D$ this is at most $\min(1,D^2/(rX)^2)$ by the multiple-angle sine bound. On $|X|\le D/(4r)$ it is at least $1/4$ by the small-angle sine bound. Therefore a majorant is
$$
          16e^{-\lambda^2} C_\lambda(t)\left[H_r(X)+1/r\right].
$$
Indeed for $\lambda\le|t|\le\lambda+1/\sqrt r$ the first term suffices. Above this range use monotonicity and the same Taylor estimate at $\lambda+1/\sqrt r$, where the exponential grows by $e^{\lambda/\sqrt r}>r$. Both majorants have degree less than $K$ and coefficient norm below $n^K$ eventually. For example $T_r$ has coefficient norm at most $3^r$ by the two-term recursion, the substitution costs at most $(1+\lambda)^{2r}$ and the series norm is at most $e^\lambda$.

For $t=S$ we have $|Y|/2\le |X|\le |Y|+Y^2/(2\lambda)$. On $|X|\le D$ the integral of $H_r$ against $\mu$ tends to zero by separating $|Y|\le r^{-1/4}$ and applying the interval estimate. On $|X|>D$ bound $H_r\le (2|X|/D)^{2r}$ by the Chebyshev formula outside the unit interval. From the exponential bound with $b=\sqrt j$, using $x^j\le (j/(be))^j e^{bx}$ for $x\ge0$, the $L^j(\mu)$ norm of $Y$ is at most $2\sqrt j$ for $j=2r,4r$ eventually. Thus $\|X\|_{2r}\le 4\sqrt r$ and the last integral is $o(1)$ too. Since $C_\lambda(S)\le e^{\lambda|S|}$, the expected majorant is $o(e^{-\lambda^2/2})=o(1/J)$. This transfers and gives the same union bound as in the full law.

## A shuffle using few bits

On the binary group of order $N$, take one step by choosing a fresh uniform shift $a$. For $a\ne0$ use one fair swap coin per pair $\{x,x+a\}$ with $K$-wise independence, indexing by the lesser endpoint. For zero shift do nothing. Compose $3\log_2 N$ steps per epoch.

Track any $j\le K$ distinct labels. Couple to walkers using a fresh independent fair bit per walker at each step to decide whether to add $a$. Until two tracked points share a pair these steps can agree exactly. The probability of a conflict over the epoch is $O(K^2\log N/N)$ by exposing each shift after the past. With probability at least $1-N^{-2}$ the shifts span the group by a union bound on annihilating characters. Conditional on any spanning list, the independent walkers finish independently uniform. Thus from any ordered distinct tuple the epoch law differs from uniform distinct positions by $O(K^2\log N/N)$ in total variation, including the cost of collisions of independent endpoints.

Uniform distinct positions are stationary. The distance between any two epoch transition laws is at most twice that bound, hence at most $n^{-1/4}$ eventually. Couple optimally from the current tuples at each epoch and keep equal tuples together. After $16K$ epochs distance to stationarity is at most $n^{-4K}$ as required.

For each step use fresh random coefficients of a degree below $K$ polynomial over the field of size $N$, one fixed binary component of its evaluations giving the coins by Vandermonde interpolation. Use the same procedure separately for the signs. Enumerating monic polynomials and testing all monic divisors up to half the degree finds a defining irreducible in $\widetilde O(N^{3/2})$ work. This uses just the basic existence of binary finite fields. The steps take $O(k^4)$ random bits and $\widetilde O(N)$ operations excluding field setup. Finally take $k$ independent uniform binary matrices of size $k$ and use the first invertible as the coordinate split. If none is invertible use the identity. This costs $k^3$ bits and changes event probabilities by $o(1)$ since $\prod_{i=1}^k(1-2^{-i})$ is bounded away from zero. Each choice still gives the claimed Walsh peak.

At $N=4$ two independent spanning shifts suffice for the independent walkers to end uniformly. Two tracked positions in the actual permutation can never end equal. This is why the coupling includes both the possible shared pair during an epoch and the change to distinct endpoints.
