# Replacing affine pieces by a bound on the label indicators

Use the two promises and the exact-real cost model of [testing a prediction](moving.md#conclusion). Keep at most $p$ disjoint exceptional row sets, a common arbitrary sign multiplier on each, and the density condition only when both signed axes are hidden. Replace the affine-flat condition by
$$
             \|1_C\|_{\mathcal A}
                 =\sum_{\xi\in G}|\widehat{1_C}(\xi)|\le L
                    \quad\text{for each exceptional set } C,
$$
where $G=\mathbb F_2^m$, $n=2^m$, $\widehat f(\xi)=n^{-1}\sum_x f(x)\chi_\xi(x)$ and $L\ge 1$ is a supplied polylogarithmic bound. There is no condition on the Walsh norm of the **column multipliers**. The same conclusion holds. Deterministic charged $\widetilde O(n)$ work gives the circuit and hence $\widetilde O(m_0 n)$ work gives a sharp shared [HS mask](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) and the transforms for $m_0\ge1$ arbitrary real inputs.

An affine-flat indicator has norm one, as seen by averaging the defining characters with signs. Restricting a function along any affine map does not increase this norm, since each character pulls back to a signed character. A product has norm at most the product of the norms by convolution. None of the sets or indicators has to be given.

## Obtaining a dense piece for analysis

For every nonempty exceptional set $C$ of size $c$, there is an affine flat $Y=y_0+U$ of size $u$ with
$$
                  c/H\le |C\cap Y|\le u\le c,\qquad
   H=8D^{12}/\alpha,\quad D=2^{16}\alpha^{-10},\quad \alpha=1/(2L^2).
$$

Indeed Parseval and interpolation between the first and fourth norms give
$$
       c/n\le L^{2/3}\left(\sum_\xi|\widehat{1_C}(\xi)|^4\right)^{1/3}.
$$
The sum in parentheses times $n^3$ counts additive quadruples in $C$. Thus there are at least $c^3/L^2$. Apply the elementary Balog–Szemerédi–Gowers calculation in [From energy to a joint flat](../../drafts/reconstructing-hadamards-near-walsh.tex) to this one set. It yields $C'\subseteq C$ of size at least $\alpha c/4$ with $|C'+C'|\le D|C'|$. By [Gowers, Green, Manners and Tao, Theorem 1.2 with Conjecture 1.1](https://arxiv.org/pdf/2311.05762v2#page=2), at most $2D^{12}$ cosets of a subspace of size at most $|C'|$ cover $C'$. Take the most occupied one. This use of a structural theorem is existential. In particular the algorithm spends no time searching for a subspace promised by that theorem.

## A localized vector without all the frequencies

Run the [moving predictions](moving.md#from-a-test-to-a-circuit) and suppose the prediction $B$ passes its orthogonality check but is wrong on $s>0$ physical rows $S$. Each current group has a known label set $I_b$ of Walsh norm at most $L_0=1+2pL$. The labels are distinct within that group. We justify the same assertions for the hidden axes below.

Take a largest remaining wrong piece $C$ in label coordinates. It has $c\ge s/p$ and shares an actual multiplier $\sigma$ and predicted multiplier $\tau_b$. Put $Z=C\cap Y$ in the preceding lemma, $d=|Z|$, $P=pH$, $J=PL$. Then
$$
               s/P\le d\le u\le s,\qquad \|1_Z\|_{\mathcal A}\le L .
$$

Put $f=(1-\sigma\tau_b)/2$. Fix $x_0$ with $f(x_0)=1$, and define
$$
       g(x)=d^{-1}\sum_{y\in Z}\chi_{y+y_0}(x+x_0),
       \qquad v=\chi_{y_0}\tau_b f g .
$$
Here $g$ is constant on cosets of $U^\perp$, $g(x_0)=1$, and
$$
     \sum_x |g(x)|\le nL/d\le nJ/u,\qquad
     \sum_x g(x)^2=n/d .
$$
The first estimate uses exactly the Walsh norm of $1_Z$. When some frequencies in $Y$ are absent, $g$ can have nonzero values in more than one coset. Its total absolute mass replaces the single-coset support bound.

By expanding $g$, $v$ is a combination of the half differences of the rows in $Z$. Those lie in the span of the predicted rows in $S$ since both tables are orthogonal on the same scale and agree off $S$. Thus
$$
    v=\sum_{i\in S}c_i B_i,\qquad
    1\le \sum_i |c_i| \le\sqrt{s/n}\|v\|_2\le\sqrt P .
$$
The first bound follows at $x_0$. For the projection $\Pi_b$ onto all predicted rows in group $b$, let $h=\chi_{y_0}\tau_b\Pi_b v$. Then $\|h\|_{\mathcal A}\le\sqrt P$ by the same expansion. Moreover $\chi_{y_0}\tau_b g$ belongs to the group span, so
$$
           \sum_x g(x)h(x)=\sum_x f(x)g(x)^2=\|v\|_2^2\ge n/s .
$$
Since $g$ is constant on each coset, at least one coset average of $h$ has absolute value at least $(n/s)/(nL/d)\ge 1/J$.

## How to hit the right row and column

Try all $u=2^r$, all groups $b$ and the two rank-disperser lists of maps $R,T$ in [the projection test](moving.md#base-points-on-every-possible-coset). For the good maps both are bijective on $U$.

* On the rows, try $Ry_i=a$ for every $a$ in a multiset on $r$ bits of bias at most $1/(2LH)$. The inverse map on $Y$ is affine. In these coordinates $Z$ has relative density at least $1/H$ and indicator norm at most $L$. The sample mean therefore differs from the density by at most $1/(2H)$ and the design visits some row of $Z$. There are at most $n/u$ rows per $a$ in the candidate group.
* On columns use $X_t=t+\operatorname{im}T^\top$ with bias at most $1/(4J^2)$ for $t$. The same affine surjection as before and $\|h\|_{\mathcal A}\le\sqrt P$ give a base point with $|\Pi_b v|\ge 3/(4J)$.
* In the kernel formula (4) of [that test](moving.md#sample-the-projection-at-these-points), retain $|\lambda(q)|\ge u/(8J^2 n)$. The tail costs at most $1/(8J)$ by $\|v\|_1\le nJ/u$. The retained list has at most $8J^2 L_0 n/u$ shifts. The common sampler with $\epsilon=1/(8L_0 J^2)$ has pointwise error at most $L_0\epsilon\sum |c_i|\le1/(8J)$.

Probing every designated row on the sampled translates costs $\widetilde O(n)$, including computing the sample since the base-point count times the retained shift count is $\widetilde O(n)$. If all cells agreed, the hit row of $Z$ would force $f$ and hence $v$ zero on every such translate. This contradicts the base-point bound.

## Labels and refinement

With given coordinates the exceptional sets stay intact under every signature split. The predicted group indicators are sums of disjoint piece indicators, possibly including the clean complement. This gives the claimed $L_0$ bound. The same reasoning works after [finding coordinates with hidden labels](hidden-cosets.md#finding-a-coordinate-system).

Specifically, selecting distinguishing columns and detecting dependence use only the number of row types and the density gap. Each piece undergoes an affine bijection followed by a common translation for that piece, so all its labels are distinct and the norm is preserved. The cost majorant in [the column majority](hidden-cosets.md#reading-the-other-column-labels) is a sum of at most $2p$ piece indicators, allowing multiplicity, with mean at most $1/2-2\delta$. Use bias at most $\delta/(2pL)$ in that step. The average cost on every required translate is then at most $1/2-\delta$, which is enough for both majorities. Within each residual group the observed labels are injective, so each subsequent group still has indicator norm at most $1+2pL$.

The same representative predictions, orthogonality check and whole-column refinements now give the circuit. The method does not need to list a partition of a small-norm set into flats.

For example, on six bits the frequency set $C$ specified by first two bits zero and next two bits **not** both zero is a difference of nested flats. Its indicator has norm $3/2$ (three nonconstant coefficients of magnitude $1/4$ in the middle pair, and constant $3/4$, times a norm-one factor). Multiplying its Walsh rows by the character of the fifth bit just permutes those rows. Starting from Walsh, take $y_0=0$, $Y$ given by bits one, two and six zero, and $x_0=e_5$. Thus $s=c=12$, $u=8$, $d=6$. The localizer $g$ is zero for $x_5=0$. For $x_5=1$ it is one when $x_3=x_4=0$, and $-1/3$ otherwise. Here $fg=g$ and $\|v\|_2^2=64/6$. Dropping everything but the first coset would use absent frequencies. The example illustrates the argument and also has an easy separate solution.

A bound on the number of multipliers alone would go further. For instance translate by a fixed nonzero bit on the labels whose other $2k$ bits $(a,b)$ satisfy $a\cdot b=1$. This is again a row permutation with one nontrivial multiplier. Yet the indicator has Walsh norm at least $(2^{2k}-1)2^{-k-1}$, since the Walsh coefficients of $(-1)^{a\cdot b}$ on those bits have absolute value $2^{-k}$ by summing first in $b$. Thus even orthogonality plus one multiplier does not supply the norm bound on the displayed label set. The [single-switch argument](pieces.md#two-useful-boundaries) still solves that example.
