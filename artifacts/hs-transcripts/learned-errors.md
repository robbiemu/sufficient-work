# Paying for independent directions of error

The [verified-step algorithm](directions.md#learn-only-the-rows-that-spoil-a-step) reads a physical row only after a product check fails. Counting essentially different rows can be too expensive. Here a failed check buys a **direction in the space of row errors**. Each step protects against every linear combination of the learned errors at once, including combinations with negative or large coefficients.

Let $A$ be the actual raw sign Hadamard of order $d$, $1\le m\le d$ and $u_i$ the unit bank rows or zero. Put
$$
                 \|z\|_X=\max_i\sum_j |u_{ij}|\,|z_j|.
$$
Ignore coordinates vanishing throughout the bank when a norm is needed. The following is a sufficient condition in the [charged model](../kh-sprint-2026-12-19/h1/scan.md#statement).

* At cost $P$ including any setup and observations, obtain a sign table $T$ with $\widetilde O(d)$ rows by a linear circuit of size $S$. Given a fully read row $r$ we can choose a signed row $t(r)$ of $T$ at cost $L$. The rule is fixed before the walk. It can also use the physical row index.
* For the **actual** rows there is some subspace $U$ of dimension at most $k$, with
$$
        \operatorname{dist}_X(r-t(r),U)\le b
        \qquad\text{for all physical rows }r.                         \tag{1}
$$
  Take $k,b\ge1$ at most polylogarithmic. Only bounds are needed. Neither $U$ nor coefficients nor witnesses are supplied.
* Exact forward products of $A$ by polynomially bounded integer vectors cost $Q$ per vector including all access. As [before](directions.md#learn-only-the-rows-that-spoil-a-step), products just on signs suffice up to logarithms.

Then one shared mask at the original [HS target](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) takes deterministic total work
$$
                 P+\widetilde O(S+L+md+mQ).                           \tag{2}
$$
If the products are guaranteed in probes only, (2) gives the corresponding access reduction, not the arithmetic guarantee for their implementation.

The mask is correct even if (1) fails. Cap the retries and use the [scan](../kh-sprint-2026-12-19/h1/scan.md) as a fallback. Only the claimed cost uses (1). The test of each accepted proposal is valid on all completions giving the same replies, whether they have the same error space or none. There is a [version without supplied row labels](#matching-the-template-only-after-a-failure).

## Preparing for the span

Keep the span $W$ of errors $r-t(r)$ at previous failed checks. Start with $W=0$. Fix
$$
        N=\lceil 8k\ln(8d)\rceil,\qquad R=16b\sqrt N .
$$
When $N>d$ one can use the scan at bounded orders. At any state with $\dim W<N$, prepare directions giving the second-moment guarantee of [the verified-step algorithm](directions.md#the-task-within-one-step), at error $\beta/4$, for **all** sign rows $r$ with a signed template $t$ satisfying
$$
                  \operatorname{dist}_X(r-t,W)\le R.                 \tag{3}
$$
This covers an infinite set of potential error coefficients. The algorithm does not test (3).

For one label write the requested vector as $a=U_0+V\odot r$ with $|U_{0j}|+|V_j|\le|u_{ij}|$. The state and label determine $U_0,V$. Find an orthonormal basis $f_1,\ldots,f_l$ for $\operatorname{diag}(V)W$ by Gram–Schmidt, skipping zero residuals.
If (3) holds, write
$$
        a=a_0+\sum_{\nu=1}^l c_\nu f_\nu+z,\qquad
        a_0=U_0+V\odot t,\qquad \|z\|_1\le R .
$$
The sum of basis terms has norm at most $2+R$, so $\|c\|_1\le(2+R)\sqrt N$. Put
$$
 P_*=4+R+(2+R)\sqrt N,\qquad \eta=\frac{\beta^2}{10^8 P_*^4},
 \qquad
 H=\left\{j:2|u_{ij}|+(2+R)\sqrt{\sum_\nu f_{\nu j}^2}>\eta\right\}.
$$
By summing squares, $|H|\le(8+2(2+R)^2 N)/\eta^2$. On its complement $|z_j|\le\eta$, regardless of the coefficients. The set is computed once per label.

Use the [same diagonal sign mixing](directions.md#mix-the-same-directions-with-a-family-of-diagonal-signs) with bias and requested accuracy $\eta$. For each modulation, before constructing the common list, request the modulated vectors from
$$
      a_0,\quad f_\nu,\quad e_j\ (j\in H)
$$
and all pairwise half-sums and half-differences in this list, for each signed template row separately. Include coordinate tests on all positions, and include $U_0$ alone. Here $e_j$ denotes a coordinate vector. There is only **one** template row variable in any test. In particular this does not compare every pair of rows of $T$.

Each test has an envelope of norm at most one even after taking the coordinatewise maximum over the two possible signs at a template entry. There are $\widetilde O(m)$ labels before crossing with the rows. The charged construction in [the direction lemma](directions.md#charged-construction-and-signing) therefore applies, including to the explicitly given terms. The extra orthogonalizations and lists cost $\widetilde O(md)$.

Let $K$ be the empirical second moment of the resulting list and $E=K-I$. Every entry of $E$ has magnitude at most $2\eta$ by mixing. Each bilinear error on the displayed vectors within one list has magnitude at most $2\eta$ by polarization. Set $v=a-z_{H^c}$. It is a linear combination of that list with sum of absolute coefficients at most $P_*$. Thus
$$
 |v^\top E v|\le2\eta P_*^2,\quad
 \|z_{H^c}\|_2^2\le\eta R,\quad
 |z_{H^c}^\top E z_{H^c}|\le2\eta R^2 .
$$
Also $\|v\|_2\le P_*$. By Cauchy for $K$ and for $I$, the mixed error is at most
$$
 |v^\top E z_{H^c}|
 \le P_*\sqrt{(1+2\eta)(\eta R+2\eta R^2)}
             +P_*\sqrt{\eta R}
 \le4P_*^2\sqrt\eta .
$$
Adding gives $|a^\top E a|\le4\eta P_*^2+8P_*^2\sqrt\eta<\beta/4$.

## The number of failed checks

Use the bounded integer products to [verify each step](directions.md#learn-only-the-rows-that-spoil-a-step) to additive error $\beta/8$. Accept at estimated error at most $\beta/2$ for every actual test. On a failure read one offending row $r$, evaluate $t(r)$ and append $z_j=r-t(r)$, then retry without advancing. Keep the span across all states. Its dimension rises at each insertion. Indeed for insertion $j$
$$
       \operatorname{dist}_X(z_j,\operatorname{span}(z_1,\ldots,z_{j-1}))>R
$$
by (3) and the gap between the failed check and the prepared accuracy.

Suppose there are $N$ insertions. On the used coordinates take dual unit functionals $g_j$ vanishing on the preceding span with $g_j(z_j)>R$, by separation in the quotient norm. The matrix $M_{ij}=g_i(z_j)$ is triangular. Each column of $M$ has entries bounded by $2\sqrt d$. By (1) it is the sum of a column in a common space of dimension at most $k$, with entries bounded by $2\sqrt d+b$, and an error column with entries bounded by $b$. Expand the determinant by multilinearity. Terms choosing more than $k$ columns from the common space vanish. Bounding the rest by products of column norms gives
$$
 R^N<|\det M|\le (2b\sqrt N)^N(1+2\sqrt d/b)^k<R^N ,
$$
where the last inequality uses $N\ge8k\ln(8d)$. These separating functionals and the expansion are for the proof only.

Thus fewer than $N$ failed checks occur. Choose the number of modulations and the direct second-moment list size for the worst allowed dimension and label count, padding the request list by zero tests. This fixes the walk parameters, including the direction count, before any retries. Accepted steps and the outer choices are exactly those justified by [the product walk](converse.md#spending-the-products). Each trial costs $\widetilde O(S+L+md+mQ)$, including any complete row read. The number of trials is polylogarithmic, proving (2). If at most $k'$ exceptional rows violate (1), simply enlarge the comparison space by their errors. This adds at most $k'$ to the dimension in the analysis.

## Matching the template only after a failure

Here is one form of the hypotheses without labels. Suppose $T$ is a raw Hadamard with a known fast circuit. For each physical row there exists some signed row $t$ with
$$
             r-t=v+e,\qquad v\in U,\quad
             \|e\|_X\le b,\quad \|e\|_2\le\sqrt d/10 .                \tag{4}
$$
There is no assumed correspondence, even a hidden permutation. Use the nearest signed row of $T$ as $t(r)$. Compute $Tr$ and take the largest absolute coordinate with its sign. A transpose circuit applied to the corresponding signed coordinate vector retrieves the row. This costs $L=O(S+d)$.

For the proof let $\Pi$ project onto $U$ and fix one witness (4) per row. At most $100k$ actual rows have $\|\Pi r\|_2>\sqrt d/10$ by orthogonality. Among all others the witnesses must use distinct template rows up to sign. Indeed after orienting two rows to the same witness, their projected difference has norm at most $2\sqrt d/10$ and their complementary difference at most $2\sqrt d/10$ by (4), contradicting distance $\sqrt{2d}$. At most $100k$ of the distinct template rows can have $\|\Pi t\|_2>\sqrt d/10$. For all remaining pairs,
$$
              \|r-t\|_2\le\|\Pi r\|_2+\|\Pi t\|_2+\|e\|_2
                         \le 3\sqrt d/10 .
$$
Such a $t$ is the unique nearest signed row. Thus use dimension bound $201k$ in the algorithm. Nothing in this argument attempts to detect which rows are exceptional.

In fact when the bank contains a flat member one can drop the Euclidean condition in (4). Now $\|e\|_1\le b\sqrt d$, so $\|v\|_2\le(2+b)\sqrt d$. If $t$ is not the unique nearest signed row, $\|r-t\|_2\ge\sqrt{d/2}$ by separation. Consequently
$$
 \langle r,v\rangle\ge d/4-b\sqrt d\ge d/8
$$
for sufficiently large $d$. This forces $\|\Pi r\|_2\ge\sqrt d/(8(2+b))$. There are at most $64(2+b)^2 k$ such rows. Increase the dimension bound accordingly. The same proof works for any dictionary separated up to sign by a constant times $\sqrt d$, adjusting the constants. One can also require the approximation in the norm augmented by a flat test solely for matching, regardless of the bank being signed.

## Example and limit

Take $a\ge3$, $d=2^{4a}$, $T$ Walsh and one flat input. Switch the rectangle $F\times F^\perp$ for a subspace $F$ of size $2^a$ by reversing its signs. Orthogonality across the two classes of rows holds by cancellation on $F^\perp$. The change has rank one. Every changed row differs from its nearest template row on $d^{3/4}$ entries, with $\|\cdot\|_X$ error $2d^{1/4}$. All $d^{1/4}$ changed rows can be far from the template and from one another, but a single learned error covers them here. In the algorithm the first failure buys the entire error space in this example. It can also happen that no failure occurs.

For $a=2$ take a two-bit subspace and its six-bit annihilator. This uses a row group of four and a column group of 64 in the order-256 table. With the original physical labels, each nonzero difference is $-2$ times the column indicator of the rectangle. Here the nearest signed row can tie, which is why the unique-nearest example uses $a\ge3$. More generally arbitrary relabelling and negation of the physical rows preserves (4). There are already efficient ways to handle bounded-area changes around Walsh under the [stronger structure used there](../kh-sprint-2026-12-19/h1/area.md). This example distinguishes the cost estimates, without asserting a new optimal algorithm for Walsh switches.

At the other extreme use a flat member and the same single tag for every row. Enlarge $U$ by the tag. Every row $r$ now has an approximant $v$ in the enlarged subspace with $\|r-v\|_1\le b\sqrt d$. Then $\langle r,v\rangle\ge d-b\sqrt d$ and $\|v\|_2\le(1+b)\sqrt d$. As above, summing squared projection lengths gives
$$
                   k+1\ge d(1-b/\sqrt d)^2/(1+b)^2
$$
for $b\le\sqrt d$. Even the best unknown subspace does not justify starting with this trivial table on a flat input. This rules out a bound by (1) in that case. It leaves open whether the procedure itself, on the **specific sequence of failed rows it generates**, could learn enough in far fewer iterations. It also leaves open both fast products and obtaining a useful initial circuit on arbitrary supplied Hadamards.
