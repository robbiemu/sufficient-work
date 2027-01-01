# Keeping an inexact column label removes the clean-row requirement

What should one do with a list of plausible labels? Here even a **wrong** label can be used. After creating tentative row coordinates, find just one large Fourier coefficient of each column. All the resulting errors in the column labels are drawn from a common short list. We do not compute that list or resolve the ambiguities. We pay for the rank of the corrected table.

## Statement

Let $A$ be a supplied order-$n$ sign Hadamard. Suppose there is a representation
$$
             A_{ij}=a_i b_j \chi_{y_i}(v_j)\,\sigma_{c(i)}(j),
       \qquad y_i,v_j\in\mathbb F_2^{m_0}, \quad 2^{m_0}\le np,        \tag{1}
$$
where $\chi_y(v)=(-1)^{y\cdot v}$. The signs $a_i,b_j$, labels on **both** axes, assignment of rows to at most $p$ classes $c$, and class multipliers $\sigma_c$ are all unknown. The labels need not fill either ambient cube. The functions $\sigma_c$ are arbitrary signs on the physical columns. For each class assume that the indicator of its set of labels $y_i$ in this cube has Walsh norm at most $L$. Here the Walsh norm is the sum of absolute normalized Fourier coefficients. Use supplied upper bounds $p,L\ge1$ polynomial in $\log(2n)$.

From just the scalar sign table one can deterministically recover a circuit in $\widetilde O(n)$ charged work and obtain **one shared mask for $m_1$ arbitrary real inputs** at the sharp [HS bound](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md), with all the transformed outputs, in $\widetilde O(m_1n)$ total work for $m_1\ge1$. This uses the [low real rank test](realrank.md), hence the project's exact-real model with large registers.

In particular the disjoint-flat changes in [the earlier recovery argument](hidden-cosets.md) need **no restriction on density or size profile**, even with arbitrary independent signed permutations on both axes. Include the clean complement as one class, of norm at most one plus the number of flats. An entire cube partition into classes is allowed. The result uses neither a bound on the number of exceptional entries nor a bound on how often a particular column multiplier pattern occurs.

## Compressing a panel on the rows

Within a class equal $y_i$ are impossible, since the corresponding rows would agree up to sign. No particular $v$ can occur more than $p$ times among the $v_j$. All columns there are in a common space of dimension at most $p$, spanned by the restriction of $(a_i\chi_{y_i}(v))_i$ to each class separately.

Read an anchor column $j_0$ and multiply every row by its entry there. In the resulting table $A'$ the $a_i$ are gone, $v_j$ is translated by $v_{j_0}$ and $b_j,\sigma_c(j)$ are multiplied by their anchor signs. Use the same notation for these new parameters. As in [the earlier coordinate procedure](hidden-cosets.md#finding-a-coordinate-system), while two physical rows are identical on the selected columns, read both fully and add a full column on which they differ. A new column increases binary rank in the exponent matrix. That rank is at most $m_0+p+1$ by (1). Thus in near-linear work we obtain distinct known binary row words
$$
                r_i=M y_i+d_{c(i)}\in\mathbb F_2^z,\qquad
                z\le m_0+p+1,                                      \tag{2}
$$
where $M$ and $d_c$ are unknown. If $h$ is the rank of $M$ then
$$
                 n\le p2^h,\qquad 2^{m_0-h}\le p^2 .
$$

Make a polylogarithmic list of linear maps $T:\mathbb F_2^z\to E=\mathbb F_2^m$, $n\le N=2^m=\widetilde O(n)$. For one of them $T$ preserves the rank of $M$ and the labels $t_i=Tr_i$ are distinct. Here is an explicit construction.

* Put $m'=\lceil\log_2(np)\rceil$. For the first $m'$ bits use the [rank disperser](../../drafts/rank-dispersers-and-hadamard-signing-v2.tex), or the identity with padding if $z\le m'$. There is a map injective on $V=\operatorname{im} M$ of dimension $h\le m'$. For this map the nonzero differences $r_i+r_{i'}$ in its kernel number at most $p^2$, because within each coset $V+d_c+d_{c'}$ at most one vector is killed.
* Append one field element. Regard the $z$ bits of a word as the coefficients of a polynomial of degree less than $z$ and evaluate at every possible argument of a fixed binary field of order the least power of two greater than $p^2(z+1)$. Each choice gives one appended binary linear map. A good choice kills none of the indicated nonzero differences, by the polynomial root bound. The field has polylogarithmic size and can be built by [trial division](cosets.md#a-common-flat-makes-each-bucket-sparse).

Try all these maps, discarding collisions. Use $n=1$ directly. We analyze one good $T$. Let $D=TM$ and take a linear projection onto $\ker D$ with a complementary subspace. Split each class in the proof by the kernel component of $y_i$, into at most $p^2$ parts per class. For each resulting part $a$ there is one affine offset $h_a$ with
$$
                     y_i=U t_i+h_a
$$
where $U:E\to\mathbb F_2^{m_0}$ is a common rank-$h$ linear map. Indeed invert $D$ on its image into the complement, extend by zero on a complementary space, and absorb the class translation and the kernel part into $h_a$.

There are at most $q=p^3$ parts overall. Let $I_a$ be the set of $t_i$ in one part. Its indicator has norm at most $L$, since the kernel restriction is affine, and transferring injectively between affine subspaces preserves the norm on zero extension. For the latter fact sum the character coefficients first on the subspace. Each internal frequency has as many ambient extensions as the ratio of ambient to subspace size, exactly cancelling the normalization factor.

Extend the actual normalized column to $E$ by zero at unused labels. It is now
$$
           f_j(t)=\chi_{u_j}(t)\sum_a b_{aj}1_{I_a}(t),
              \qquad u_j=U^\top v_j,\quad b_{aj}\in\{-1,1\}.         \tag{3}
$$
In particular $\|f_j\|_{\mathcal A}\le B=qL$. There are at most $p^3$ columns at each $u_j$ by the multiplicity bound on $v_j$ and the size of $\ker U^\top$. None of the parts, offsets or $u_j$ has been computed.

## Finding one large coefficient

We include the decoding details because forming a Walsh transform of each unknown column would lose the cost bound. Use the [bias estimates on affine fibers](../kh-sprint-2026-12-19/h1/fibers.md) and isolate one frequency by a short linear map. Each $f=f_j$ has mean square $n/N$, hence some $|\widehat f(\xi)|\ge \theta=n/(NB)$. Given this norm bound, the following fixed polylogarithmic number of scalar evaluations and operations returns a frequency of magnitude at least $\theta/2$.

For a linear map $H:E\to\mathbb F_2^b$, bucket $w$ and shift $z$, compute
$$
  F_w(z)=2^{-b}\sum_{v\in\mathbb F_2^b}\chi_v(w) f(z+H^\top v)
         =\sum_{H\xi=w}\widehat f(\xi)\chi_\xi(z).
$$
The bucket energy $\sum_{H\xi=w}|\widehat f(\xi)|^2$ is the mean square of $F_w$. Its estimate by a multiset of bias at most $\theta^2/(16B^2)$ has error at most $\theta^2/16$, since $\|F_w^2\|_{\mathcal A}\le B^2$. Evaluation at $t$ costs a dictionary lookup for the physical row, then one read or a known zero.

Try the polynomial evaluation maps above on $m$ bits with field size the least power of two greater than $(m+1)(1+16B^2/\theta^2)$. For a fixed large coefficient $\xi_*$ of magnitude at least $\theta$, one map separates it from all other frequencies of magnitude at least $\theta^2/(16B)$. Indeed there are at most $16B^2/\theta^2$ such competitors by the norm bound. In its good bucket the remaining squared mass is at most $\theta^2/16$.

For each map and bucket, estimate the two child energies for each extra single frequency bit, by appending that bit to the map. Use the larger to predict the bit. For the good bucket all predictions are correct. Verify every resulting word by estimating its coefficient with a multiset of bias at most $\theta/(8B)$ applied to $f\chi_\xi$. Keep one estimate of absolute value at least $3\theta/4$. At the good word this succeeds, and every retained word has actual magnitude at least $\theta/2$. All seeds, shifts, maps, buckets and tests are enumerated with polylogarithmic cost, using the same explicit field and bias constructions as before.

## Why the errors cost only a rank

Use the chosen frequency $x_j$ as the new column label. For every $j$, (3) implies
$$
             e_j=x_j+u_j\in
             \mathcal D=\bigcup_a
                  \{e:|\widehat{1_{I_a}}(e)|\ge\theta/(2q)\}.
$$
This set has size at most $K=2q^2L/\theta$. Consequently each $x_j$ occurs at most $p^3 K$ times. Now
$$
      A'_{ij}\chi_{t_i}(x_j)=
                     \sum_a b_{aj}1_{I_a}(t_i)\chi_{e_j}(t_i).
$$
The right hand columns have Walsh norm at most $B$. They lie in the real span of at most $qK$ functions $1_{I_a}\chi_e$. Hence $(t_i,x_j)$ and the physical $A'$ meet [the real rank test](realrank.md#a-scalar-entry-theorem) with the explicit bound
$$
              P=\lceil \max(2,N/n,p^3K,qK,B)\rceil .
$$
This is the essential asymmetry. We never require a single common choice of the frequency offset across columns. There can be many different corrected row patterns.

## Deciding between trials

Some maps may fail to preserve the hidden rank. No certificate for that rank is needed. Discard a trial if some column supplies no verified word, if the multiplicity bound fails or if the real rank procedure exceeds a checked bound. In particular check the norm of each learned pivot column, stop at a request for more than $P$ independent pivots and perform all sign and Gram tests in the procedure. Under these guards every trial costs $\widetilde O(n)$, even if the sampling guarantee fails. Save its last prediction if it passes the sign and Gram tests and the probes find no discrepancy. At least one saved prediction equals $A'$.

To compare two saved predictions, run their public circuits on the vector with entries $2^{j}$ for $0\le j<n$. Equal row answers imply equal sign rows by uniqueness of binary expansion after adding the all-ones row and dividing by two. When two answers differ, read that row of $A'$ and evaluate the same sum to eliminate at least one prediction. All intermediate integers and fractions use $O(n\,\mathrm{polylog}(2n))$ bits, since the circuit uses Walsh butterflies, signs and coefficients of a common small denominator. The comparison requires no digit extraction and sends no packed input to the unknown table. There are only polylogarithmically many predictions. Undo the anchor signs.

If (1) is promised in an unspecified orientation, try both orientations, aborting panel construction if $z$ would exceed $m'+p+1$. Undo normalizations and transpose the reversed circuits before comparison. A linear circuit here can be transposed directly by reversing the listed branch operations.

## A column whose largest coefficient is ambiguous

Use five-bit labels at order 32 and
$$
           f_j(t)=(-1)^{t\cdot j+t_1t_2 j_3j_4}.
$$
Take anchor zero and separate the rows by the five unit columns. This is a genuine sign Hadamard. If the two rows differ in either of the first two bits, summing over the first two column bits gives zero. Otherwise the nonlinear terms cancel, and ordinary character orthogonality applies.

Write frequencies in the coordinates of this panel. Its injective linear image in the larger cube merely splits each coefficient across all its extensions, multiplying by $n/N$. Take $u_j$ restricting to $j$. When $j_3j_4=1$ the four coefficients at $j+\{0,e_1,e_2,e_1+e_2\}$ all have absolute value $1/2$ before extension. We could choose the restriction $j+e_1$ when $j_5=0$ and $j+e_2$ otherwise, and take $j$ when $j_3j_4=0$. All eight ambiguous choices are wrong relative to $u_j$. Nevertheless the corrected table has just three distinct columns, the constant one and the two functions $(-1)^{t_1t_2+t_b}$ for $b=1,2$. They are linearly independent, as can be seen at $t=0,e_1,e_2$. [More generally](realrank.md#small-rank-many-different-rows), an affordable correction can have every row different.

There is still a substantial promise here. Even one large arbitrary class can have a large indicator norm, as in the [bent example](indicator.md). The theorem charges a polynomial in the promised bounds, with large exponents. It is an asymptotic charged result on (1), and does not settle unrestricted HS.
