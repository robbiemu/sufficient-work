# Using only loose linear responses to obtain a sharp mask

For the [transcript question](../../records/84d75d8b-94f4-457c-8443-2dd70bbeb688.md), a response to one weighted quadratic can suffice. The [filtered version](filtered.md) makes that quadratic concentrate. Here a larger filter and **the same starting signs under several predetermined modulations** let us dispense with the scalar quadratic requirement altogether, subject to count and access conditions. The new linear tests can be harder than ordinary loose signing. They involve one symmetric positive definite system.

Use the deterministic scalar-probe model, counting setup with unbounded computation. Suppose the remaining family of raw sign Hadamards has log size $\widetilde O(d)$ and that the normalized bank satisfies
$$
                   \max_{i,j}|u_{ij}|\le K/\sqrt d
$$
for known polylogarithmic $K\ge1$. The bank size $m$ can be arbitrary. There is also a [version for general banks](#local-count-version) with a different count hypothesis.

## The remaining primitive

For $n$ unit or shorter vectors $f_i$ supported in $S$ and public weights $w_{ip}\ge0$ summing to at most one, put
$$
 a_{ip}=f_i\odot A[p,:],\quad
 G=\sum w_{ip}a_{ip}a_{ip}^\top,\qquad P=(I+\tau G)^{-1}
$$
on $S$, with $0\le\tau\le |S|$. For a given list of $g=\mathrm{polylog}(2d)$ diagonal sign modulations $D_l$ on $S$, find common signs $s$ and responses
$$
 v_l=P D_l s,\qquad |v_{lj}|\le B,\qquad
             |a_{ip}^\top v_l|\le B\|f_i\|_2                          \tag{1}
$$
for all indices. Allow additive error $d^{-6}$ in Euclidean norm of each returned vector. The inequalities concern the exact responses. Take a known polylogarithmic $B\ge1$. This is a loose linear signing problem in $s$, including the cost of evaluating the responses. It is permissible to learn different information on different calls.

On a known table (1) holds with a common $B=10\ln(2d)$ for $n\le 2d$ and any fixed polylogarithmic list length at large widths. Each signed sum has coefficient norm at most one or $\|f_i\|$, respectively, by contraction. No such efficient deterministic acquisition is asserted. Use a uniform upper bound on $B$ for the list lengths needed below.

**Claim.** Given $\widetilde O(nd)$ probes for (1) and $\widetilde O(d)$ for forward bounded-integer products on this promise, the additional cost for [sharp HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) is $\widetilde O(md)$ probes. For a primitive available on unrestricted tables at all dyadic orders, $\tau=0$ alone supplies the product bound by [amplification](list.md). That implication need not hold on a promise. One can instead check responses to a relaxed tolerance by products in both orientations. A response within $d^{-6}$ has residual at most $(1+d)d^{-6}$, and the inverse norm is at most one. Checking to $d^{-4}$ in residual and in projections normalized by each nonzero input norm leaves $O(d^{-4})$ losses, negligible below. This need not decide exact equality in (1). The precision of its residual controls the Euclidean error. This does not give an efficient way to find such a solution.

## A uniform estimate even when the signs depend on the list

Let $q=|S|$. The possible $G$ for one fixed request have at most $\exp(E)$ values. Write $t=\operatorname{tr}G\le1$. Put $\tau=\xi q$ with $0<\xi\le1$ and take $0<\eta<1$. There exist
$$
         g=\left\lceil\frac{32(E+q+2)}{\eta^2\tau}\right\rceil
$$
modulations **common to the entire family** with the following property for every sign vector $s$ simultaneously. Bars denote the uniform average over $l$, and $v_l=P D_l s$:
$$
     \overline{v_l^\top G v_l}\le t+\eta,\qquad
     \overline{\|v_l-D_ls\|^2}\le 2\tau .                             \tag{2}
$$

Indeed $M=PGP$ and $M=(I-P)^2/\tau$ both have trace at most $t$ and operator norm at most $1/\tau$, by diagonalizing $G$ and using $y/(1+y)^2\le1$. In particular $\operatorname{tr}M^2\le1/\tau$. For each fixed $s$ independent fair diagonal modulations give independent fair signs. The [Gaussian moment calculation](filtered.md#failure-probability) gives log moment at most $ut+2u^2/\tau$ per sample, $u=\eta\tau/4$. The probability the empirical average exceeds $t+\eta$ is at most $\exp(-g\eta^2\tau/8)$. Sum over two matrices per candidate and $2^q$ signs. Some list works. It can be found by exhaustive search on the known promise. One can use a smaller tolerance in the search if margins for numerical comparisons are wanted. This step is where the probe model matters.

## One large request and one small repair

Use the [relative walk](converse.md#spending-the-products) with $m\le d$ (larger banks can pay for the scan). Write its affine tests as $a_{ip\sigma}=U_i+\sigma V_i\odot A[p,:]$, as in [the partial construction](partial-energy.md#spending-one-response-in-the-walk). They have norm at most one. Use
$$
 L_*=\lceil\ln(128d^2)\rceil,\qquad
 \epsilon=10^{-16}/L_*^2,\qquad \eta=\epsilon/100,\qquad
 \xi=(\eta/(100KB))^2 .
$$
Use $S=[d]$ and $f_i=V_i$ with the aggregate weights for each $(i,p)$ estimated within $\ell_1$ error $\eta/(100B^2)$ by the [paired score products](partial-energy.md#spending-one-response-in-the-walk). These are ordinary subprobability weights. Read one full row $r_0$ and add $r_0\odot U_i$ with zero weights. Apply (1) with a list satisfying (2), taking $E$ to be the log count of the remaining promise.

The matrix diagonal $b_j=G_{jj}$ satisfies $\max b_j\le K^2/d$. Consequently
$$
  \overline{\sum_j b_j(v_{lj}^2-1)}\ \ge -2\sqrt{2K^2\xi}
$$
by dropping the positive squared perturbation and applying Cauchy–Schwarz to the cross term against $D_l s$. Subtract this diagonal average from the first part of (2). Thus, writing
$\Delta(a,v)=(a^\top v)^2-\sum a_j^2 v_j^2$,
the mean weighted excess for the pure $V$ tests is at most $2\eta$. The weight error costs at most $2B^2\eta/(100B^2)$. Since $\|U_i\|\le \lambda K/\sqrt d$ and $|U_i^\top v_l|\le B\|U_i\|$, restoring $U_i$ costs $o(\eta)$ both in squares and in diagonal terms. The $d^{-6}$ implementation error changes each expression by $o(\eta)$. We may use the computed vectors, with average excess under the actual weights at most $4\eta$.

Let $J$ consist of coordinates where the computed average square is below $1/4$. Each such coordinate has mean squared distance from its starting signs above $1/4$ by the triangle inequality for root mean square. Hence $|J|\le 12\xi d$ for large $d$. Request (1) with $\tau=0$ on $J$ for the same inputs restricted to $J$ and one identity modulation. Use the exact signs $z$ obtained there, padded by zeros. For every affine test
$$
 |a_{ip\sigma}^\top z|\le 2 B K\sqrt{12\xi},\qquad
 \Delta(a_{ip\sigma},z)\le 48 B^2 K^2\xi\le\eta .
$$
An empty set uses $z=0$.

Give the first list and the repair vector probability one half each, using the uniform average in the first list. Scale directions by three. Each coordinate has average square at least one and the total mean weighted excess is at most $23\eta\le\epsilon$. Coordinates and projections are all bounded by $10B$ at large widths. The [multiplier and survival step](partial-energy.md#spending-one-response-in-the-walk) now applies with $D=20BC$. All list sizes and the number of iterations are polylogarithmic. The proof uses only the count, the two access primitives and unrestricted computation. In particular an exact solution to an arbitrary dense linear system is not free when its coefficients depend on unread signs.

## Local count version

For **arbitrary** inputs it suffices to assume a count bound on the matrices in (2) on the **requested sets** at each step. Assume $\log|\{G\}|\le q\,\mathrm{polylog}(2d)$ uniformly for these requests, counting all distinct $G$ across remaining completions at the time of choosing modulations. It is enough to count different pairs of quadratic forms $PGP,(I-P)^2/\tau$. There is no requirement that two tables realizing the same pair have the same list of rows. One can also cover the pairs in operator norm to radius $\eta/(10q)$ and run the estimate with half the tolerance, since evaluations on sign vectors change by at most $\eta/10$.

For an explicit procedure put $R=\lceil10\ln(2d)\rceil$, $\eta=\epsilon/(1000R)$, $\zeta=\eta/(100 B^2)$, $\xi=(\eta/100)^2$. Use the light and heavy split of [partial assignments](partial-energy.md#spending-one-response-in-the-walk), and approximate current weights within $\zeta$ in $\ell_1$. Begin with all light coordinates unserved. At each stage restrict the $V_i$ to the unserved set. Keep all coordinates there for which
$$
        \sum_{ip}w_{ip} V_{ij}^2\le 2/|\text{unserved set}|.
$$
At least half qualify by the trace bound. They form $S$ for that request.

Use (1) and (2) as above with $\tau=\xi q$ on $S$, for the restricted vectors including the zero-weight ones. The diagonal is bounded by $2/q$. Its cross term is bounded by $4\sqrt\xi$. The omitted affine offsets have norm at most $\zeta$ and projections at most $B\zeta$ by the first read row. As above the mean actual excess per list is at most $4\eta$, including numerical errors. Serve all coordinates in $S$ with average square at least $1/4$. For sufficiently large $d$, the error after computing the vectors is $o(\xi q)$ in their mean squared distance from the starting signs. Thus at most $12\xi q$ in $S$ fail. At least one quarter of all unserved positions are served each time. Pad to $R$ lists with zero vectors. Give each list weight $1/R$ and rescale directions by $2\sqrt R$. Each light coordinate now has average square at least one. The weighted excess is at most $16R\eta\le\epsilon$. Finish with the [same heavy directions and multiplier](partial-energy.md#spending-one-response-in-the-walk), using a polylogarithmic upper bound on the rescaled coordinates, projections and $C$ times both, as there.

**Example and limit.** On the full flat request with one normalized all-ones input, $P=H^\top\operatorname{diag}((1+\tau w_p)^{-1})H$ for $H=A/\sqrt d$. A single response can then be evaluated by one transform each way to polynomial precision. Constant $w$ gives a scalar multiple of the identity. Nonconstant weights introduce an additional set of tests on the *input* coordinates of that response. Even a solver for every loose signing problem of the original supplied transform has no immediate guarantee on these new tests. With general input amplitudes even the formula for evaluating $P$ disappears. The two outstanding tasks are to generate the modulations and responses efficiently, and to justify sufficient count or covering bounds on the relevant transcripts.
