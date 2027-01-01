# Public linear tests suffice, with one average in the input coordinates

Here is a sufficient problem for [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) on arbitrary supplied sign Hadamards. It needs no count, initial circuit, spectral promise, private normalization or comparison of quadratic scores. For fixed table entries **all the inequalities on the requested variables are linear**, including the accuracy tests. The variables include one common sign word. There is no claim that the resulting discrete feasibility problem is easy.

The [linear response method](linear-response.md) used many sign changes to control a quadratic for **all** starting words. The [spectral alternative](spread.md) required a lower bound on surviving mass. We only need a sign word whose responses look sufficiently like the original word after averaging back in input coordinates. The [prime partitions](motion.md#ordinary-loose-selection) give fixed sign changes independent of every matrix and bank. For every fixed supplied table, all but a superpolynomially small fraction of the sign words admit good responses. Finding one deterministically with charged access is the open step.

## The request

Use a raw sign Hadamard $A$ of large dyadic order $d$, $1\le n\le2d$ known real vectors $f_i$ of norm at most one on $k$ selected columns, $1\le k\le d$, and public subprobability weights $w_{ip}$ on the $nd$ outputs. Define
$$
 a_{ip}=A[p,:]\odot f_i,\quad G=\sum w_{ip}a_{ip}a_{ip}^\top,\quad
 D=\operatorname{diag}G,\quad D_{jj}\le 2/k ,
$$
with the rows restricted to the selected columns. The last inequality is a promise. $D$ is public since signs square to one. Set
$$
 \begin{aligned}
 L&=\lceil\ln(128d^2)\rceil,\quad R_0=4L,\quad
 \epsilon=10^{-16}/L^2,\quad \eta=\epsilon/(10^4R_0),\\
 B&=100 L^2,\qquad \Gamma=(100 B/\eta)^2,\qquad
 w'_{ip}=\min(w_{ip},\Gamma/k),\\
 G'&=\sum w'_{ip} a_{ip}a_{ip}^\top,\qquad
 M=I+(k/8)(G'-D).
 \end{aligned}
$$
One may also omit capping entirely, taking $G'=G$ and no heavy outputs. When capping, call the outputs with $w_{ip}>\Gamma/k$ heavy. The subtraction still uses the **original** diagonal.

Take a fixed public list of $g=\mathrm{polylog}(2d)$ diagonal sign matrices $E_l$ with the identity among them and
$$
      \left|\operatorname{avg}_l (E_l)_{jj}(E_l)_{hh}\right|
                 \le \mu=\eta/(100B)\qquad(j\ne h).                 \tag{1}
$$
For example take the first $\lceil\log_2(2d)/\mu\rceil$ primes. For each prime $p$, use all rows of the same raw Walsh matrix with order the next power of two at least the largest prime. Index its columns from zero. For a Walsh row use as diagonal sign $j$ its entry in column $j\bmod p$. The correlation is the fraction of primes dividing the difference, proving (1). Generation is near-linear by the [prime bound](partition.md#a-count-free-source-of-partitions).

Return $z\in\{\pm1\}^k$ and real responses $v_l$ on these columns. With $\bar v=\operatorname{avg}_l E_l v_l$, require
$$
\begin{aligned}
 & |a_{ip}^\top z|\le B,\qquad
   \|v_l\|_\infty\le B,\qquad |a_{ip}^\top v_l|\le B,\\
 & |a_{ip}^\top v_l|\le\eta\quad\text{on heavy outputs},\qquad
     \|M v_l-E_l z\|_1\le k\eta/B,\\
 & \boxed{\ \|2z-\bar v\|_\infty\le1+\eta\ } .                       \tag{2}
\end{aligned}
$$
The first bound is needed only for the zero-weight case in the probe implication. Absolute values and sums of absolute values stand for linear inequalities, with auxiliary upper bounds if desired. There are $\widetilde O(nd)$ inequalities in that representation. Their coefficients need not be disclosed or constructed. In particular one can evaluate $G'v_l$ by the two orientations of $A$ and public diagonal multiplications. A polylogarithmic list with one successful tuple on the actual table is allowed.

**Claim.** Deterministic $\widetilde O(nd)$ scalar probes including setup for (2) imply sharp HS in deterministic $\widetilde O(md)$ probes for all real banks. For the corresponding charged exact-real result assume the same cost for (2) and also charged $\widetilde O(d)$ forward bounded-integer products. In the case of a small squared coordinate envelope per column specified [below](#when-only-the-signs-are-needed), one can ask for just the signs meeting (2) with the exact responses.

## Why the average suffices

Fix one successful tuple. Write $b_j=z_j\bar v_j$. The last inequality gives $b_j\ge1-\eta$. Cauchy–Schwarz gives $\operatorname{avg}_l v_{lj}^2\ge b_j^2\ge(1-\eta)^2$. Thus every coordinate has enough mean squared motion. Moreover
$$
 \begin{aligned}
  (k/8)\operatorname{avg}_l v_l^\top(G'-D)v_l
    &=\operatorname{avg}_l
      \left(\langle v_l,E_l z\rangle-\|v_l\|^2+
                        \langle v_l,Mv_l-E_lz\rangle\right)\\
    &\le\sum_j (b_j-b_j^2)+k\eta \le2k\eta .
 \end{aligned}
$$
Indeed $b-b^2\le\eta$ for $b\ge1-\eta$. Restoring the omitted heavy weights costs at most $\eta^2$ in the average unscaled energy. Consequently
$$
         \operatorname{avg}_l v_l^\top(G-D)v_l\le17\eta .            \tag{3}
$$
This is the excess needed in the walk. Neither membership in a small spectral subspace nor an estimate of the trace of an inverse is required.

## Why almost every word admits responses

For each fixed table take $P=M^{-1}$. Since $M\succeq(3/4)I$ we have $0\prec P\preceq(4/3)I$. Also $M_{jj}\le1$ by the choice of the diagonal. Cauchy–Schwarz for $M^{1/2}e_j,M^{-1/2}e_j$ gives
$$
                         1\le P_{jj}\le4/3 .                           \tag{4}
$$
Use $v_l=P E_l z$ with $z$ fair independent signs. All coordinate and test projections have coefficient norms at most $4/3$. For a heavy output, $M\succeq(\Gamma/8)a_{ip}a_{ip}^\top$ by the diagonal bound and the retained weight. Thus $\|P a_{ip}\|\le\sqrt{32/(3\Gamma)}$.

In the average the diagonal survives exactly. The coefficient norm of $\bar v_j-P_{jj}z_j$ as a linear form in $z$ is at most $4\mu/3$, since (1) multiplies each off-diagonal entry in row $j$ of $P$. Hence except with probability $\exp(-\Omega(B^2))$, simultaneously
$$
         \|2z-\bar v\|_\infty\le
               \max_j|2-P_{jj}|+\eta/4\le1+\eta/4 ,
$$
and all the other peak inequalities hold with their right sides halved. This follows by the fair-sign tail $2\exp(-t^2/(2\|a\|^2))$ for any nonzero coefficient vector $a$ at threshold $t$, and a union bound over $\widetilde O(nd)$ forms. There is **one** word, reused for every sign change. There is no union bound over tables.

Even a grid with polylogarithmically many possible values per response coordinate suffices for existence. For each exact response independently round to mesh $h=1/\lceil B L^3/\eta^2\rceil$ using the [small-alphabet lemma](response-solver.md#a-small-alphabet-on-arbitrary-supports) on its scaled fractional parts with $G'$ in place of $G$. The rounding error $e$ satisfies
$$
 \|e\|_\infty\le h,\qquad \|G'e\|_2=O(h L/\sqrt k),\qquad
                 |a_{ip}^\top e|=O(h L^{3/2}) .
$$
That lemma uses only $\operatorname{tr}G'\le1$, $G'_{jj}\le2/k$ and the given unit or shorter tests. Thus $\|Me\|_1\le\sqrt k\|Me\|_2=O(h L k)$, below $k\eta/B$ at large $d$. The change to the last inequality is at most $h$, and the change in the other projections is $o(\eta)$. No efficient rounding of a hidden response is assumed.

## Transfer to every real bank

In probes take $w=0$, full column set and one unit half-indicator. The first inequality of (2) at every dyadic width gives the [loose list condition](list.md). Thus bounded integer products have near-linear probe trees, in either orientation. In charged time use the separate product hypothesis.

Use the [relative walk with separated heavy columns](partial-energy.md#spending-one-response-in-the-walk), including its $C,\lambda$ and normalized affine tests
$$
            U_i+\sigma A[p,:]\odot V_i,\qquad
 U_{ij}=-t_{ij}s^{\rm walk}_j V_{ij},\qquad
         |U_{ij}|+|V_{ij}|\le |u_{ij}| .
$$
Use the scan for $m>d$ and bounded widths. Take $\zeta=\eta/(100B^2)$, read a row $r_0$ and every column with some $|u_{ij}|>\zeta/\lambda$. There are at most $m\lambda^2/\zeta^2$ such columns. On the remaining light coordinates $|U_{ij}|\le\zeta|V_{ij}|$. Use inputs
$$
                    V_i,\qquad r_0\odot U_i/\zeta
$$
on this set. Take the current normalized output probabilities summed over the two orientations and estimated to total absolute error at most $\zeta$ by the cited paired scores with forward products. Use the estimates on the first inputs and zero weights on the second.

Partition the light coordinates by the public diagonal $D_{jj}$ of this request. Use one group for values at most $1/d$, and dyadic groups $(2^h/d,2^{h+1}/d]$ for the rest. There are at most $R_0$ groups. On a group of size $k$ every diagonal is at most $2/k$ by $\operatorname{tr}D\le1$. Request (2) on each nonempty group separately with the same output weights.

A good tuple certifies (3). Even for a supplied list it suffices to find responses with coordinate and test peaks at most $2B$, mean square at each coordinate at least $1/2$ and excess at most $24\eta$ under the estimated weights. Check just these consequences. Discard candidates exceeding $2B$ at any response coordinate before using products. At each remaining candidate compute the projections by forward products, rounding $f_i\odot v_l$ toward zero at denominator $d^{20}$. The maximum error per projection is at most $d^{-19}$. The error in each square is at most $O(B\sqrt d\,d^{-19})$ by the coordinate bound. For measured projections and excess accept at $3B/2$ and $20\eta$, with the coordinate mean squares checked directly. This accepts a passing candidate and secures the relaxed bounds for all tables giving the same observations.

On each group the second inputs at the read row control $|U_i^\top v_l|$ by $2B\zeta$. Replacing the estimated weights costs at most $8B^2\zeta$ in mean excess. Adding the offsets costs at most $24B^2\zeta$, since both the absolute pure projection and its diagonal root mean square are at most $2B$, and both changes are at most $2B\zeta$. Use the triangle inequality for both norms and the difference of squares. Thus mean excess on each group is at most $25\eta$ for the actual affine tests.

Pad the group lists by zeros to $R_0$ groups, extend each direction by zero off its group and scale all by $2\sqrt{R_0}$. Averaging uniformly over groups and indices gives mean coordinate squares at least one on the light set and mean weighted excess at most $100R_0\eta\le\epsilon$. All coordinates and projections are bounded by $8B\sqrt{R_0}$. This is the light list needed by the [step and survival calculation](partial-energy.md#spending-one-response-in-the-walk).

Use its separate list for the explicitly known columns, its averaging and rounding proof, and a uniform polylogarithmic step parameter covering the new bounds above. In particular, (4) of that proof only needs the mean excess, coordinate mean squares and a known polylogarithmic peak. The estimated weights, all list checks and the actual proposal comparisons require only $\widetilde O(m)$ forward products in total. All remaining costs, including forming the public diagonal from per-input sums of probabilities, are $\widetilde O(md)$ in the charged implementation given the two premises.

## When only the signs are needed

Suppose
$$
                     d\max_j\sum_i u_{ij}^2\le K
$$
for a known polylogarithmic $K$. This includes one flat input. The requests have $d\max_j\sum_i f_{ij}^2\le2K$ even on the smallest groups, since $|U_{ij}|/\zeta\le|V_{ij}|$ on the light set. For the capped version of (2), ask just for $z$ meeting the bounds with the exact $v_l=P E_l z$. In probes the zero-weight half-indicator is still within a constant envelope. In charged time now assume cheap products **both ways**.

Indeed $k G'\preceq \Gamma\sum_{ip}a_{ip}a_{ip}^\top\preceq2\Gamma K I$ by column orthogonality. So $M$ has eigenvalues in $[3/4,1+\Gamma K]$. Starting at zero, iterate
$$
         v\gets v+(E_l z-Mv)/(1+\Gamma K).
$$
This takes $\widetilde O(1)$ steps to Euclidean error $d^{-10}$ by contraction. For each $G'$ application multiply through $A$ on the inputwise products, weight the outputs, apply $A^\top$ and sum after multiplying by the inputs again. As in [the capped filter](spread.md#explicit-filters-and-their-cost), denominator $d^{30}$ in each raw product gives Euclidean error below $d^{-23}$ per $G'$ application at polynomially bounded intermediate sizes here.

For example the rounded forward outputs err by at most $d^{-29}$ each, so after weighting, transpose multiplication and the sum over at most $2d$ inputs the coordinate error is $O(d^{-27})$ even including the second rounding. The exact iterates have norm at most $2\sqrt k$, and the errors, even after the factor $k$ and all iterations, preserve this bound with an extra one. Integer arguments are polynomially bounded. The final $d^{-10}$ response error leaves slack at the relaxed checks following (3). Thus evaluating a proposed word costs $\widetilde O(nd)$ here. Obtaining that word is still open.

## Two coordinates and one reason for averaging

Use the order-two Walsh table, $f=(1,1)/\sqrt2$ and all probability on the constant row. Then $M$ has diagonal one and off-diagonal $1/8$. Take $z=(1,1)$. With the identity change alone the response is $(8/9,8/9)$, of positive excess $64/81$ despite small peak. With the additional change $\operatorname{diag}(1,-1)$ the other response is $(8/7,-8/7)$ and its excess is $-64/49$. Undo the changes before averaging. Both coordinates of $\bar v$ become $64/63$. Now the boxed inequality holds even at zero tolerance and the mean excess is negative.

The example illustrates the algebra. The general theorem pays for all public sign changes and all observations to find the signs and responses. The high success probability is for each fixed table. A single word passing simultaneously on an entire transcript can be much harder to find, even if each table separately admits many.
