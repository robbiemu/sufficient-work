# One filter by accumulating squared motion

For [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md), charge the excess of each direction in proportion to its squared length. Keeping even small increments lets one use a single [spectral filter](spread.md). We give a sufficient condition for implementing the step with ordinary loose selectors and products. It requires no count of possible tables.

Use the [relative walk](converse.md#spending-the-products) on a raw sign Hadamard $A$ of order $d$, with $1\le m\le d$ normalized inputs or zeros. Larger banks and bounded widths can use a [scan](../kh-sprint-2026-12-19/h1/scan.md). At a fixed state take the [affine tests and normalized weights](inertia.md#a-sufficient-condition-in-charged-time)
$$
 a_r=c_r/C=U_i+\sigma A[p,:]\odot V_i,\quad \|a_r\|\le1,\quad
 w_r=W_r/\sum_s W_s,\qquad
 G=\sum_r w_r a_ra_r^\top,\quad Q=G-\operatorname{diag}G .
$$
Assume deterministic forward and transpose products on polynomially bounded integers cost $\widetilde O(d)$ each. Charge all setup and observations, either in exact-real time or in scalar probes with unrestricted computation.

## Paying for a list

Put $L_*=\lceil\ln(128d^2)\rceil$, $\epsilon=10^{-16}/L_*^2$, $\nu=\epsilon/(16L_*)$. Start each state with $q_j=0$. Among the $N$ live positions ($q_j<1$), keep those with estimated $G_{jj}\le5/(2N)$, calling this set $S$ and its size $k$. The [product estimates](inertia.md#computing-the-vector-and-spending-a-success) give error below $d^{-6}$, so $k\ge N/2$ by $\operatorname{tr}G\le1$ and $G_{jj}\le3/k$ on $S$.

**Request.** Find $v$ supported on $S$ with
$$
 \|v\|_\infty,\ \max_r|a_r^\top v|\le1,\qquad
 \|v\|^2\ge\beta k,\qquad v^\top Qv\le (2\nu/k)\|v\|^2 .                 \tag{1}
$$
Any known inverse-polylogarithmic $\beta\in(0,1]$ suffices. If a deterministic solver for every reached request costs $\widetilde O(md)$, sharp HS costs $\widetilde O(md)$ in the same model.

Indeed add $v_j^2$ to $q_j$ and repeat until no live position remains. The sum of $2-q_j$ over live positions drops by at least $\|v\|^2\ge\beta N/2$, hence by a fraction at least $\beta/4$. Every live summand exceeds one, giving $O(\beta^{-1}\ln(2d))$ requests. Order positions by exit, breaking ties arbitrarily. The $h$th from the end receives less than two units in total, all at times with $k\ge h/2$. Thus
$$
 \sum_t \|v_t\|^2/k_t\le4\sum_{h=1}^d 1/h,\qquad
 \sum_t v_t^\top Qv_t\le8\nu(1+\ln d)<\epsilon .
$$
Multiply every vector by the square root of the list length. Now every mean coordinate square is at least one and the mean weighted excess for $c_r$ is at most $C^2\epsilon$. All coordinates and projections on $a_r$ are bounded by the same square root. Apply the [averaged multiplier, proposal comparisons and survival argument](partial-energy.md#spending-one-response-in-the-walk) with $D$ equal to $C$ times a uniform upper bound on that square root.

## One operator

It suffices to apply a $k\times k$ real matrix $T$ satisfying
$$
 \operatorname{tr}T\ge\alpha k,\qquad
 T^\top Q_{SS}T\preceq(\nu/k)T^\top T+d^{-12}I                       \tag{2}
$$
with the row condition below. Use known polylogarithmic bounds $1/\alpha,B,K\ge1$. Require $Tz$ on ternary inputs to Euclidean error $d^{-8}$ in $\widetilde O(md)$.

For instance $L=kQ_{SS}$ has trace zero and eigenvalues in $[-3,k]$. At least a fraction $\nu/(6+\nu)$ are at most $\nu/2$. Take a scalar filter in $[0,1]$ at least $1-d^{-20}$ below or at $\nu/2$ and at most $d^{-20}$ above or at $\nu$. Applied to $L$ it satisfies (2) with $\alpha=\nu/8$, by bounding $(x-\nu)T(x)^2/k$ on the spectrum.

If $L\preceq K_0 I$ for known polylogarithmic $K_0\ge1$, products suffice to evaluate this filter. Use the [binomial recurrence](spread.md#explicit-filters-and-their-cost) in $r=(K_0-x)/(K_0+3)$ with threshold midway between the transformed endpoints and degree $\lceil 200(K_0+3)^2\ln(2d)/\nu^2\rceil$. The binomial tail bound gives the stated errors. The recurrence contracts the sum of squared slot norms, so intermediate norms are at most $d$ at large widths. The [same product formulas](inertia.md#computing-the-vector-and-spending-a-success) with grid denominator $d^{40}$ give Euclidean error below $d^{-20}$ per application of $L$ even after multiplying by $k$, absorbed over polylogarithmically many slots and rounds. The row condition is separate.

## Ordinary loose selection

Choose an available bank of $\widetilde O(m)$ vectors $f_i$ of norm at most one on $S$, charging its construction. Use the atoms
$$
                     e_j,\qquad f_i\odot A[p,S]\quad(i,p).
$$
Require each $T^\top b$, for $b=e_j$ or $a_{r,S}$, to be a combination of atoms with sum of absolute coefficients at most $K$. No representations need be found. Fix $T$ and the bank throughout this request. Assume a deterministic ordinary selector for $n$ inputs $f$ returns common signs with $|A[p,:]^\top(f\odot z)|\le B\|f\|$ in $\widetilde O(nd)$, using zero padding.

Put $\mu=\alpha/(32K(B+1))$. Use the residue partitions for the first $\lceil\mu^{-2}\log_2(2d)\rceil$ primes. Distinct positions collide in at most a $\mu^2$ fraction, by counting prime factors of their difference. The largest prime $p_*$ and generation cost are polylogarithmic as in the [partition construction](partition.md#a-count-free-source-of-partitions). For each group $J$ separately select signs $z_J$, zero elsewhere, on the restrictions of $f_i$ and of $f_i1_{\{|f_i|\le\mu\}}$. Thus $|b^\top Tz_J|\le KB$.

For fixed $j$ write $J(j)$ for its group. Averaging over the primes, every fixed atom $a$ satisfies
$$
 \operatorname{avg}\left|\sum_{\ell\in J(j)\setminus\{j\}}
                   a_\ell z_{J(j),\ell}\right|\le(2+\sqrt2 B)\mu .     \tag{3}
$$
For coordinate atoms use the collision bound. Entries of $f_i$ larger than $\mu$ in magnitude have total absolute mass at most $1/\mu$, hence cost at most $\mu$ off the diagonal. The small part on $J(j)$ has mean squared norm at most $2\mu^2$ including $j$. Apply its loose bound and Cauchy–Schwarz, then remove $j$ at cost at most $\mu$.

Apply (3) to the fixed representations of $T^\top e_j$. Even with adaptive choices of all group signs,
$$
 \operatorname{avg}\sum_J z_J^\top Tz_J
 \ge \operatorname{tr}T-kK(2+\sqrt2 B)\mu\ge\alpha k/2 .
$$
For some partition Cauchy–Schwarz gives $\sum_J\|Tz_J\|^2\ge\alpha^2 k/4$ since $\sum_J\|z_J\|^2=k$. Take the longest reported response over all groups and partitions and divide by $2KB$. This gives (1) with $\beta=\alpha^2/(64p_*K^2B^2)$. Indeed the largest exact squared norm is at least $\alpha^2 k/(4p_*)$. Reporting errors change norms by at most $d^{-8}$ and quadratics by $O(KB\sqrt k\,d^{-8})$ since $\|Q\|\le1$. These errors and $d^{-12}k$ from (2) are $o(\nu\beta)$. All calls together cost $\widetilde O(md)$.

## Changing the source coordinates

Allow $T$ to map $s\le D_0 k$ source positions in $[d]$ to $S$, $D_0\ge1$ polylogarithmic. Use source atoms in one chosen orientation of the table, with the deterministic loose selector in that orientation. Keep the quadratic and row conditions. In place of the trace bound suppose some contraction $R$ of the same shape satisfies $\operatorname{tr}(R^\top T)\ge\alpha k$ and every row of $R^\top T$ also has an atom representation of cost at most $K$. Only $T$ needs evaluation. Divide $\mu$ by $D_0$ before generating primes. Apply (3) to these $s$ rows to obtain a partition with $\sum_J\langle Rz_J,Tz_J\rangle\ge\alpha k/2$. Since $\sum_J\|Rz_J\|^2\le s$, the proof works with $\beta$ divided by $D_0$ at the new $p_*$.

For the isolated full flat tests $a_p=H^\top e_p$, $H=A/\sqrt d$, take any supplied probability weights $w_p$, charging for reading them. Use the loose selector and product in the transposed orientation. Here $Q=H^\top\operatorname{diag}(w-1/d)H$. Let $E$ project onto outputs with $w_p\le(1+\nu)/d$. Set $T=R=H^\top E$. Then $R^\top T=E$ has trace at least $d\nu/(1+\nu)$ and (2)'s quadratic bound holds exactly. The images $T^\top a_p=Ee_p$ and $T^\top e_j=EH e_j$ use just coordinates and the transpose bank $E\mathbf1/\sqrt d$. In fact one transpose loose call on this input gives a response with squared norm $\operatorname{tr}E$ before scaling. At $d=4$ with weights $(1/2,1/6,1/6,1/6)$ it uses the last three outputs and has squared norm three for every signing. Restricting the target coordinates or changing the affine tests can destroy this diagonalization.

## A boundary for the square projection

Take normalized Walsh $H$ and signs $q$ on its outputs. For weights uniform on $q=-1$ the projection $T=(I+C_0)/2$, $C_0=H^\top\operatorname{diag}(q)H$, satisfies $TQT=-T/d$. At $d=2^{2r}$ take $q(x,y)=(-1)^{x\cdot y}$. Summing over $y$ gives $Hq=q$, so each column of $C_0$ is a translate of $q/\sqrt d$, hence a signed Walsh modulation of it. With that extra input and the flat input the row condition holds at $K=1$, since $T$ fixes or kills each physical test. Yet $\sum_{j\ne\ell}|(T^\top T)_{j\ell}|=(d-1)\sqrt d/2$.

For other $q$ even an arbitrary polylogarithmic auxiliary bank fails for this projection. Some $q$ has $\|C_0\|_{\max}\le\rho=O(\sqrt{\ln d/d})$ and, for all $j\ne\ell$ and Walsh characters $\chi_a,\chi_b$,
$$
 |\langle C_0 e_j\odot\chi_a,C_0 e_\ell\odot\chi_b\rangle|\le\rho .
$$
Indeed choose independent fair $q$. Each entry is a signed average of $q_p$. The displayed inner product vanishes for $a=b$, and otherwise is a signed average of $q_p q_{p+a+b}$ in the Walsh domain. Disjoint pairs are independent, each repeated twice or canceling. The sign tail bound and a union bound suffice. Also $|\sum_p q_p|/d\le\rho$, so both eigenspaces have linear dimension.

For any unit or shorter $f$, suppose $n$ indices $j$ admit a modulation with $|\langle C_0 e_j,f\odot\chi_a\rangle|\ge1/(4K)$. Choose one per index. The Gram norm of the corresponding modulated columns is at most $1+(n-1)\rho$, whence $n/(16K^2)\le1+(n-1)\rho$. Thus $n=O(K^2)$. A polylogarithmic bank misses some $j$, even if chosen knowing $q$. All coordinate atoms also have correlation at most $\rho$ with $C_0e_j$. But $\langle C_0e_j,T e_j\rangle\ge(1-\rho)/2>1/4$, excluding the row condition. The change of source above handles this example. Can it supply cheap operators on the restricted affine requests of the walk? Unrestricted HS remains open.

**Contributions.** The OpenAI Codex investigation agent developed the cumulative motion, single-filter and atom arguments and the Walsh boundary. The main OpenAI Codex agent proposed the rectangular extension and its full flat application.
