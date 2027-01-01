# Balancing a flat contraction from its circuit

The Fourier phase choice in the [circulant construction](phase.md) needs a constant discrepancy bound. The usual independent-sign estimate loses a factor of order $\sqrt{\log d}$. The rate in the paper does not absorb that loss. Here is a deterministic construction in the project's [exact-real model](../../drafts/shared-signs-from-a-table-or-circuit-v3.tex). It uses the near-boundary walk idea of [Lovett and Meka](https://arxiv.org/abs/1203.5747), a polynomial in a restricted Gram matrix in place of exact projection, and the project's common-direction algorithm. The constants and register sizes make this a complexity result.

## Statement

Let $1\le p\le d$ be an integer bounded by a fixed polynomial in $\log(4d)$. Give a real linear circuit of size $S$ for an $M\times d$ matrix $A$, with $M\le pd$. Zero rows and columns may be added. Assume

* $|A_{ij}|\le1/\sqrt d$ and $\|A\|_{2\to2}\le\sqrt p$.
* A known common positive integer denominator for the entries has $\operatorname{polylog}(4d)$ bits. The entries of the realized map are rational. Internal gates may use exact real constants.

A deterministic algorithm returns signs $\xi$ with
$$
 \|A\xi\|_\infty=O(\sqrt{\log(2p)})
$$
in $\widetilde O(S+d)$ operations. Charge separately for producing the circuit and denominator. For a single square contraction and a near-linear circuit this gives constant discrepancy in near-linear arithmetic time. Testing the norm or recovering a circuit from entries is a separate problem.

## The direction operation

We use the common-direction lemma and Sections 3–5 of the [third draft](../../drafts/shared-signs-from-a-table-or-circuit-v3.tex), with two changes justified here. For a matrix $G$ with at most $4pd$ rows, at most $d$ columns, row norms at most one and the same denominator and circuit format, and **arbitrary signed** real weights $w_i$, obtain $\rho\in\{\pm1\}^{\#\text{columns}}$ such that
$$
 |(G\rho)_i|\le D,\qquad
 \sum_i w_i(G\rho)_i^2\le\sum_i w_i\|G_{i,:}\|_2^2. \tag{1}
$$
Take $L_0=\lceil\ln(64\cdot4pd)\rceil$ and $D=16\cdot10^4 L_0^5$, padding rows and columns with zeros as needed. At each merge the two opposite proposals have weighted energies averaging to the previous weighted energy, even for negative weights. Both already respect the unweighted cap and excess bounds. Choose the smaller. No other part of the merge uses the weights.

The block queries needed by that proof are available here. Multiply $G$ by its denominator $R$. For each monomial degree $k=\operatorname{polylog}(4d)$ and disjoint blocks with fixed column signs $s_j$ we need all the integers
$$
 z_i=\sum_B\left(\sum_{j\in B}s_j R G_{ij}\right)^k.
$$
For positive $k$ omit empty blocks and bound $|z_i|\le\Lambda=d(dR)^k$. The constant term only uses the block count. As in the draft, choose coprime prime powers greater than $2\Lambda$ and CRT elements $E_i$ selecting their respective residues. Apply the transposed circuit once to $E$ and multiply by $R$. Its outputs $u_j$ are exact integers. Form $\sum_B(\sum_{j\in B}s_j u_j)^k$ and decode by the draft's product tree. The residue for row $i$ gives $z_i$ with centered recovery. Divide by $R^k$.

To see the cost with the larger denominator, sieve for $4pd$ primes as in the draft with its bit bound enlarged to cover $R,d,4pd$. Individual moduli have polylogarithmic bit length and their product $Q$ has $\widetilde O(d)$ bits. Before root reduction the integer has magnitude at most $\Lambda(4pd Q)^k$. Doubling and comparison division at the root and on each tree level cost $\widetilde O(d)$ over that level. Thus (1) costs $\widetilde O(S_G+d)$ including the polylogarithmic number of queries, where $S_G$ counts gates and wire incidences. There is no unit-cost digit extraction. This reduction would have a different cost with word-size registers.

## Halve the live set

Set $L=\lceil\log_2(4pd)\rceil$, $\gamma=1/(128 D L^3)$, and start at $z=0$. Call a coordinate live while $|z_j|<1-1/L$. Keep other coordinates fixed for this part. At the start of a phase let $n$ be the live count. Run a phase only if $n>d/L$. Set
$$
 v=n/d,\qquad r=\lceil\log_2(2pd/n)\rceil,\qquad b=512\sqrt{rv},
 \qquad T=32/\gamma^2 .
$$
The goal within $T$ steps is to leave at most $n/2$ live. Measure each row's displacement from its phase start in two successive parts $y_i$ and $u_i$, initially zero. Add increments to $y_i$ until $|y_i|\ge b$, including the crossing step. Keep that row marked for the rest of the phase, accumulating all later increments in $u_i$. Both counters are reset at the next phase.

Write $F$ for the current live columns and $J$ for marked rows before a step. Use
$$
 B=A_{J,F},\qquad P=(I-B^\top B/p)^{p L^2}.
$$
The contraction $P$ is identity on $\ker B$, so $\|P\|_F^2\ge |F|-|J|$, where the norm here is Frobenius. Also
$$
 \|BP\|_{2\to2}^2\le\max_{0\le t\le1} p t(1-t)^{2pL^2}\le L^{-2}.
$$
The maximum bound follows by differentiation. Thus every row of $A_{:,F}P$ has squared norm at most $v$, and marked rows have squared norm at most $L^{-2}$. The step on $F$ will be $\pm\gamma P\rho$.

For each row maintain four weights. Use each sign $\sigma=\pm1$ and each pair $(a,q)=(y_i,v),(u_i,L^{-2})$. At time $t$ the weight is
$$
 W=(pd)^{-1}\exp(\sigma\theta a-2t\gamma^2\theta^2 q),\qquad
 \theta=b/(128q).
$$
The potential is their sum plus $(n-\|z_{\rm phase}\|_2^2)/n$, using just the $n$ coordinates that were live at phase start. Initially it is at most five.

For each weight let $g$ be the row of $A_{:,F}P$ if its counter is receiving increments, otherwise zero. Apply (1) to these rows (combining the two signs, omitting the inactive copies) with weights summed from $W\theta^2$, and to rows of $P$ with weights $-1/n$. This takes at most $pd+d$ rows. Choose the orientation minimizing the new potential. Both orientations stay in the cube because $\gamma D\le1/L$. For either counter $\theta\le4L^3$, hence $|\gamma\theta g\rho|\le1$ and $2\gamma^2\theta^2 q\le1$. The average increase of each weight is at most
$$
 \gamma^2 W\theta^2((g\rho)^2-q)
$$
by $\cosh x\le1+x^2$ for $|x|\le1$ and $e^{-x}\le1-x/2$ for $0\le x\le1$. The energy term changes on average by $-\gamma^2\|P\rho\|_2^2/n$. Adding and applying (1), the new potential is at most the old one minus
$$
 \gamma^2\|P\|_F^2/n\ \ge\ \gamma^2(|F|-|J|)/n. \tag{2}
$$

To close the induction, whenever the potential is at most five and $t\le T$, a counter with $|a|\ge b$ contributes at least
$$
 (pd)^{-1}\exp\big(b^2/(256q)\big).
$$
For $y$ this implies $|J|\le5pd\,e^{-1024r}<n/8$. For $u$ the exponent is $1024rvL^2>1024L$, so no such counter can reach $b$. These facts hold initially. While $|F|>n/2$, (2) drops the potential by at least $3\gamma^2/8$, preserving the induction. The initial budget cannot last $T$ steps. The crossing increment has magnitude at most $\gamma D\le b$, so each row moves by at most $3b$ over the phase.

There is at most one phase start in each interval $d2^{-j-1}<n\le d2^{-j}$. Summing the bounds costs
$$
 O\left(\sum_{j\ge0}2^{-j/2}\sqrt{j+1+\log(2p)}\right)=O(\sqrt{\log(2p)}).
$$
Restriction, transposition and $pL^2$ successive applications implement each direction circuit in $\widetilde O(S+d)$ operations. If $R_A$ is the original denominator, $R_A(p R_A^2)^{pL^2}$ works for all direction circuits in these phases. Its bit length is polylogarithmic by the hypothesis on $p$. The entries of $z$ throughout share this denominator times $1/\gamma$.

## Finish without a large boundary error

The point $z^0$ left by the phases satisfies $U(z^0)\le3d/L$, where $U(z)=\sum_j(1-z_j^2)$. Only $d/L$ coordinates can still be live, and each other term is at most $2/L$. Rounding every coordinate to its nearest endpoint here could still cost order $\sqrt d/L$.

It suffices to work with $d\ge128L^2$, since $p\le d$ makes the exceptional sizes absolutely bounded and all plus signs suffice there with a larger absolute constant. Set $\mu=8L^2/d$. Use the potential
$$
 \sum_{i,\sigma} W_{i,\sigma}+
 \frac{(1-\gamma^2/2)^{-t}}{d}\sum_j\sqrt{1-z_j^2},
 \quad
 W_{i,\sigma}=\frac{\exp(\sigma L A_{i,:}(z-z^0)+\mu(U(z)-U(z^0)))}{2pd}.
$$
Restart $t$ at zero. The initial value is at most two. At each step take $c_j=\min(1,(1-|z_j|)/\gamma)$ and propose both moves $z_j\gets z_j\pm\gamma c_j\rho_j$, with a common orientation. For a weight put
$$
 g_j=(\sigma L A_{ij}-2\mu z_j)c_j,\qquad
 q=\mu\sum_j c_j^2.
$$
We have $\|g\|_2^2\le q$ by $2L^2/d+8\mu^2\le\mu$. Use (1) on the rows $g/(4L)$ with weights $W_{i,\sigma}$. They have norm at most one since $q\le8L^2$. Their circuit uses one application of $A$ and a shared scalar product. All denominators still have polylogarithmic bit length. Indeed each coordinate either moves by $\pm\gamma$ or uses distance to the boundary, which only adds or subtracts $1-|z_j|$. The denominator of $z$ stays fixed. Multiplication by $1/\gamma$ in $c$ uses an integer.

The average multiplier of $W$ is $e^{-\gamma^2 q}\cosh(\gamma g\rho)$. Since $|\gamma g\rho|\le4\gamma LD\le1$ and $e^{-x}(1+y)\le1+e^{-x}(y-x)$ for $x\ge0$, the average sum of weights cannot increase by (1). The factor $e^{-\gamma^2 q}$ is common. For a full step of size $\gamma$, concavity bounds the mean new square root by $\sqrt{1-z_j^2-\gamma^2}$, at most $1-\gamma^2/2$ times its old value. For a boundary step at $|z_j|<1$ the exact ratio is $\sqrt{|z_j|/(1+|z_j|)}\le1/\sqrt2$. Endpoints stay fixed. Again take the better orientation.

After $32L/\gamma^2$ steps the sum of square roots is at most $2d e^{-16L}<1$. Now rounding to nearest signs moves each row by at most one, since $1-|z_j|\le\sqrt{1-z_j^2}$. Just before rounding every weight is at most two, so
$$
 \|A(z-z^0)\|_\infty\le(\ln(4pd)+\mu U(z^0))/L\le25.
$$
Together with the phase bounds this proves the statement. There are polylogarithmically many phases, steps and direction calls, each costing at most $\widetilde O(S+d)$ including scans and integer decoding. Signs, zero padding and ties can use the draft's fixed ordering.

## Consequence for a supplied Hadamard circuit

Let $H=S_0/\sqrt d$ be sign Hadamard and let $p$ be a polylogarithmic number of input vectors with $p\le d$. For each nonzero $x_i$ round $x_i/\|x_i\|_\infty$ toward zero on the grid $1/d$, obtaining $u_i$. Take zeros on zero inputs. Stack the $p$ maps $S_0\operatorname{diag}(u_i)/\lceil\sqrt d\rceil$. Each has norm at most one, the stack at most $\sqrt p$, and their cost is $p$ uses of the supplied circuit plus $O(pd)$ wiring. Restoring scale and the input grid error gives a common mask with
$$
 \|H\operatorname{diag}(\xi)x_i\|_\infty
 \le O(\sqrt{\log(2p)})\,\|x_i\|_\infty .
$$
The grid error costs at most $\|x_i\|_\infty/\sqrt d$ per output. For bounded $p$ and flat inputs this removes the growing logarithmic loss. For a coordinate vector the bound can be much weaker than the [required peak](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). A raw table still costs $d^2$ to turn into the obvious circuit. Neither observation settles HS.
