# Short lists of measurements on moving affine slices

Consider the [refinement calls](lift.md#a-changing-witness-at-a-shrinking-radius) with $\lfloor N^{3/4}\rfloor$ arbitrary errors **per call**. We study public layouts of actual sign Hadamard half-blocks. Throughout, every private order $d$ or $D$ is a power of two, as required for the compiler. Shortening the list of centers at each coordinate makes some of these calls inexpensive, even for the scored motion of [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

* With a lower bound on almost all coordinate leverages of the space of allowed changes, the solver can set every active measurement. It needs neither the leverages nor a single entry of the private table. We also give a version using leverages on just the input to a linear map.
* For weighted affine tests on an arbitrary supplied sign Hadamard we construct such instances, including the score, in deterministic $\widetilde O(md)$ charged work from raw entries. This uses a coarse diagonal estimate, a rank argument and linear equations for a spectral filter. The signed subtotal and feasibility of the **current** slice are promises. The algorithm acquires the short lists of flags. It does not find the subtotal or a numerical move.
* With the **full grid** there is a family with every tangent leverage $1/4$ on which the moving calls are equivalent in charged time to arbitrary exact row sums. Even the scored construction can force exact row sums. The requirement that a single vector justify a whole grid is essential.

## Public layout and charge

Use a logical subspace $\mathcal K\subseteq\mathbb R^n$ on dyadic $n$, supplied by the equations below. Give $z\in\{0,\pm1\}^n$, $h_0>0$, $b\in\mathbb R^n$, $r>0$. The scalars including entries of $b$ are dyadic with $O(\log n)$ bits. In particular $1/r,1/h_0$ are polynomially bounded. We use the following parameters from the [lift](lift.md#interface-to-the-prior-proof), with $1\le s\le n$ and $n/s$ polylogarithmic.
$$
\begin{gathered}
 \ell=\lceil\ln(4n)\rceil,\qquad s_0=s/(2\ln(4n)),\qquad W_*=(300\ell)^c,\qquad c\ge1,\\
 R=\operatorname{pow2ceil}(10^7\ell W_*n/s_0),\qquad
 T=\operatorname{pow2ceil}(16\sqrt{W_*}),\qquad \tau=R^{-6},\\
 H=40,\qquad q=2^{\lfloor(\log_2 n)/H\rfloor},\qquad
 p=H-2,\qquad n_j=n/q^j,\qquad L=16T .
\end{gathered}
$$
Take the [sparse neighbor averages](lift.md#the-sparse-correction-lemma) $B_j$ from $n_{j+1}$ to $n_j$. Write $\Phi_0=I$, $\Phi_j=B_0\cdots B_{j-1}$ and
$$
 \Psi(u)=\sum_{j=0}^p L^j\Phi_j u_j,\qquad
 \mathcal B=\{\Psi(u):\|u_j\|_\infty\le1\},\qquad G=\sum_{j=0}^p L^j .
$$
The short-list solver uses only that each $B_j$ contracts the peak. The full-grid decoder uses expansion too. The promise is
$$
 \mathcal F=\{y\in\mathcal K:z^\top y=h_0\},\qquad
                   \mathcal F\cap(b+r\mathcal B)\ne\varnothing .       \tag{1}
$$
The compiled equations are
$$
           y=tb+r\Psi(u),\qquad y\in\mathcal K,\qquad z^\top y=t h_0 .
$$
Here $s$ sets the measurement precision. We start directly at a supplied affine slice, without assuming that a preceding flag call reached it.

The main registers are the $u_j$, one extra free vector of length $n$, copies of $t\mathbf1_n$, and the measurements
$$
                      (u_{j,i}-a t)/(2T),\qquad a\in C_{j,i}.
$$
Lists $C_{j,i}$ are public dyadics in $[-T,T]$ with $O(\log n)$ bits. At each level pack the first items into one register, then the second items, and so on, repeating each item $n/n_j$ times and leaving absent positions zero. Use polylogarithmically many items per position. If $D_1$ counts all main registers other than the copies of $t\mathbf1_n$, including the free one, take $P=\lceil128W_*(1+D_1)\rceil$ copies of $t\mathbf1_n$ and $S=Pn$. The intermediate $y$ has no box constraint.

### Avoiding flags on intermediate scales

Use the [equation compiler](../hs-actions/dense.md#compiling-linear-constraints) with vector capacity $M=2n$, prescribed supports, one tied copy per variable, paired slots and half-support doubling. These give eight occurrences of each registered scalar in the exact kernel. We make one change to the initial scaling. A sequence of ordinary halvings could have many reportable entries at unknown intermediate scales. Instead divide by $M$ a sufficiently large **constant** number of times. For one division use two full internal registers
$$
                     W h=x,\qquad W x'=h
$$
with raw symmetric Walsh $W$ of order $M$. Thus $h=Wx/M$, $x'=x/M$. To impose the first equation use $2Wh=(S_M+S_M^\top)x$ with a tied copy on repeated occurrences and the [skew pair](../hs-cube/equations.md#arithmetic-on-the-vectors). The same holds for the second equation.

Each step divides squared norm by $M$. For a boxed main register every subsequent register of this chain has squared norm at most one and is boxed. Mark all their bits clear. Even counting copies, at most $O((P+D_1)/\tau^2)$ errors can result, by summing squared norms. With initial data included, chains and copies contribute at most $8/(1-1/M)\le12$ times the main squared norm. Run the arithmetic on the last scaled copies. Choose the common power of $1/M$ using polynomial bounds on all unscaled values, so subsequent internal variables have total squared norm at most one and every magnitude is below $\tau$. The filter below needs a separate check of these polynomial bounds.

The resulting sign Hadamard has order $2N$ with $N=\widetilde O(n)$ and $N/S$ polylogarithmic. Use the [flag contract](lift.md#what-would-suffice) with $W_N=(100\ln(4N))^c$. One exact boxed null vector $X$ with $\|X\|^2\ge S/W_N$ must justify the bits, clear at magnitude at most $\tau$ and set at magnitude at least $2\tau$, apart from the error allowance. The promised point gives a boxed assignment at $t=1$ meeting $S$. Conversely every qualifying $X$ obeys, eventually,
$$
         Pn/W_*\le\|X\|^2\le12(Pnt^2+D_1 n)+1,\qquad |t|\ge1/T.      \tag{2}
$$
Thus $y/t\in\mathcal F$. The exact dimension is $\dim\mathcal K+n+\sum_{j>0}n_j$. Choose freely $y\in\mathcal K$, the extra vector and the higher $u_j$. Then $t=z^\top y/h_0$ and the coefficient of $u_0$ is $rI$. This dimension gives the full-kernel leverage bound since every leverage is at most one.

For the gap, restore ties and recompute scaled registers, undoing the common scaling at polynomial cost in the error estimate. Correct $y$ to $\mathcal K$ by the estimates below, then reset $t,u_0$ and propagate. All changes are polynomial times the initial equation residual. [Doubling](../hs-actions/dense.md#compiling-linear-constraints) preserves an inverse-polynomial positive gap. These corrections concern distance to a subspace and need not preserve the box.

The solver knows the layout, including active slots, masks and equations. The private data are the original signs. A raw gate for an order-$d$ table $A$ uses
$2(I\otimes A)=(S_{M/d}\otimes A)+(S_{M/d}^\top\otimes A)$, and likewise for transpose. Each final entry takes at most one private read. In reverse, an occurrence of this block reads any desired private sign by removing public signs from the block and outer Walsh factors. Use the [packing procedure](lift.md#accounting-and-a-replay) for maps with repeated sources, positions for the constant register, and list items. All public masks, permutations, graphs and dyadic linear gates cost $\widetilde O(n)$ to prepare on each invocation, including on a new center. This uses the [charged exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement). No entry oracle performs an uncharged product. We use sufficiently large orders throughout.

## Several forbidden intervals per coordinate

Here is the list version of [moving away from prescribed values](avoidance.md#moving-away-from-prescribed-values). Write $\Pi$ for the orthogonal projector onto $V$, $\pi_i=\Pi_{ii}$. At each marked $i$ require $\pi_i\ge\alpha>0$. For $\gamma>0$ and integer $a_*\ge1$, starting anywhere one can move by $h\in V$ so each marked coordinate ends at distance **greater** than $\gamma$ from each of at most $a_*$ prescribed centers there. For any $M_0\ge1$ simultaneous test vectors $v$, one may require
$$
                 |v^\top h|\le
       16a_* m_0\gamma\|\Pi v\|_2/\alpha^{3/2},\qquad
                 m_0=\lceil\log_2(32M_0)\rceil .                     \tag{3}
$$

Indeed choose the first failing coordinate and center, move by a fair sign times $2\gamma\Pi e_i/\pi_i$, and stop when no pair fails. Use one potential $(B-|x_i-a|)_+^2$ per pair, $B=4a_*\gamma/\alpha$. Let $n_i$ count expected selections at coordinate $i$ **summed over its centers**, first up to any finite horizon. Sum inequality (2) of the avoidance proof over centers at $j$ and all steps. Each selection there earns the negative term at least once. Thus
$$
 2B\gamma n_j\le a_*B^2+
       4a_*\gamma^2\sum_i\Pi_{ji}^2 n_i/\pi_i^2 .
$$
Here and below the sum is over marked indices. Use $\sum_i\Pi_{ji}^2\le\pi_j$ and maximize $n_j/\pi_j$ to get
$$
 2B\gamma u\le a_* B^2/\alpha+4a_*\gamma^2 u/\alpha,\qquad
               u=\max_j n_j/\pi_j\le4a_*^2/\alpha^2 .
$$
An empty marked set needs no motion. Otherwise the uniform bound gives finite expected stopping time. From any state, the expected sum of squared increments in test $v$ is at most
$16a_*^2\gamma^2\|\Pi v\|^2/\alpha^3$, which also bounds one squared increment. The [segment and exponential estimates](avoidance.md#all-tests-on-one-path) give (3). The proof uses randomness only for existence.

### A deterministic answer

Count one extra center zero at every position, so $1+|C_{j,i}|\le a_*$. Set $\gamma=8T\tau$, $m_0=\lceil\log_2(32n)\rceil$. Suppose
$$
       a_*\gamma(6+2L+16m_0/\alpha^{3/2})\le1 .                     \tag{4}
$$
First suppose $V=\mathcal K\cap z^\perp$ has leverage at least $\alpha$ except at $e_0\le n^{3/4}/(16a_*)$ coordinates. **Set all active entries of the coefficient, measurement and constant registers**, including copies. Clear everything else. This takes $O(N)$ work after setup with zero additional private reads.

Start with any coefficients in (1) at $t=1$. Process $j=p,\ldots,1$. Move each $u_{j,i}$ by at most $2a_*\gamma$ to avoid its closed forbidden intervals of radius $\gamma$, possible by total length. For the vector $d_j$ of changes subtract $L B_{j-1}d_j$ from $u_{j-1}$. This preserves $\Psi$ exactly. Each level receives at most one such compensation. At level zero apply (3) on the good positions, testing all coordinates. This changes $y$ by $rh$, preserving its equations. By (4) every coefficient now has peak at most two.

Halve the whole tuple, taking the extra vector zero. All main registers are boxed and the constant registers alone contribute $S/4$. Off the exceptions every active measurement has magnitude greater than $\gamma/(4T)=2\tau$, and the zero center handles the coefficients themselves. The only large group of possibly wrong flags is at level zero, with no packing repetition there and at most $8a_*e_0$ affected bits. Together with the scaling chains this fits $\lfloor N^{3/4}\rfloor$. Neither the exceptional positions nor the projected steps are computed.

We will also use
$$
          \mathcal K=\{(v,g+Jv,g-Jv,f):v,g,f\text{ free}\},        \tag{5}
$$
with $z$ supported on $v$. It suffices to have the leverage assumption just on the $v$ coordinates of some subspace $V_0\subseteq z_v^\perp$ and $\|\Pi_{V_0}J_i^\top\|\le1$ on every row $J_i$. Work in level-zero coefficient units. Apply (3) starting at $u_{0,v}$ with coordinate tests and the rows of $J$. Add $(h,q'+Jh,q'-Jh,w')$ to $u_0$. After including the effects of $Jh$, each $q'_i$ can be chosen with $|q'_i|\le4a_*\gamma$ to avoid both lists. Take $w'$ independently, with peak at most $2a_*\gamma$. This changes the logical parameters $(v,g,f)$ by $r(h,q',w')$, preserving the subtotal. Inequality (4) allows these extra changes. The argument controls the peak of $Jv$ by testing its rows, even if $\|J\|$ is large. The boxed pair forces $|(Jv)_i|\le1$ regardless of the choice of $g_i$.

## A flat score with no auxiliary free coordinates in the base

Take any raw sign Hadamard $A$ of order $d$, $U=A/\sqrt d$, any public probability vector $w$ and inverse-polylogarithmic $0<\nu\le1$. For the [full flat tests](../hs-transcripts/motion.md#changing-the-source-coordinates),
$$
 Q=U^\top\operatorname{diag}(w)U-I/d,\qquad
 F=\{p:w_p\le(1+\nu)/d\},\qquad f=|F|/d\ge\nu/(1+\nu).
$$
Use $n=2d$, $s=|F|$, $d_0=2^{\lceil(\log_2 d)/2\rceil}$ and
$$
   \mathcal K=\{(v,P_{F^c}v+P_F Av/d_0):P_{F^c}Uv=0\}.
$$
Here $P_F$ denotes the diagonal mask. Every such $v$ obeys $v^\top Qv\le(\nu/d)\|v\|^2$, and a boxed tuple gives peaks at most one on $v$ and $\sqrt2$ on $Uv$. For stability project $v$ onto $U^\top\mathbb R^F$ and recompute the second block.

The dimension is $|F|$. On the domain $U^\top\mathbb R^F$ every input coordinate has squared functional norm $f$ by the sign magnitudes. The same holds for its duplicate. Each output in $F$ has squared functional norm $d/d_0^2\ge1/2$. The graph map has squared norm at most three, so every graph leverage is at least $f/6$. Imposing $z^\top y=0$ loses at most one in total leverage. Hence $\alpha=f/12$ works outside at most $12/f$ positions, and (4) holds for e.g. $a_*\le\log_2 n$ eventually. Reading weights, preparing masks and giving the answer costs $\widetilde O(d)$ in total with zero reads of $A$.

Substantial slices exist. A vertex of the boxed graph saturates at least $|F|$ coordinates, since otherwise a nonzero graph direction preserves all the active constraints. Use their signs on any $|F|$ saturated positions for $z$ and take $h_0=|F|/2$. Half that vertex is feasible, and on this entire slice $\|v\|^2\ge|F|/12$. Finding such $z$ remains a separate task.

For a small example use binary Walsh order four, $A=\operatorname{diag}(1,1,1,-1)W_4$, $w=(1/2,1/4,1/4,0)$, $\nu=1/5$. Only row zero is excluded. Take
$z=(1,0,1,-1,0,0,0,0)$, $h_0=1/2$. Two points on the slice are
$$
\begin{aligned}
 8y  &=(-4,-2,7,-1,-4,3,-6,5),\\
 8y' &=(-5,2,6,-3,-5,1,-3,8).
\end{aligned}
$$
Their scores $v^\top Qv$ are $-25/256$ and $-1/4$. For a level-zero illustration take $b=0,r=1,t=1/2$, higher coefficients zero, $T=4,\tau=1/256$. With $u_0=y/2$ every measurement at center zero is set. Now use centers $y_i$ and change to $u_0=y'/2$. Every measurement is again set since every position changed by at least $1/8$ before halving. The first witness would force every new bit clear. These small constants illustrate the measurements only.

## Weighted affine tests from raw signs

Here is a construction for general [motion data](../hs-cube/equations.md#data-for-a-trial). It covers arbitrary supports, banks and weights in that interface. Use a private raw sign Hadamard $A$ of order $D$, $1\le m\le D$, public dyadic data of $O(\log D)$ bits and a requested support of size $k_0\ge1$. Write
$$
 a_{ip\sigma}=U_i+\sigma A[p,:]\odot V_i,\quad
 \||U_i|+|V_i|\|_2\le1,\qquad
 C=\sum w_{ip\sigma}a_{ip\sigma}a_{ip\sigma}^\top,\qquad
 Q=C-\operatorname{diag}C .
$$
The weights are nonnegative and sum to one. For inverse-polylogarithmic $0<\nu\le1$ we aim for a vector supported there with both input and test peaks at most one, squared norm at least $k_0/\operatorname{polylog}(D)$ and score $k_0 v^\top Qv/\|v\|^2\le2\nu$. Use the above lift with
$$
\begin{gathered}
 n=\operatorname{pow2ceil}(4D+4m(D+1)),\qquad
 \lambda=\operatorname{pow2floor}(\nu),\qquad s=\lambda n,\\
 \rho=\lambda/(4096\operatorname{pow2ceil}(\log_2(4n))),\qquad
 B_*=4TG,\qquad \epsilon=\lambda\rho^2/(128B_*^2).
\end{gathered}
$$
All inverse tolerances are polylogarithmic. The following setup needs no product oracle.

### Paying for a coarse diagonal

Compute a nonnegative diagonal $\widehat D$ with
$$
 \operatorname{tr}\widehat D\le1,\qquad
                  \sum_j|C_{jj}-\widehat D_{jj}|\le\epsilon .       \tag{6}
$$
In addition, for the proof there will be a positive semidefinite $C_0$ with
$$
       (C_0)_{jj}\le\widehat D_{jj},\qquad C-C_0\succeq0,\qquad
                      \operatorname{rank}(C-C_0)=O(m\log D).         \tag{7}
$$
Only $\widehat D$ is computed. For each input $i$ put $b_p=w_{ip+}+w_{ip-}$, $u_p=w_{ip+}-w_{ip-}$, $b=\sum_p b_p$. The diagonal contribution is
$$
           b(U_{ij}^2+V_{ij}^2)+2U_{ij}V_{ij}(A^\top u)_j .
$$
Sort outputs by nonincreasing $b_p$. Independently sort columns by nonincreasing $|U_{ij}V_{ij}|$. For column ranks $l$ through $\min(2l-1,D)$, $l$ a power of two starting at one, keep the first
$$
   t_l=\min\{D,\operatorname{pow2ceil}(D/(l\eta^2))\},\qquad
               \eta=\epsilon/(2(1+\log_2 D))
$$
rows in the cross term. Read just this rectangle, skipping terms with zero coefficient. Nonnegativity and the trace bound follow coordinatewise from $|\sum_{\rm kept}u_p A_{pj}|\le b$ and the input envelope.

If any tail remains, its $u$ norm is at most $b/\sqrt{t_l}$ by sorting. The column group's vector of $U_{ij}V_{ij}$ has norm at most $1/\sqrt l$ since its full absolute sum is at most one. By Cauchy–Schwarz and $\|A\|=\sqrt D$, the group's total absolute diagonal error is at most $2b\sqrt{D/(lt_l)}\le2b\eta$. This proves (6) by summation. Each rectangle costs $O(D/\eta^2)$ including summation. Sorting and every read thus fit $\widetilde O(mD)$.

To see (7), split each sorted row list at all the cutoffs $t_l$. In each block of positive mass $b'$ form the weighted covariance of the vectors $a_{ip\sigma}$, using both signs and multiplying the normalized covariance by $b'$. Sum these matrices for $C_0$. Subtracting the mean costs at most one rank per block. In a column whose cross term includes the block, the covariance diagonal is at most the actual second moment there. If the block is excluded, the same covariance is at most $b' V_{ij}^2$ because centering removes the constant $U_{ij}$. This proves the diagonal bound also in the excluded case. The use of whole blocks for each column is important.

For example, let $D$ be a power of four, $U_1=V_1=\mathbf1/(2\sqrt D)$ and put all mass on the positive sign of a constant positive row. Then $C_{jj}=1/D$. Omitting the sole heavy row everywhere would give $1/(2D)$ and total error $1/2$. The sorted procedure includes it in every column and $C_0=0$.

### Lower leverage in the low spectrum

Within the given support retain $I$ where $\widehat D_{jj}\le4/k_0$ and $\sum_i V_{ij}^2\le4m/k_0$. Its size $k$ is at least $k_0/2$ by the two sum bounds. Restrict to $I$ in
$$
           M_1=k(C-\widehat D)_{II},\qquad M_0=k(C_0-\widehat D)_{II}.
$$
Both have spectra in $[-4,k]$. Also $\operatorname{tr}M_1\le k\epsilon$, and $M_0$ has nonpositive diagonal. Let $P_1,P_0$ project onto eigenvalues at most $\lambda/8,\lambda/16$ respectively. Then
$$
     \operatorname{rank}P_1\ge\lambda k/128,\qquad
                      (P_0)_{jj}\ge\lambda/128 .
$$
For the first inequality bound the trace below using $-4$ on $P_1$ and $\lambda/8$ off it. For the second apply the analogous bound with $\lambda/16$ to each diagonal entry.

We transfer the **coordinate** estimate, allowing a small exceptional set. Put $a=\lceil4096\ln(4D)/\lambda\rceil$. In the range of $P_0$ impose
$$
       (M_1-M_0)(M_0+4I_k)^i v=0\qquad(0\le i<a)
$$
and denote the resulting subspace by $Z$. By (7) the dimension loss is $O(am\log D)$. On $Z$ the two shifted powers agree through power $a$, by induction. Consequently
$$
 \|(I_k-P_1)v\|
       \le\left(\frac{4+\lambda/16}{4+\lambda/8}\right)^a\|v\|
       \le D^{-16}\|v\| .
$$
Outside $O(am\log(D)/\lambda)$ positions the leverage on $Z$ is at least $\lambda/256$, by summing the losses from $P_0$. Project a unit vector maximizing a given coordinate on $Z$ to $P_1$. Its norm can only decrease and its coordinate changes by at most $D^{-16}$. Thus the leverage on $P_1$ is at least $\lambda/512$ off these exceptions. Even multiplied by any fixed log power their number is $o(n^{3/4})$, because $m\le\sqrt n$. The estimate uses no computed eigenspace.

### A stable linear system for the score

Let $Ev$ consist of $A(V_i\odot v)$ and $U_i^\top v$ once per input, with $v$ extended by zeros off $I$. Each row has norm at most one and $\|E\|^2\le4mD/k_0+m$. Use the linear map $Jv=(Fv,Ev)$ where
$$
\begin{aligned}
    B&=I_k+(M_1-\lambda I_k/4)/8,\\
    h_0'+h_a'&=v,\qquad h_i'=B h_{i-1}'\quad(1\le i\le a),\qquad
    Fv=D^4 h_a'.
\end{aligned}                                                       \tag{8}
$$
On an eigenvalue $x\ge0$ of $B$, $h_i'$ has multiplier $x^i/(1+x^a)$, always at most one. For example at $x=2,a=3$ the multipliers are $1/9,2/9,4/9,8/9$. On $P_1$ we have $x\le1-\lambda/64$, so $\|FP_1\|\le D^{-12}$. On eigenvalues of $M_1$ at least $\lambda/2$ we have $x\ge1$, so the multiplier of $F$ is at least $D^4/2$.

For implementation impose all equations in (8) together on the scaled data. Each occurrence of $M_1$ uses the [parallel affine and transpose gates](../hs-cube/equations.md#arithmetic-on-the-vectors), masking back to $I$ after subtracting the public $\widehat D$. Each gate circuit from one $h_{i-1}'$ to its tested output has logarithmic depth and a bounded number of dense transforms per path. There are polylogarithmically many such circuits. The system is coupled through $h_0'+h_a'$ and has a unique solution. In particular we never form $B^a$ in a register.

For the error estimate, in a single mode let the errors be $e_0$ in the sum and $e_i$ in $h_i'-x h_{i-1}'$ for $i>0$. The change at index $i$ is
$$
 \frac{x^i e_0+\sum_{j=1}^i x^{i-j} e_j-
                     \sum_{j=i+1}^a x^{a+i-j} e_j}{1+x^a}.
$$
Every coefficient has magnitude at most one. By the spectral theorem the change in each vector is bounded by the sum of the Euclidean error norms. Restoring each local gate circuit with its actual input first gives such errors with polynomial amplification. The displayed inverse bound then restores the entire system with polynomial amplification. Recompute the outputs from $v$ and the free data. This proves the correction estimate used by the compiler. The exact multipliers bounded by one give polynomial size bounds for the common scaling, including the internal gates of each individual circuit.

### Short lists for the entire bank

Use (5), with $g$ of length $k+m(D+1)$ and $f$ filling the remaining positions. The dimension is $n-k-m(D+1)$. For correction retain the means of the pairs and recompute their differences from $v$. Use $z$ supported on the $k$ input positions and require $h_0\ge\rho k$ in (1). On $V_0=\operatorname{ran} P_1\cap z_v^\perp$ every row of $J$ has projected norm at most one by (8). Losing at most one more unit of total leverage, we may take $\alpha=\lambda/1024$ outside an additional $1024/\lambda$ exceptions. Now (4) holds e.g. for $a_*\le\log_2 n$ eventually. This gives the deterministic flags at every promised $(b,r)$, including the full cost of (6). The free shifts $g$ help only on the paired measurements. The proof for the unpaired $v$ positions needs the spectral estimate.

There is also a version **with no free shift or padding variables** when $n/k$ is polylogarithmic. Define a length-$n$ graph by repeating $v$ cyclically, starting with a full copy. To the next $k$ positions add $Fv$ and to the following $m(D+1)$ positions add $\theta Ev$, using a dyadic $\sqrt\lambda/256\le\theta\le\sqrt\lambda/128$. The dimension is $k$. On $P_1$ the squared norm of this graph map is at most $20n/k$ by the repetition count and the bound on $E$. Except for repetitions of the exceptional input positions, each row on $P_1$ has functional norm at least $\sqrt\lambda/64$ by the reverse triangle inequality. Hence the graph leverage is at least $\lambda k/(81920 n)$ there. After imposing the tangent hyperplane use half this bound, adding at most its reciprocal in exceptions. Use $s=\lambda k$ in the lift for this version. The values of $T,G$ and (6) are unchanged. The exceptions still fit and (4) holds for the same lists.

To check existence of substantial slices in either graph, take a fair independent sign sum of an orthonormal basis of $\operatorname{ran} P_1$. Its squared length is the rank. Every coordinate and row of $J$ has variance proxy at most one. With positive probability they all have magnitude at most $\sqrt{2\ln(4n)}$ by the sign tail bound and a union bound. Divide by twice that quantity and take any free data zero. The tuple is boxed, with $\|v\|_1\ge\|v\|^2\ge\lambda k/(1024\ln(4n))$. Its input signs give a subtotal at least $\rho k$, and scaling down realizes $h_0=\rho k$. The flag algorithm is conditional on a supplied feasible slice. It does not execute this existence proof.

### What the flags certify

For any point on the slice of peak at most $B_*$ the subtotal and Cauchy–Schwarz give $\|v\|^2\ge\rho^2 k$. Also $\|Fv\|_\infty\le2B_*$ and $\|Ev\|_\infty\le2B_*/\theta$ in both versions, using the same $\theta$ for the estimate. In particular (2) gives such a point whenever $\|b\|_\infty\le2TG$ and $r\le1$, as in the lift. By (8) the projection of $v$ on eigenvalues of $M_1$ at least $\lambda/2$ has norm at most $4D^{-4}\sqrt{k}B_*$. Thus
$$
 \frac{k v^\top Qv}{\|v\|^2}
 \le \frac{\lambda}{2}
       +\frac{16kB_*^2}{D^8\rho^2}
       +\frac{\epsilon B_*^2}{\rho^2}
 <\frac{3\lambda}{4}.
$$
The final error term charges (6) using $\|v\|_\infty\le B_*$. Since $k_0/k\le2$, scaling $v$ by $\theta/(8B_*)$ meets the stated motion bounds, with slack for the [original data rounding](../hs-cube/equations.md#data-for-a-trial) if used. All the unknown motion coordinates belong to **one** point $y/t\in\mathcal F\cap(b+rT\mathcal B)$ for that call. Existence in $b+r\mathcal B$ in (1) is a separate premise. The two points can differ.

These are flags on a newly constructed scored instance. They do not give numerical access to that point. With full grids, the [shrinking-radius update](lift.md#a-changing-witness-at-a-shrinking-radius) gives such access to inverse-polynomial accuracy. For example, at $rG\le n^{-10}$ the input portion of $b$ differs from a feasible $v$ by at most $\sqrt k\,n^{-10}$ in Euclidean norm. Test rows have norm at most one and $\|Q\|\le1$, so the same scaling still works eventually. With short lists, simply collecting set bits from many calls cannot justify this update.

## Full grids with tangent leverage one quarter

Take $C_{j,i}=[-T,T]\cap\tau\mathbb Z$. At every level-zero position a nearest grid value to $u_{0,i}/t$ is forced clear by (2). Setting all those measurements would cost at least $n$ errors, exceeding $N^{3/4}$ eventually. In contrast one can offer these same centers one at a time in separate short-list calls and receive all active bits set each time. Splitting the grid drops a common-witness condition.

Here is an exact equivalence in charged time for the full moving calls on one family. For **any** private order-$d$ sign Hadamard $A$ put $n=4d$, $s=d$, $u=A\mathbf1/d$, $Jg=(g,g,g,g)$, and
$$
\begin{aligned}
 \mathcal K&=\{Jg+\xi(\mathbf1,-\mathbf1,u,-u):g\in\mathbb R^d,\ \xi\in\mathbb R\},\\
 z&=(\mathbf1,-\mathbf1,0,0),\qquad h_0=d,\qquad
 \mathcal F=\{Jg+c_0:g\in\mathbb R^d\},\qquad c_0=(\mathbf1,-\mathbf1,u,-u)/2.
\end{aligned}
$$
The base dimension is $d+1$. Enforce $y_1+y_2=y_3+y_4$, constancy of $y_1-y_2$, and $d(y_3-y_4)=A(y_1-y_2)$. For stability fix the common mean and constant difference from the first pair, then recompute the other pair. No preparation of $u$ is required. Every $\|g\|_\infty\le1/2$ works at $b=0,r=1$. The tangent projector is $JJ^\top/4$, so every coordinate has leverage $1/4$. Even the tangent space alone has boxed vectors of squared length $4d$. The lifted length test still enforces a nonzero anchor through (2).

### From full grids to exact sums

Start at $b=0,r=1$. Use the full-grid update, with its correction of up to $\lfloor N^{3/4}\rfloor$ arbitrary errors at each invocation. After $O(\log d)$ calls with $2drG<1/2$, the new $b$ is within peak $rG$ of some $Jg+c_0$. Round $d(b_3-b_4)$ to nearest integers by comparisons in the known range. This gives $A\mathbf1$ exactly. The entire $g$ can change between calls. At order four with $A=W_4\operatorname{diag}(1,1,1,-1)$ the point has third and fourth blocks $g\pm(1,1,1,-1)/4$, giving $(2,2,2,-2)$ on subtraction and multiplication by four.

### From exact sums to every promised moving call

Given a charged exact sums algorithm, use it once through a raw block to obtain $c_0$. For an arbitrary promised $(b,r)$ we must still find feasible coefficients. Put $g^0=b_1-c_{0,1}$ and
$$
          a_0=(Jg^0+c_0-b)/r,\qquad
       Z=a_0+Jv-\sum_{j>0}L^j\Phi_j u_j .
$$
By (1) some $\|v\|_\infty\le G$, $\|u_j\|_\infty\le1$ give $\|Z\|_\infty\le1$. Indeed take $v=(g-g^0)/r$ and use the first block of (1). Thus $\|a_0\|_\infty\le2G$, and all choices in these boxes have $\|Z\|_\infty\le4G$.

Start unit weights on the $2n$ scores $\pm Z_i$. At each step minimize the weighted sum over the boxes, using sparse transposes and choosing endpoints by coefficient sign. The weighted mean is at most one. Multiply each weight by $1+\eta s'$ for its current signed score $s'$, where $\eta=1/(64G^2)$. After $M'=\lceil128G^2\ln(2n)\rceil$ steps the averages satisfy
$$
       \|\overline Z\|_\infty
           \le 1+\frac{\ln(2n)}{\eta M'}+16G^2\eta\le 7/4 .
$$
Indeed total weight is at most $2n\exp(\eta M')$, and each log weight is at least the sum of $\eta s'-\eta^2(s')^2$ since $|\eta s'|\le1/2$. Use $t=1/2$, $u_0=\overline Z/2$, the other coefficients $\overline u_j/2$, and $y=(J(g^0+r\overline v)+c_0)/2$. This exact assignment is boxed on main registers and has length squared at least $S/4$. Compute their flags directly, using the previous clear rule for internal variables.

The sparse products in both directions and all scalar updates cost $\widetilde O(d)$ in total since $G$ is polylogarithmic. This proves the equivalence including arbitrary moving calls. As [usual](../hs-actions/dense.md#a-prescribed-product-in-one-dimension), column signing, differencing, binary expansion and transposition convert exact sums into bounded-integer products in either orientation. This equivalence does not give an unrestricted algorithm for sums.

## A full-grid obstruction inside the scored construction

Use the graph without free shifts in the weighted construction. We give public bank data and a public subtotal for which full-grid answers yield exact row sums. This example has zero affine offsets $U_i$, an exactly known diagonal, all columns retained, a constant spectral gap around zero and a negative eigenspace of dimension greater than half the input dimension. The implication concerns flags on this graph, whose filter and subtotal impose more than the score inequality alone. We do not assert that a particular trajectory of the HS walk reaches these weights.

Let $A$ be any private order-$d$ raw sign Hadamard, initially with $d=2^l$ a power of four. Let $W$ be raw Walsh, $H_A=A/\sqrt d$, $H_W=W/\sqrt d$, $\mu=1/\sqrt d$. For the weighted construction use $D=4d$ and the raw table
$$
 \begin{pmatrix}
  A&-A&W&-W\\
  A&-A&-W&W\\
  W&W&W&W\\
  W&W&-W&-W
 \end{pmatrix}.
$$
Its rows are orthogonal by block cancellation. Write the full input as
$v=(g+x,g-x,h+y,h-y)$. Here $g,h,x,y$ have length $d$.

Use a power-of-two list of $b_{\rm sh}=\operatorname{polylog}(d)$ nonzero binary shifts $s'$ such that for every nonzero frequency at least $2/5$ of the shifts have odd dot product with it. For example use the [binary field shifts](../hs-actions/flags.md#first-call-fix-a-signed-subtotal) at field size at least $16l$ and less than $32l$, replacing zero shifts by any nonzero shift. Replacement can only increase the count. For each shift use a sign modulation $D_{s'}$ constant on its two-point orbits with $\|H_W D_{s'}\mathbf1\|_\infty\le2$. Change binary coordinates to take $s'$ to the first unit vector. Leave the first two bits unused and multiply $(-1)^{ab}$ over disjoint pairs of the remaining bits. The normalized two-bit Walsh transform of the four paired signs has every magnitude one, and the two unused bits give peak two. The linear coordinate change permutes Walsh frequencies.

Take $\nu=1/8$, $k_0=D$ and the following $m=b_{\rm sh}+2$ inputs. Split each weight equally between the two signs. Constant entries within a block are denoted by the constant.

* Use $V_0=(\mu,\mu,1,1)/(2\sqrt d)$ and give total weight $1/2$ uniformly to the first output block.
* For each shift use $V_{s'}=(D_{s'}\mathbf1,-D_{s'}\mathbf1,0,0)/(2\sqrt d)$. Give total weight $(1-\mu^2)/(2b_{\rm sh})$ uniformly to the frequencies in the third block having odd dot product with $s'$.
* Give the remaining $\mu^2/2$ to a zero input at any row.

These are dyadic normalized data. The first input's weighted block is $\mu H_A x+H_W y$ and a shift's weighted block is $H_W D_{s'}x$. Projection onto the indicated frequencies pulls back to $(I-S_{s'})/2$, where $S_{s'}$ translates by $s'$, since $D_{s'}$ commutes with that translation. Write $P$ for the average of these projections. Its diagonal is $1/2$, it kills the constants, and all other eigenvalues are at least $2/5$. Thus
$$
       Dv^\top C v
       =2\|\mu H_A x+H_W y\|^2+4(1-\mu^2)x^\top P x .
$$
Every diagonal entry of $DC$ equals $1/2$. Also $\sum_i V_{ij}^2\le m/D$. Hence $k=D$ and $M_1=DC-I_D/2$ without a private read.

On the two mean blocks $M_1$ is $-I/2$. In orthonormal contrast coordinates $\sqrt2 x,\sqrt2 H_A^\top H_W y$, each eigenvalue $p'$ of $P$ gives the block
$$
  \begin{pmatrix}
     \mu^2+2(1-\mu^2)p'-1/2 & \mu\\
     \mu & 1/2
  \end{pmatrix}.
$$
At $p'=0$ the eigenvalues are $-1/2,1/2+\mu^2$. At $p'\ge2/5$ the smaller is at least $3/10-\mu>1/8$ eventually. The entire low space therefore consists of arbitrary $g,h$ and
$$
               x=\xi\mathbf1,\qquad
               y=-\mu\xi H_W^\top H_A\mathbf1 .                     \tag{9}
$$
It has dimension $2d+1$. The squared lengths of the coordinate functionals on the mean space alone are $1/2$.

Choose $z=(\mathbf1,-\mathbf1,0,0)$ on the first copy of $v$ and zero elsewhere, $h_0=d/2$. At $g=h=0,\xi=1/4$ the input peak is at most $1/4$. The first bank input has output blocks $0,2\mu H_A x,0,0$. For the shifts the nonzero blocks are $H_W D_{s'}x$ twice. Thus every test, including unweighted rows, has magnitude at most $1/2$. The small multiplier of $F$ on (9) makes the whole graph boxed. This supplies (1) at $b=0,r=1$ and the subtotal exceeds $\rho k$.

Run the moving full grids until $rG\le n^{-10}$. For any feasible point within peak $rG$ of this center the score register in (8) bounds the distance of $v$ to (9) by $4D^{-4}\sqrt D B_*$. The subtotal fixes the mean of $x$ at $1/4$ exactly, so the nearby vector in (9) has $\xi=1/4$ up to at most this Euclidean error divided by $\sqrt d$. Replacing its $\xi$ by $1/4$ increases the error by at most a constant factor. Extract the half-difference $\widehat y$ of blocks three and four from the first copy of $v$ at the center. Round
$$
                         -4d H_W\widehat y
$$
to nearest integers. By (9) the exact target is $A\mathbf1$, and the error is $O(d(D^{-4}\sqrt D B_*+\sqrt D n^{-10}))=o(1)$ in Euclidean norm. The Walsh product and the construction of shifts and modulations take $\widetilde O(d)$ work. Each original table access still costs at most one sign. For odd $\log_2 d$ first use $A\otimes W_2$ and take half of each first row sum in the pairs.

For the cancellation at $d=4$ use $A=W_4\operatorname{diag}(1,1,1,-1)$. Then $H_W^\top H_A\mathbf1=(1,1,1,-1)$, so $y=(-1,-1,-1,1)/8$ at $\xi=1/4$. Multiplying by $-16H_W$ gives $(2,2,2,-2)$. The spectral separation estimate above is for large orders. The example shows how the two unconstrained means disappear from the readout.

## A comparison in a single full-grid call

The [squared-difference comparison](comparison.md) also survives the higher levels of the lift on a slice with constant tangent leverage. Here only the initial call at $b=0,r=1$ is needed. Put $n=4d,s=d$ as in the quarter-leverage example. For private sign Hadamards $A,A'$ of order $d$ set
$$
            D'=(A-A')/2,\qquad \Delta=\|D'\mathbf1\|^2 .
$$
Write $b_i^\top$ for row $i$ of the public first averaging map $B_0$. Choose $s_i'\in\{\pm1\}$ so that $s_i'(b_i-b_{d+i})$ has nonpositive inner product with the sum already chosen, for $i=1,\ldots,d$. With $z_0=(s',-s',0,0)$ this gives
$$
       \|B_0^\top z_0\|^2\le 2d,\qquad
       \|B_0^\top z_0\|_1\le d\sqrt{8/q}
$$
by nonnegativity and unit sums of the rows, then Cauchy–Schwarz on $n/q$ positions. Only sparse public rows are touched.

Use the base subspace
$$
  (g+\xi s',g-\xi s',g+\psi\mathbf1,g-\psi\mathbf1),\qquad
  \psi=d\Delta\,\xi,\qquad z=(s',-s',\mathbf1,-\mathbf1),\quad h_0=d .
$$
Compute the constant $\xi\mathbf1$ by signing the first half-difference. Apply $D'$ then $(D')^\top$ to that vector, sum its coordinates, multiply by $d$ and broadcast to obtain the last half-difference. All these are internal scaled calculations. As in the quarter-leverage example, keep the first mean and one signed difference and recompute the rest for the gap. The dimension is $d+1$. The slice fixes $\xi+\psi=1/2$, hence $2\xi=1/(1+d\Delta)$, and every $g$ of peak at most $1/2$ works. The tangent projector is unchanged.

From level zero alone choose any clear grid point $\lambda_i$ at one designated copy, defaulting to zero. By (2) all but at most $N^{3/4}$ positions approximate $u_{0,i}/t$ to $4T^2\tau$, the rest to $2T$. Every higher term factors through $B_0$ and the peak of the remaining sum after division by $t$ is at most $TG$. Thus
$$
  \left|\frac{z_0^\top\lambda}{d}-\frac{1}{1+d\Delta}\right|
          \le 8T^2\tau+2T N^{3/4}/d+TG\sqrt{8/q}=o(1).
$$
Thresholding at $1/2$ decides exact equality of row sums, since a nonzero $\Delta$ is an integer. With a regular reference this transfers the [fixed-round obstruction](rounds.md#the-lower-bound) without increasing the rounds of private reads. The [diagonal simulation](comparison.md#counting-and-charging) transfers arbitrary exact sums in deterministic probes. It uses unrestricted computation to complete a transcript. The charged implication from the single binary decision remains open.

## Scope and contributions

There are many directions on each of these slices, including on the comparison instances. The subtotal still fixes a linear functional. The constructions do not show that every large homogeneous kernel contains a mandatory product, or that the full-grid solvers are impossible in near-linear charged time. A remaining problem is how to choose a useful subtotal and shrink the radius together when separate short-list replies may all be identical.

The OpenAI Codex investigation agent developed the list argument, the affine applications and the full-grid examples. The list argument was derived independently of the main OpenAI Codex agent's one-center proof. The presentation of (3) uses the latter's potential and tail argument. The refinement schedule and sparse correction come from the [assessment](../../records/60190de5-9f32-4d60-a4ac-0ed3b63da80e.md) as developed in the [lift](lift.md).
