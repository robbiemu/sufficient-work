# What a single dense pair forces about avoiding several row sets

## Statement

All costs here are deterministic scalar decision-tree depths, including setup. Computation between probes is free. Use dyadic orders and raw sign Hadamards. Suppose the prescribed **two flat inputs with half the signs different in each block** in [the pair comparison](profile.md) admit a sharp HS mask in near-linear probes, with arbitrary independent inner tables of order $t$, public labels, outer Walsh of order $B$ just above $t\log_2^6(2t)$ and $d=Bt$. It suffices to assume this at all large orders. The algorithm may use completely arbitrary signs and fully adaptive scalar access. The same necessity follows for that one pair on unrestricted raw tables.

Fix any dyadic integer $b\ge 2$ and constant $0<\xi<1$. There are a dyadic fraction $\rho>0$ and constants $C,H_*$ depending only on $b,\xi$ such that the following task then costs $\widetilde O(n)$ probes. Given $b$ arbitrary independent order-$n$ raw sign Hadamards $A_h$ and any prescribed row sets $R_h$ of size at most $\rho n$, return one vector $u$ of **odd integers** such that
$$
 \|u\|_\infty\le(\log_2 n)^C,\qquad n\le\|u\|^2\le H_*n,\qquad
 f(u):=\frac{\sum_h\|1_{R_h} A_hu\|^2}{bn\|u\|^2}\le\xi.                 \tag{1}
$$
Here $1_R$ restricts to the rows in $R$. For any fixed small $\xi$, the set size is still linear. The selected vector and the exact products on it can both be required, by the [row-sums implication](profile.md) and ordinary bit splitting on column-signed tables. In particular this applies to $A_1=A$, $A_2=AD$ for any prescribed sign diagonal $D$, charging only access to $A$. The bases can also be unrelated. The odd integers can even be replaced by rounding to any prescribed residue at each site modulo a fixed constant, adjusting $H_*$.

A single use of Parseval on the outer Walsh gives a factor of order $\log d$ times the mean mass $\rho$ on the row sets. At fixed $\rho$ that test soon imposes no condition. Here the output must place an arbitrarily small **constant** fraction of its energy on all the selected rows collectively, for every sufficiently large order. A coordinate vector always attains the mean but cannot meet the spread requirements. If the tables are known then a fair sign vector has expected fraction at most $\rho$, so existence is immediate. The question is the price of finding a direction deterministically. A super-near-linear lower bound for (1) would obstruct HS. This is an additional necessary selection task, with no separation from exact products claimed.

## Two public ingredients

The first is a submatrix of a Walsh matrix that spreads any input vector. Given any fixed $0<\delta<1/4$, there is a fixed dyadic fraction $c>0$ such that at every sufficiently large dyadic $m$ one can choose $cm$ input positions of normalized Walsh $V_m$. For $x$ supported there and $y=V_m x$,
$$
            \sum_{i: |y_i|>K_m\|x\|/\sqrt m} |y_i|^2\le\delta\|x\|^2,
            \qquad K_m=2\ln^3(2m).                                    \tag{2}
$$
For completeness a short proof is given below. The public choices may be found by exhaustive search.

Here is the second ingredient. Use a set of $a$ labels. For $l\in[L]$ and $v\in[Q]$ choose permutations $\pi_{v,l}$ on the $a$ labels such that for every array $w_{l,j}\ge0$ with $\sum_j w_{l,j}\le H_0$, writing $W=\sum_{l,j}w_{l,j}$, every subset $T\subseteq[Q]\times[a]$ satisfies
$$
       \sum_{(v,i)\in T,l} w_{l,\pi_{v,l}^{-1}(i)}
                    \le \frac{|T|W}{a}+\epsilon LQH_0 .                 \tag{3}
$$
This holds if $Q\ge 10\epsilon^{-2}\ln(2a+2)$ and $L\ge 10\epsilon^{-2}a$. Indeed after rescaling take $H_0=1$. By linearity it suffices to take in each $l$ either the all-zero row or one point mass. Under independent uniform permutations the left side is a sum of independent variables in $[0,1]$ with the displayed first term as expectation. The Hoeffding bound $\exp(-2\epsilon^2 LQ)$ pays for all $(a+1)^L 2^{Qa}$ choices.

### One mixer

Suppose some prefix of the table already has order $p$. Mark $a$ of its output labels as active. Introduce input axes of sizes $L,Q$, both dyadic. In these axes only the chosen $cL,cQ$ input positions are live. Use zero extension. For fixed additional suffix indices, suppose that the vector on the $p$ old labels at each live $(l,q)$ has squared norm $H_0$. Write $W$ for its **total** squared norm on active labels over all $(l,q)$, with no restriction on how this is distributed.

Apply normalized Walsh on $q$ to output label $v$, at fixed $l$ and old label. Permute the active prefix labels by $\pi_{v,l}$ from (3), leaving inactive labels alone. Apply normalized Walsh on $l$ for each resulting $v$ and label. At exit keep all new output positions above the old active labels. Their total squared norm remains $W$. Except for coefficients carrying total squared mass at most
$$
             3\delta W+ 2K_Q^2\epsilon LcQ H_0,                            \tag{4}
$$
their squared magnitudes are at most
$$
                       2K_Q^2 K_L^2 W/(aQL).                            \tag{5}
$$
In fact put $w_{l,j}$ equal to the squared input norm along $q$ at active label $j$. Let $s_{v,i}$ be the squared norm along $l$ after the permutation. We have $\sum_j w_{l,j}\le cQ H_0$ at fixed $l$. Apply (3) with this upper bound. By (2) and (3) on any set $T$ of these lines,
$$
             s(T)\le\delta W + K_Q^2 (|T|W/(aQ)+\epsilon LcQ H_0).
$$
Taking $T$ where $s_{v,i}>2K_Q^2 W/(aQ)$ shows that its mass is at most twice the terms independent of $|T|$. On the remaining lines (2) for the second Walsh transform proves (4) and (5).

This is a valid part of a raw Hadamard construction. The old normalized prefix transform may depend on $l,q$ and all untouched suffix indices. For specified input and output labels of the enlarged prefix, $l,q,v$ are fixed. The old output label is obtained by just one inverse permutation. Hence the new entry is a product of one old entry and two normalized Walsh signs. Its magnitude is $1/\sqrt{pLQ}$, and orthogonality holds by composition. The formulas for the live input concern the requested vector only. The full transform has all of its columns.

## A table carrying successive private tests

By enlarging row sets it suffices to handle $|R_h|=\rho n$. Put $M=\log_2 n$, $k=\lceil\log_2 M\rceil$ and
$$
           \beta=\xi/256,\qquad \delta=\beta/100,\qquad
           \theta=\xi/16.
$$
Use $c$ from (2), and take a positive dyadic $\rho$ so small that $\theta c^2/(b\rho)>16$. At every new private step, attach a new axis of size $bn$ to the current prefix, using a fresh independent tuple of $b$ unknown private tables in every line. The choice of tuple can depend on all prior output labels and every as-yet untouched suffix index, exactly as in a controlled direct sum of orthogonal operators. Within each such line use
$$
      [(h,i),(r,j)]\longmapsto W_b[h,r] A_h[i,j]/\sqrt{bn},             \tag{6}
$$
where $W_b$ is raw Walsh. This is orthogonal by summing over $r$ first. The live input columns have $r=0$ only. Thus a word $x$ there has fraction $f(x)$ of its energy in the marked output labels $(h,i)$ with $i\in R_h$. Use zero energy for a zero word. An output prefix is active if the old prefix was active **and** this label is marked. The fraction of active labels drops by the factor $\rho$.

Start with prefix order one, active. Use $k$ private steps and put one mixer after each of the first $k-1$ steps. Always mix the whole current active prefix, separately on each untouched suffix. Inactive complements can simply be left unpermuted. For example choose a common dyadic $Q$ just above $M^{C_0}$ with $C_0$ a sufficiently large fixed constant, $L=pQ$ at prefix order $p$ just before the mixer, and
$$
              \epsilon=\delta c^2 \theta^k/(4K_Q^2).
$$
Then (3) is available throughout. Indeed each private step multiplies the order by $bn$ and each mixer changes $p$ into $p^2 Q^2$. Thus the final order $N$ has $\log_2 N=O(2^k M)=O(M^2)$ for every fixed $C_0$. Since $K_Q=O((\ln M)^3)$ and $\theta^{-k}=M^{O(1)}$, one can take, for instance, $C_0=20+4\lceil\log_2(1/\theta)\rceil$. All $K_L$ are polynomial in $M$ too. This construction uses large orders, but their **logarithms** are polynomial in $\log n$.

Write $H$ for the raw sign Hadamard of order $N$ obtained on clearing the full normalization. As with the mixer, each private step preserves flatness by a unique path per physical entry. One scalar probe needs at most $k$ private signs, one in each step. All public parameters and the route are independent of the answers. Let $J$ be the live input set defined by $r=0$ in each private step and the live sets in all mixers. Its size is $\alpha N$, with
$$
                         \alpha=b^{-k}c^{2(k-1)}.                        \tag{7}
$$
This is at least an inverse polynomial in $M$.

### Put it inside the prescribed pair

Use inner width $t=2N$, with an independent copy $H_g$ of the preceding construction in each outer block $g$. Use as raw inner
$$
                 \begin{pmatrix}H_g&W_N\\ H_g&-W_N\end{pmatrix}.
$$
Permute columns so that the prescribed $N$ disagreements select $J$ and $N-|J|$ public columns. Absorb the input signs of the first flat vector as usual. Half the difference of the two raw responses isolates the disagreements. Averaging the two inner output halves then removes all public columns. At every outer row and inner position the resulting raw magnitude is at most $\lambda\sqrt d$, $\lambda=\sqrt{2\ln(8d)}$. This argument requires only the final peak. Write $z_g$ for the actual returned word restricted to $J$, zero elsewhere. By Parseval in the outer Walsh, at each inner output position $i$,
$$
                   \sum_g |(H_g z_g/\sqrt N)_i|^2\le 2B\lambda^2 .
$$
The final active label count is $\rho^k N$ in each copy and the same labels can be used throughout. The total squared mass $E_k$ on them is at most $2B\lambda^2\rho^k N$. Initially $E_0=B\alpha N$. In particular
$$
                           E_k < \theta^k E_0                            \tag{8}
$$
eventually. Indeed $\lambda^2=O(M^2)$ and $(\theta c^2/(b\rho))^k>16^k$. All intermediate energies below refer to normalized prefixes, with actual signs on $J$. They include all copies.

## The cost at a leaf

Let $P(n)$ be the optimal depth of (1), for the fixed sets, with the constants specified below. On each private tuple separately answer scalar reads by the adversary lowering its remaining optimal depth by at most one per new sign. Each probe of the large raw matrix is answered by reading the private signs in its path. Retain these signs individually. The surviving tuples factor across all lines and all levels, even though the selector itself may only see their products. At a leaf the signs $z_g$ are fixed. Any choice of one surviving tuple in every line still leads to the same leaf. Call a private tuple finished if its survivors have a common permitted answer to (1). Every finished tuple has cost at least $P(n)$ private reads.

Choose completions from the first level to the last. Before step $j$, the input on every live private line is determined entirely by earlier choices. Its $r=0$ part is a vector $x\in\mathbb R^n$. Only use lines with active prefix and live suffix. Let $m_j$ count these lines and $E=E_{j-1}$ denote their total squared energy. The mixers preserve these energies. We maintain $E\ge\theta^{j-1}E_0$. We give two bounds needed to charge entire lines.

* There are at least $B\alpha N\rho^k/n$ lines at every step. Indeed if $p'$ is the prefix order before step $j$, $\alpha'$ the fraction of its live input columns and $F$ the number of live input suffixes after the step, then $m_j=B\rho^{j-1}p'F$ and $E_0=B\alpha' p'nF$.
* For a common $U=M^{O(1)}\ge1$ and each such step,
$$
  \sum_{\text{lines}}\ \sum_{i: |x_i|^2> UE/(m_jn)} |x_i|^2\le 4\delta E. \tag{9}
$$
At the first step the coordinates are signs. Otherwise use (4) and (5) at the preceding mixer. The same $H_0$ is available in all suffixes and blocks, since at each live $l,q$ the whole old prefix has squared norm exactly its number of live inputs by orthogonality. Hence $\sum c^2LQH_0=E_0$, the sum over all mixer suffixes and copies. The second term in (4), summed, is at most $\delta\theta^k E_0/2\le\delta E/2$ by the choice of $\epsilon$. In each suffix $W\le c^2 LQ H_0$. There are $aQL$ active output slots per suffix, and their combined count over suffixes is $m_j n$. Thus (5) is at most $2K_L^2 K_Q^2 E_0/(m_j n)$. One may use $U=1+2\theta^{-k} K_Q^2\max_L K_L^2$.

Discard for the analysis lines of energy less than $E/(4m_j)$, and lines where the tail in (9) exceeds $\beta\|x\|^2$. Their combined mass is at most $(1/4+4\delta/\beta)E$. Each other line has energy at most $UE/(m_j(1-\beta))$ by summing its non-tail entries. If at least $m_j/(10U)$ of all the lines are finished then the desired probe charge already follows. Otherwise even after omitting all finished lines, more than $E/2$ mass remains on good unfinished lines.

On one good unfinished line let $x_0$ set its tail entries to zero. Multiply $x_0$ by $s\sqrt n/\|x\|$ with $s=32/\sqrt\xi$ and round to the nearest odd integers, giving $u$. Thus
$$
  \left\| \frac{u}{s\sqrt n}-\frac{x}{\|x\|}\right\|
       \le \sqrt\beta+1/s < \sqrt\xi/8 .
$$
The non-tail bound and the lower bound on line energy give $\|u\|_\infty\le 2s\sqrt U+1$. Fix $C$ large enough for this to be at most $M^C$ and $H_*=(s+1)^2$ in (1). For specified residues modulo any fixed integer $q\ge2$, take $s=32q/\sqrt{\xi}$. Rounding moves each letter by at most $q/2$ now. Use $2s\sqrt U+q/2$ for the height and $(s+q/2)^2$ for the mean square. The normalized error bound implies the required lower norm by the reverse triangle inequality. This is a legal candidate before the energy test. Since the tuple is unfinished there is a surviving completion with $f(u)>\xi$. The operator stacking $1_{R_h}A_h/\sqrt{bn}$ is a contraction. By the last display and the triangle inequality this completion has $f(x)>\xi/4$.

Make these choices simultaneously, completing all other tuples at this step arbitrarily. Its active mass is now at least $\xi E/8>\theta E$. No later tuple has been used. Unless some step had the stated number of finished lines we obtain a completion violating (8). Consequently, for worst-case pair depth $Q_*(d)$,
$$
               \frac{B\alpha N\rho^k}{10Un}P(n)\le k Q_*(d).
$$
As $d=2BN$, $\log d=M^{O(1)}$ and $kU/(\alpha\rho^k)=M^{O(1)}$, the claimed near-linear necessity follows. The proof has no charged reverse algorithm.

## Proof of the Walsh submatrix fact

Let $W$ be raw Walsh of order $m$, $s_0=\lfloor m/\ln^6(2m)\rfloor$, and $T$ the real Euclidean unit ball restricted to supports of size at most $s_0$. For the columns of $W$ set $f_j(z)=\langle W_{:,j},z\rangle$ and $\|z\|_X=\max_j |f_j(z)|$. The independent fair signs $\varepsilon_j$ satisfy
$$
        \mathbb E\sup_{z\in T}\left|\sum_j\varepsilon_j f_j(z)^2\right|
                       \le C_1 \sqrt{m s_0}\ln^2(2m).                 \tag{10}
$$
Here are details. The process increments are subgaussian of scale at most $2\sqrt m\|z-z'\|_X$, by factoring the difference of squares and $\sum_j f_j(z)^2=m\|z\|^2$. At radius $u\le\sqrt{s_0}$ a net for $T$ in this metric before the factor $2\sqrt m$ has log size at most
$$
    C_2\min\{s_0\ln(2m)+s_0\ln(1+2\sqrt{s_0}/u),
                            s_0\ln^2(2m)/u^2\}.
$$
For the first bound take Euclidean nets at radius $u/\sqrt{s_0}$ on each support, using disjoint half-radius balls for the usual volume estimate. For the second express each $z$ as the expectation of a variable taking values $0,\pm\sqrt{s_0} e_i$, possible by its $\ell_1$ bound. Average $O(s_0\ln(2m)/u^2)$ independent copies. The scalar Hoeffding inequality and union over columns give error at most $u/2$ for some average. Count these averages, moving each retained center into $T$ at cost at most another $u/2$.

Use successive net radii $u=2^{-l}\sqrt{s_0}$, starting at zero as the sole center for $l=0$. Approximate each point on consecutive nets. The increment between approximations has expected maximum absolute value bounded by a constant times $\sqrt m\, u$ times the square root of the log of twice the product of the net sizes, by the subgaussian union bound. Here $u$ is the smaller radius and the two points are within $3u$. Down to $1/m$ there are $O(\ln(2m))$ terms, each $O(\sqrt{ms_0}\ln(2m))$ by the second net bound. Below that use the first bound and sum the geometric tail with its square-root logarithm. Continuity gives (10).

Select columns independently with probability $2c$, with $c$ dyadic and $2c<\delta/2$. The expected supremum over $T$ of the absolute deviation of the selected sum of $f_j(z)^2$ from its mean is at most twice (10). Indeed subtract an independent copy instead of the mean by Jensen, symmetrize the differences by fair signs and use the triangle inequality, or discard coefficients of magnitude zero by conditional Jensen. This is $o(m)$. With positive probability the selected count is at least $cm$ and the supremum is below $\delta m/2$. Retain any $cm$ selected columns. On every row set of size at most $s_0$ the corresponding normalized submatrix has squared operator norm at most $\delta$, by testing its transpose on $T$. The rows exceeding the threshold in (2) number at most $s_0$ by the total squared norm. This proves (2).

## A two-stage calculation and a boundary

At proxy sizes $b=n=2$ take both private tables to be raw Walsh $W_2$ and mark row zero in each. Take two steps of (6) with no mixer and live axes $r=0$ at both steps. On the four live columns put the signs
$$
                          \begin{pmatrix}1&1\\1&-1\end{pmatrix}.
$$
At the first step the two live signs at second-axis label zero give normalized output $(1,0,1,0)$ and those at label one give $(0,1,0,1)$. The active mass is two out of four. At the next step both active inputs are $(1,0)$, each placing half its mass in marked rows. Final active mass is one, the product of the two fractions times four. The letters on the second step are sparse even though all four original signs are present.

The concentration problem can be severe. At any dyadic $n$ with $b=2$, tables $W_n$ and signs $z(j_1,j_2)=W_n[j_2,j_1]$, after the first step every next input is supported at one site. With signs $z(j_1,j_2)=W_n[0,j_1]$ only two of the $2n$ next lines carry any energy at all. This is why the mixers must both disperse a single vector and balance the mass across old labels. The calculation uses neither the asymptotic constants nor any efficiency of the public constructions. A natural next test is whether exact products alone let one deterministically find such a spread direction even for $b=2$.
