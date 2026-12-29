# One exceptional magnitude per public digit

Fix $0<\gamma<1/2$. At large dyadic order $d$, take one unit vector with any prescribed $s\le d/2$ entries of magnitude $b$ and the others of magnitude $a$, where $a,b\ge0$ are distinct. Allow raw peak $\Lambda\ge1$, for example $\sqrt{2\ln(4d)}$ in [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). Put
$$
 R=\min\{|a-b|,\max(a,sb/d)\},
 \qquad\text{with }R=b\text{ if }a=0 .
$$
If $sR/\Lambda\ge d^\gamma$, returning **just a mask** on arbitrary supplied sign Hadamards costs
$$
                 \Omega_\gamma(d\log^2 d/\log\log d)
$$
worst-case deterministic adaptive scalar probes, including setup, with unrestricted computation. Logs are binary except in natural exponentials. All constants are uniform in the levels and their locations. For bounded $b/a$ the scale $R$ is comparable to the gap. In particular the bound holds for $s\ge d^{1/2+\alpha}$ exceptions of magnitude $3$ among ones before normalization at the HS peak, for each fixed $0<\alpha<1/2$, by taking $\gamma=\alpha/2$.

The [quantile bound](levels.md) charges the number of positions in the smaller population. Here a single exceptional value in a long public transform forces a positive fraction of its outputs to survive. Random public row signs preserve enough of these outputs through the private layers. We count varying output slices as in the [support construction](../h-geometry/density.md).

## A public transform with one exception

For all sufficiently large dyadic $W=2N$ and any distinct coprime nonnegative integers $p,q$, there is a raw order-$W$ Hadamard $P$ such that **every** signing of $W-1$ copies of $p$ and one $q$ has at least $\kappa W$ nonzero outputs, for an absolute $\kappa>0$. Opposite parities give odd output everywhere. Suppose both are odd.

Pair the entries, take their sums and differences, then apply two order-$N$ Hadamards $A,B$ respectively. This is a raw Hadamard by scaled orthogonality and the unique route for each entry. Divide the sums and differences by two for the analysis, calling the resulting vectors $u,v$. Ordinary pairs give magnitudes $0,p$ in either order. The exceptional pair gives $(p+q)/2,|p-q|/2$, both nonzero and of opposite parity. Thus $u,v$ have complementary parity vectors $e,\mathbf1-e$.

Reduce the integer matrix $(\mathbf1-A)/2$ modulo two to obtain $C_A$, with $\mathbf1$ here the all-ones matrix. Let $d_A(e)$ be the smaller fraction of zeros or ones in $C_A e$. If $Au$ has fewer than $cN$ nonzeros, then $|e|$ is even and $d_A(e)<c$. Indeed on every zero row $C_A e$ equals $(\sum_j u_j)/2\bmod 2$. Likewise few nonzeros in $Bv$ imply $d_B(e)<c$, since $C_B\mathbf1$ is constant by pairwise row distance $N/2$.

**Counting sparse parity vectors.** Draw $A$ by the [binary tree](../h-geometry/spread.md#enforcing-the-parity-at-every-merge) down to width one. At every merge concatenate the two child rows with both choices of relative sign, matching the rows by an independent uniform permutation. For $1\le k\le c_0 N$, the expected number of even-weight $e$ of weight $k$ with $d_A(e)\le1/8$ is at most
$$
                              (CN/k)^{k/4}.                         \tag{1}
$$
All constants in this step are absolute.

Set $a_0=1/8,\ a_1=1/4,\ \lambda=1/4$. At width $n$ write $d_*=d_A(e)$ for that node and let
$$
 F_n(e)=\mathbf1_{\{|e|\ {\rm even}\}}\,
 \mathbb E[\mathbf1_{\{d_*<a_1\}}\exp(-\lambda n(d_*-a_0)_+)] .
$$
For $n=2l$ with even parent weight, two odd child weights give $d_*=1/2$ because the two output halves are complementary. For two even weights the halves agree. Complement each child binary output if needed to have densities $x\ge y$ in $[0,1/2]$, exchanging the children if necessary. Then $d_*=\min(t,1-t)$ where $t=x+y-2L/l$ and $L$ is the overlap count in a uniform matching.

When $x<a_1$, $t\le1/2$. If $x>a_0$, the conditional expected parent weight is at most
$$
 e^{-2\lambda l(x-a_0)}
 [e^{-2\lambda}(1-x+xe^{4\lambda})]^{yl}
 \le e^{-2\lambda l(x-a_0)}
 \le e^{-\lambda l((x-a_0)_++(y-a_0)_+)}.
$$
Indeed the moment for sampling $yl$ positions without replacement is bounded by the corresponding independent moment. The mean product of a fixed number of distinct positive weights is at most the same power of their arithmetic mean, by repeatedly averaging a largest and smallest weight, which never decreases the mean product. The bracket is at most one for $x\le1/4$. For $x\le a_0$ the product bound is immediate.

When $x\ge a_1$, $\mathbb Et=x+y-2xy\in[a_1,1/2]$. The probability of $d_*<(a_0+a_1)/2$ is at most $2e^{-c_1 n}$ by the same moment comparison and the bounded independent sum tail bound, since $|L-\mathbb EL|$ must exceed $l/32$. Above this threshold the weight is exponentially small. The contribution is zero if one child has empty support, since then $d_*=x$. Otherwise two nonempty even children require total weight at least four. By child independence,
$$
 F_n(e)\le F_l(e_1)F_l(e_2)+C_1e^{-c_2 n}\mathbf1_{\{|e|\ge4\}} .
$$
For $G_n(z)=\sum_e F_n(e)z^{|e|}$, $G_1=1$ and
$$
 G_n(z)\le G_l(z)^2+C_1 n^4 z^4e^{-c_2n}(1+z)^n .
$$
Since $G_l\ge1$, summing the recurrence for $(\ln G_n)/n$ over dyadic widths gives $\ln G_N(z)\le C_2Nz^4$ for all sufficiently small $z>0$. Taking $z=(k/N)^{1/4}$ proves (1).

Draw $B$ independently in the same way and apply a uniform extra permutation of its columns. For fixed $0<\delta<\min(c_0,1/C,1/2)$, the expected number of even-weight vectors failing both distance tests at weights $1\le k\le\delta N$ is at most
$$
 \sum_{k\le\delta N}(CN/k)^{k/2}/\binom Nk
 \le\sum_{k\le\delta N}(Ck/N)^{k/2}=o(1)
$$
by geometric domination. Complementation handles the other end. For intermediate weights, fix the two trees before this extra permutation. Each of $u,v$ has at most seven possible symbols per site. There are at most $\sum_{j\le cN}\binom Nj7^j$ possible $u$ with $Au$ supported on at most $cN$ sites, since a $j$-dimensional preimage is determined by projection to $j$ pivot coordinates. The same holds for $v$ in its own ordering. The probability of any intermediate complementary parity match is bounded by the square of this count divided by $\binom N{\lfloor\delta N\rfloor}$, exponentially small for $c$ sufficiently small compared with $\delta$. Take $c<1/8$. At $e=0,\mathbf1$, one of the channels has only the nonzero exceptional entry, giving a full output there. Thus some choice works with $\kappa=c/2$.

## Public row signs preserve support

Use $T$ copies of $P$, put $n=WT$ and let $U$ be their block diagonal matrix divided by $\sqrt W$. For this section rescale the unsigned input $m$ so $\|m\|_2^2=n$, with one exceptional position in each copy. Let $x$ run over its signings. For a diagonal $S$ of independent fair signs and **any fixed invertible** $n$-square real $L$, there are absolute $\epsilon,c_3>0$ such that
$$
 \Pr_S[\exists x:\ |\operatorname{supp}LSUx|\le\epsilon n]\le e^{-c_3 n}.       \tag{2}
$$
This holds uniformly for sufficiently large $W$. The threshold on $W$ can be constant.

Fix small $\eta>0$. First suppose $y=Ux$ has all but $\eta n$ squared energy on at most $\eta n$ sites. Write $a_*$ for the rescaled ordinary magnitude. The exceptional inputs alone contribute at most one in absolute value per output site because each exceptional magnitude is at most $\sqrt W$. Thus $a_*\ge\sqrt{1-\eta}-\sqrt\eta\ge1/2$, by the triangle inequality on the selected sites. The number of these $x$ is at most $2^{(o_{\eta\to0}(1)+1/W)n}$. Indeed, for each site set cover the projected ball of radius $\sqrt n$ by a $\sqrt{\eta n}$-net of size at most $(1+2/\sqrt\eta)^{\eta n}$, using disjoint balls of half the mesh in a maximal packing. Extend the centers by zero. Inputs assigned to one center are within $4\sqrt{\eta n}$ of each other by orthogonality. Their signs can differ on at most $16\eta n$ ordinary sites, with $T$ free exceptional signs. The binomial counts for both site choices give the stated bound. For fixed $x$, $Sy$ is uniform on at least $2^{\kappa n}$ points. Each subspace $L^{-1}\mathbb R^J$ for $|J|\le\epsilon n$ contains at most $2^{\epsilon n}$ of them by pivot projection. A union over $J,x$ suffices for small $\eta$, large $W$ and small $\epsilon$.

For the remaining $x$, cover the sphere of radius $\sqrt n$ inside each such subspace by an $r\sqrt n$-net of size at most $(1+2/r)^{\epsilon n}$. If $Sy$ is within $r\sqrt n$ of a net point $z$, then
$$
       f=\langle m,|U^\top S z|\rangle\ge (1-r)n .
$$
For $r<\sqrt\eta/2$, the coordinates $|z_j|\le M=2/\sqrt\eta$ carry at least $\eta n/4$ squared energy, since the other coordinates occupy at most $\eta n$ sites. Fix such a $z$ and expose the signs of those other coordinates, giving a deterministic contribution $u$ to $X=U^\top S z$ with $\|u\|_2^2\le n$.

Within each copy, $X_i=u_i+\sum_j c_{ij}S_{jj}$ has remaining variance $v=W^{-1}\sum_{\rm small}z_j^2$ common to the copy and at most $M^2$, with $|c_{ij}|\le M/\sqrt W$. A fraction bounded below in terms of $\eta$ of all coordinates are ordinary with $v\ge\eta/8$ and $|u_i|\le C_\eta$. This follows from average variance at least $\eta/4$, discarding the $1/W$ exceptional fraction and then using the norm bound on $u$. On these coordinates
$$
 \operatorname{Var}(X_i^2)=4u_i^2v+2v^2-2\sum_j c_{ij}^4\ge v^2
$$
for large $W$. Sixth moments are bounded in terms of $\eta$ by expansion, since the centered sixth moment is at most $15v^3$. Also $m_i=a_*\le\sqrt2$. By Cauchy–Schwarz,
$$
 v^4\le(\mathbb E(X_i^2-m_i^2)^2)^2
 \le\mathbb E(|X_i|-m_i)^2\,\mathbb E(|X_i|+m_i)^6 .
$$
Consequently $2\mathbb Ef=2n-\mathbb E\||X|-m\|_2^2\le(2-c_\eta)n$ for some $c_\eta>0$.

For clarity, $f$ is a maximum of affine forms in the remaining signs, each with coefficient norm at most $M\sqrt n$ by orthogonality. Using a maximizing form at each point gives $\sum_j(f-f^{(j)})_+^2\le4M^2n$, where the superscript flips one sign. For natural entropy $\operatorname{Ent}(Y)=\mathbb E(Y\ln Y)-\mathbb EY\ln\mathbb EY$, tensorization gives $\operatorname{Ent}(Y)\le\sum_j\mathbb E\operatorname{Ent}_j(Y)$ by the relative entropy chain rule against product measure and conditioning on all other signs. On a single pair $f=a'\ge b'$ the conditional entropy of $e^{tf}$ for $t>0$ is at most $t(e^{ta'}-e^{tb'})(a'-b')/4$ by Jensen. Thus $\operatorname{Ent}(e^{tf})\le 2t^2 M^2n\mathbb Ee^{tf}$. Integrating the derivative of $(\ln\mathbb Ee^{tf})/t$ and optimizing yields
$$
                \Pr[f-\mathbb Ef\ge u_0]\le e^{-u_0^2/(8M^2n)} .
$$
Choose $r$ small compared with $c_\eta$ and then $\epsilon$ small enough to absorb both net and support counts. This proves (2).

## Exact products on most slices

Take $T=2^{8D}$, $h=2^{7D}$, with $D\to\infty$, $\log W\le C_0 D$ for a fixed $C_0$, and $p,q\le 2WT$. Return to **raw** integer inputs and transforms. After the $T$ public copies and public row signs use a separate independent [signed binary transform](matched.md) of order $T$ at each public output index $w$, acting across the copies. The resulting order-$n$ sign Hadamard has entries
$$
              A_w[i,j]\,S_{w,j} P[w,v]
$$
at row $(w,i)$ and column $(j,v)$, with $S_{w,j}$ the corresponding diagonal sign. Each probe costs one private entry. Apply (2) to every collective prefix of the $D$ binary layers across these $W$ transforms, including the empty prefix. Averaging fixes public signs for which, with probability $1-o(1)$ over the independent private wirings, **every signing** has at least $\epsilon n$ nonzeros at every prefix.

We show that for some $\zeta>0$ depending only on $C_0$, returning signs and exact products on any chosen $(1-\zeta)W$ or more whole slices $w$, including their indices, costs $\Omega_{C_0}(nD^2/\log D)$ deterministic probes. The public width could make the integer alphabet too large for the [two-magnitude entropy proof](two-values.md). Instead take a sufficiently large constant number, depending only on $C_0$, of distinct primes in $[2^{D/2},2^D]$. There are enough since $\binom{l}{l/2}\ge 2^l/(l+1)$ and each prime power dividing this binomial is at most $l$ by the factorial valuation formula, with $l=2^D$. Every nonzero prefix integer has magnitude at most $2WT\cdot W2^D$, hence vanishes modulo at most half the chosen primes by the product bound. At every prefix the average nonzero fraction over primes is at least $\epsilon/2$.

For each prime $l$ use the [symmetric line laws and matched pair divergence](path-spread.md#entropy-in-the-moving-labels) modulo $l$. The same gain as in [the real argument](two-values.md#an-entropy-gain-on-the-real-line) is at least $\nu-2I$ if one input has nonzero mass at least $\delta=\epsilon/4$ and either input has entropy below $(\log l)/2$. Here $I$ is the pair mutual information, $\nu>0$ depends only on $\delta$, and $\epsilon$ may be decreased to be below $1/8$. Indeed, if all three mutual informations there are small, choose the good set of mass at least $1-\delta/4$ and translate errors at most $1/100$. The same difference-set argument gives a subgroup containing $2x$ for some $x\ne0$ since both $x,-x$ lie in the good set. This subgroup is the entire prime group. Both marginals change by at most $6/100$ in total variation under any translate. Averaging translates and using the [entropy continuity bound](../h-geometry/spread.md#an-entropy-gain-from-one-odd-input) contradicts the low entropy. The basic gain bound $-I$ always holds.

Write $H_i$ for the symmetric line entropy averaged over lines and primes before layer $i$, and $J_i$ for the corresponding average of pair divergences. For each fixed prime and signing, [(2) of the line argument](path-spread.md#entropy-in-the-moving-labels) bounds the exponential moment of $(n/2)$ times the sum of that prime's average divergences, in base two, by
$$
                  2^{O(Dn\,2^{2D}\log(h+1)/h)}=2^{o(n)} .
$$
Markov and a union over primes and at most $2^n$ signings show $\sum_i J_i\le 6$ simultaneously with probability $1-o(1)$. Each output has mutual information cost at most its pair divergence by common sign symmetrization as in that proof. On the joint good event at least a $\delta$ fraction of prime and pair choices have a qualifying nonzero input. If $H_i<\delta D/8$, fewer than a $\delta/2$ fraction have both entropies at least $(\log l)/2\ge D/4$. Thus
$$
 H_{i+1}\ge H_i+\delta\nu/2-2J_i
 \quad\text{below this threshold},\qquad H_{i+1}\ge H_i-J_i\quad\text{always}.
$$
For $i\ge D/2$, either the threshold was reached and the subsequent loss is at most six, or summing the stronger gains already gives $\Omega(D)$. The average empirical entropy of the exact values is at least $H_i-1$.

Apply the [signed two-draw bound (1)](path-spread.md#reading-the-two-draw-bound-with-empirical-entropy) with total size $n$, $\log h=7D$ and window length $\lceil4\log D\rceil$. As in [the joint version](two-values.md#from-the-gain-to-probes), each probe concerns one private route, the transcript fixes the chosen inputs, and [the conditional tails](spine.md#cost-of-requiring-common-values) factor across copies too. On any positive-probability event $E$ of good wirings and correct full returns within $Q$ probes, with $B=\log(1/\Pr(E))$ in the original law, it gives
$$
 \Omega(D)\le O\left(\log^2 D+
           \frac{\log D\,(Q+B)}{nD}+\frac{DQ}{D^4 n}+\frac Bn\right).
$$
Hence $Q\ge c nD^2/\log D$ or $B\ge c nD$ for some $c>0$. An always-correct partial reporter can guess the missing coordinates independently uniformly among integers in $[-2n^2,2n^2]$. Some fixed guess tape yields full success on good wirings with probability at least $(1-o(1))(4n^2+1)^{-\zeta n}$. Taking $\zeta$ sufficiently small depending only on $C_0$ rules out the second alternative for its worst-case probe cap.

## Returning only a mask

Take $W$ the smallest dyadic integer at least $\max(W_0,d/s)$ with $W_0$ the absolute threshold above. Put $D=\lfloor\gamma\log d/32\rfloor$, $T=2^{8D}$, $n=WT$ and $L=d/n$. Then $\log W=O_\gamma(D)$ and $L=\Theta(s/T)$ is an even dyadic integer for large $d$, since $R\le 2$ and $s\ge d^\gamma/2$. Use $L/2$ independent hard blocks and $L/2$ public Walsh blocks, mixing outputs along each inner row by the public outer Walsh $W_L$. Each hard block gets one exception per public digit. These require $d/(2W)\le s$ exceptions, and the remainder fit in the public blocks. A public column permutation realizes the prescribed positions. Input signs can be absorbed in the mask.

For $a>0$ put $\rho=\min(|a-b|,\max(a,b/W))$, which is at least a fixed positive multiple of $R$ since $W=O(d/s)$. As in [the replacement argument](levels.md#replacing-a-pair-of-real-levels), choose distinct coprime nonnegative $p,q\le 2WT$ so that
$$
 |ka+\ell b|\le \rho/(8T),\qquad |k|\le2WT,\quad |\ell|\le2T
 \quad\Longrightarrow\quad kp+\ell q=0
$$
for integer coefficients. Two independent close relations would imply $a\le\rho/2$ and $b\le W\rho/2$ by elimination, impossible. Any nonzero such relation has $k\ell\le0$ and $|k|\ne|\ell|$ by the gap. Reduce $(|\ell|,|k|)$ by its gcd, or take $(1,0)$ if none exists. For $a=0$ take $\rho=b$ and $(p,q)=(0,1)$. Thus differing replacement responses in any row imply true separation greater than $\rho/(8T)$, using the numbers of ordinary and exceptional positions in a block.

Use the [remaining-depth adversary](../h-geometry/amplification.md#the-direct-sum) independently in each hard block for the partial task on these replacements. Each probe reads at most one private entry up to public signs. For each query some answer reduces optimal remaining depth by at most one. The surviving choices are a Cartesian product. At a successful leaf fix the returned signs. Every block still at positive depth has more than $\zeta W$ slices with some varying replacement coordinate, since otherwise the fixed products and these signs solve the partial task. At each inner row the true ranges over blocks add at outer row zero, so their sum is at most $2\Lambda$. Summing over all $WT$ inner rows bounds the number of positive-depth blocks by
$$
                    \frac{16T^2\Lambda}{\zeta\rho}=o(L)
$$
since $T^3\Lambda/(sR)\le d^{-\gamma/4}$. Charging the remaining hard blocks proves the claim.

**Example and boundary.** For $p=1,q=3$, the exceptional pair gives $(|u_j|,|v_j|)=(2,1)$ or $(1,2)$. Thus even at a constant parity vector one channel has a lone nonzero. At equal levels it can vanish entirely, and copying a row gives a one-site product. A Walsh public digit alone can also fail for unequal levels. On a square Walsh group with complementary half-dimensional subspaces $F,G$, the input $1-2\,1_F-2\,1_G$ has magnitude three only at zero and its transform is supported on $F^\perp\cup G^\perp$, of size $2\sqrt W-1$. The proof gives an existence construction in scalar probes. It leaves near-linear time in HS open, and for unbounded $b/a$ with $a>0$ it can lose part of the magnitude gap.
