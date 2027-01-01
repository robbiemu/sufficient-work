# One squared subtotal on the input's own magnitude band

Here is a sufficient condition for [sharp HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) in **charged work**. The only answer is a loose sign mask. The extra requirement is one inequality invariant under signed row permutations. In the [earlier subtotal](../hs-transcripts/partial-energy.md) the caller specifies a labelled subset and the charged reduction assumes fast products separately. Here the table determines the subset. We obtain both directions and proposal comparisons from the same routine.

At order $D$ write $L_D=\lceil\ln(128D^2)\rceil$. Fix any integer $b\ge1$, $B_D=L_D^b$ and $\eta_D=L_D^{-300(b+1)}$. On a supplied raw sign Hadamard $M$ give $n\le D$ integer inputs $x_i$ and positive integer thresholds $t_i$, all entries and thresholds bounded in magnitude by $D^{32}$. Put
$$
 P_i=\{p:t_i\le |(Mx_i)_p|\le2t_i\}.
$$
Return one common sign word $z$ with $Z_i=M(x_i\odot z)$ satisfying
$$
 \|Z_i\|_\infty\le B_D\|x_i\|_2,\qquad
 \sum_i\sum_{p\in P_i} Z_{ip}^2
 \le (1+\eta_D)\sum_i |P_i|\|x_i\|_2^2.                         \tag{1}
$$
The selection of rows is **before** signing and the energy test is **after** signing. The right side without slack is the expectation for fair signs. Thus Markov and the sign tail bound $2nD\,e^{-B_D^2/2}<\eta_D/(1+\eta_D)$ give existence for all sufficiently large orders, including the case of zero energy.

**Claim.** A deterministic $\widetilde O(nD)$ algorithm for (1), including setup and scalar access, gives deterministic $\widetilde O(md)$ sharp signing on all real banks in the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement). Dyadic orders alone suffice for the dyadic conclusion. No entry of the original table is needed outside simulations of (1) in the large-width, small-bank case. We do not have the algorithm for (1).

## Two uses of the band

Let $A$ be the original raw table of order $d$, $L=L_d$, $U=L^{b+1}$. Use orders $D=d$ and $D=rd$, where $r$ is the least power of two at least $U^{10}$. Eventually $B_D\le U$ and $\eta_D\le U^{-300}$. A public integer vector $a$ of $\ell_1$ norm at most $4d^4$ specifies the unknown set
$$
                 P(a)=\{p:A_{p0}(Aa)_p\ge0\}.
$$
Use coefficients $d^{-3}\le\gamma\le d^{12}$. All roundings below use nearest integers and polynomial ranges.

### Comparing sums without obtaining them

Given terms $(a,\gamma,s)$ with $s=\pm1$, put $H=\sum s\gamma |P(a)|$, $H_*=\sum\gamma |P(a)|$. One call produces a bit $e=\pm1$ with
$$
                            eH\le U^{-250}H_* .                   \tag{2}
$$
For each term include two inputs, indexed by $\rho=\pm1$. Put $c_+=2,c_-=6$ and $\tau=\operatorname{round}(d^{10}\sqrt{\gamma/c_s})$. Use coordinates zero and one. The pairs of input and threshold are
$$
 \begin{array}{c|cc}
 s& x&t\\ \hline
 +&\tau(e_0+\rho e_1)+a&2\tau\\
 -&\tau(3e_0-\rho e_1)-a&\tau .
 \end{array}
$$
Only rows with $A_{p0}A_{p1}=\rho$ can be in the band. On these rows the magnitude is $2\tau+s A_{p0}(Aa)_p$, exactly testing $P(a)$ at the lower or upper edge. This uses $\|a\|_1=o(\tau)$. On a selected row the signed square minus $\|x\|^2$ is
$$
          d^{20}\gamma\big(s z_0 z_1+O(d^{-4})\big).
$$
Indeed the leading cross term is $s c_s\tau^2 z_0z_1$ and the error from either use of $a$ is $O(\tau\|a\|_1)$. Also $\|x\|^2=O(d^{20}\gamma)$. Subtract the baseline in (1) and take $e=z_0z_1$. No row counts are read.

### A short list with a mean energy guarantee

Given terms $(a,\gamma,f)$ with real $\|f\|\le1$, one call produces $r$ sign words $z_\ell$ on $d$ coordinates. Write $Y_{\ell p}(f)=(A(f\odot z_\ell))_p$. We obtain
$$
 \begin{aligned}
 |Y_{\ell p}(f)|&\le U^7\|f\|+d^{-5},\\
 \sum_{(a,\gamma,f)}\gamma\sum_{p\in P(a)}
      \big(\operatorname{avg}_\ell Y_{\ell p}(f)^2-\|f\|^2\big)
 &\le\sum_{(a,\gamma,f)}\gamma |P(a)|\big(4U^{-8}\|f\|^2+d^{-5}\big).
 \end{aligned}                                                    \tag{3}
$$
One may add arbitrary tests for the first line alone.

Use $M=W_r\otimes A$ with raw Walsh $W_r$ and $t=d^5$. For one term put $q=\operatorname{round}(d^{10}\sqrt\gamma\,f)$ entrywise. In copy $\ell$ use
$$
              x_\ell=16t q+3t e_0+1_{\ell=0}(t e_0+a).
$$
For the extra tests use $\gamma=1$ and omit the last summand. At outer frequency zero the magnitude is at least $3rt-2t>2t$ by integrality. At every other frequency membership is exactly $p\in P(a)$, or always false for extra tests.

Divide this input by $K=16t d^{10}\sqrt\gamma$ for the analysis. Every copy differs from $f$ by at most $d^{-7}$ in $\ell_1$. Split the returned word by copies. The normalized signed output at frequency $h$ differs from
$Q_{hp}=\sum_\ell W_r[h,\ell]Y_{\ell p}(f)$ by at most $rd^{-7}$. Thus $|Q_{hp}|\le U\sqrt r\|f\|+d^{-6}$ by (1), proving the first line by Walsh inversion. For each selected $p$, the sum of normalized signed squares over $h\ne0$ is at least
$$
       r^2\operatorname{avg}_\ell Y_{\ell p}(f)^2
                   -2U^2r\|f\|^2-d^{-5}/4
$$
by Parseval, subtracting just $Q_{0p}^2$ and allowing the rounding errors. The baseline over these frequencies is at most $r^2(\|f\|^2+3d^{-7})$. In (1) the factors $K^2$ are proportional to $\gamma$. Division by the common factor and $r^2$ proves (3). Both constructions fit the integer bounds.

## Scores of the relative walk

Use the [relative walk](../hs-transcripts/converse.md#spending-the-products) with normalized inputs $u_i$ or zero, $m\le d$, $\lambda=\sqrt{2\ln(4md)}$, $C=\lceil e^4\lambda\rceil$, $t_{ij}=\tanh(\lambda u_{ij})$ for $|\lambda u_{ij}|<2$ and zero otherwise. At position $s$ in the open cube use
$$
 W_{ip\sigma}=\prod_j(1+\sigma A_{pj}t_{ij}s_j),\qquad
 F=\frac1{2md}\sum W_{ip\sigma}
   =\frac1{md}\sum_{ip} w_{ip},\qquad
 w_{ip}=c_i\cosh((Ay_i)_p)
$$
where $y_{ij}=\operatorname{atanh}(t_{ij}s_j)$ and $c_i=\prod_j\sqrt{1-t_{ij}^2s_j^2}$. Thus $|y_{ij}|\le2$ and $1\ge c_i\ge e^{-\lambda^2/2}=1/(4md)$ by the cosh bound. Whenever $F\le2$ all arguments have magnitude below $10\ln d$ eventually.

For such a state, approximate each weight by a positive sum of terms $\gamma 1_{P(a)}(p)$ to relative error $O(U^{-240})$. Round $d^3 y_i$ to integers $Y$. Round $|(AY)_p|/d^3$ down to mesh $\Delta=U^{-240}$ in the cosh, changing the argument magnitude by at most $\Delta+d^{-2}$. Use the constant $c_i$ and successive differences of $c_i\cosh(j\Delta)$ up to $\lceil 11\ln(d)/\Delta\rceil$. For each positive $j$ use both signs in
$$
             a=\pm Y-\lceil d^3 j\Delta\rceil e_0 .
$$
The two sets are disjoint and together test that level. The log of cosh is 1-Lipschitz. The bounds on $a,\gamma$ hold, using $\cosh\Delta-1\ge\Delta^2/2$. A constant uses $a=0$.

Consequently (2) compares any two such scores plus public nonnegative terms $J$ with $F+J\le2$, up to additive $O(U^{-240})$. Represent $mdJ$ using one constant of weight $mJ$, omitting it if smaller than $d^{-3}$. For the first score minus the second, keep the first if $e=+1$ and the second otherwise. The total unsigned mass divided by $md$ is bounded. Only the descriptions of the terms are constructed, never their memberships.

## Controlling the affine offsets

At the current state put $\delta_j=1-s_j^2$. The relative derivative divided by $C$ is
$$
 a_{ip\sigma,j}=\frac{\sigma A_{pj}t_{ij}\delta_j}{C(1+\sigma A_{pj}t_{ij}s_j)}
    =u'_{ij}+\sigma A_{pj}v_{ij},\qquad
 v_{ij}=\frac{t_{ij}\delta_j}{C(1-t_{ij}^2s_j^2)},\quad
 u'_{ij}=-t_{ij}s_j v_{ij}.
$$
We have $|u'_{ij}|+|v_{ij}|\le |u_{ij}|$ using $1-\tanh 2\ge e^{-4}$, so $\|u'_i\|_1\le\lambda$ by $|t_{ij}|\le\lambda |u_{ij}|$.

Choose a prime $q$ between $\lceil U^{24}\log_2 d\rceil$ and twice that number by Bertrand's postulate and trial division, so $q\le U^{26}$. Use $q$ partitions into $q$ bins by evaluating the binary digits of the position as polynomial coefficients at each field element. Two positions collide on at most a $U^{-24}$ fraction by the root bound. This adapts the [partition argument](../hs-transcripts/motion.md#ordinary-loose-selection).

For each partition and each bin $G$, run (3) on all the weight terms above, with $f=v_i1_G$ for label $i$. Add loose tests on the same vectors with one position $j$ removed whenever $|v_{ij}|>U^{-12}$, at most $U^{24}$ extra per label. Take all directions $w=\sqrt q\,1_G z_\ell$ with uniform averaging over partitions, bins and words. Then
$$
 \operatorname{avg} w_j^2=1,\quad
 |w_j|,\ |C a_{ip\sigma}^\top w|\le U^{23},\qquad
 \mathbb E_{ip\sigma\sim W}\operatorname{avg}
       [(a_{ip\sigma}^\top w)^2-\|a_{ip\sigma}\|^2]\le c_*U^{-4}.       \tag{4}
$$
Here $c_*$ is an absolute constant. The weights in the expectation are normalized by their total. The peak follows from (3) and $\|u'_i\|_1\le\lambda$. For the excess, averaging over bins cancels the factor $q$ in each square. For the pure $v_i$ part sum (3) over bins and use $\sum_G\|v_i1_G\|^2\le1$. This costs $4U^{-8}+qd^{-5}$ with the approximate weights. Restoring the true weights costs $O(U^{-240} U^{46})$ by the peak bounds. Pairing orientations gives exactly the weights proportional to $w_{ip}$ for this part.

Diagonal terms cancel. For $u'_i$ alone the remaining cost is at most $\lambda^2 U^{-24}$ by collisions. For each $j$ consider the signed projection of $v_i$ on its bin **excluding** $j$. Averaged in absolute value over partitions and words it is at most
$$
                U^7(2U^{-12})+U^{-12}+d^{-5}.
$$
Indeed the expected squared norm excluding $j$ is at most $U^{-24}$ by collisions. For a heavy $j$ use the extra test and Cauchy–Schwarz. For a light $j$ include it in the test, adding at most $U^{-12}$ to the norm, then remove its contribution. Multiplication by $2\|u'_i\|_1$ bounds the mixed terms, proving (4) even for signs chosen separately on every bin.

## Spending the directions

Start at $s=0$. Use $h=U^{-80}$, $T=\lceil128L/h^2\rceil$ and
$$
       J_n=(1-h^2/8)^{-n}\frac1{10d}\sum_j\sqrt{1-s_j^2}.
$$
At step $n$ propose $s'_j=s_j\pm h\delta_j w_j$ for every direction and both signs. These stay interior since $h|w_j|<1/8$. For one oriented test let $c=C a_{ip\sigma}$, $Z=c^\top w$, $R=\sum c_j^2w_j^2$. The multiplier on $W$ is
$$
 \prod_j(1\pm h c_jw_j)
   =1\pm h Z+h^2(Z^2-R)/2+O(h^3U^{69}).
$$
Indeed $|Z|,\sqrt R\le U^{23}$ so expansion of the logarithm has cubic error $O(h^3R^{3/2})$ and exponentiation gives the formula. By (4) the mean growth factor of $F$ is at most $1+O(h^2 L U^{-4}+h^3U^{69})$. For $\phi(x)=\sqrt{1-x^2}$ along a proposed segment $\phi''(x)=-(1-x^2)^{-3/2}\le-1/(2\delta_j^{3/2})$. Thus averaging both signs decreases $\phi(s_j)$ by at least $h^2 w_j^2\phi(s_j)/4$. The mean $J_{n+1}$ is at most $J_n$.

Keep the lowest $F+J_{n+1}$ by successive comparisons (2). Inductively, from current score at most $1.2$ all proposed scores are below two, since both components grow individually by at most $1+o(1)$ by the multiplier and the relative step. There are $2q^2r\le U^{64}$ proposals. Starting at $1.1$, the total comparison loss is $O(TU^{64-240})=o(1)$ and the cumulative growth factor is $1+o(1)$, proving the induction. At the end $\max\delta_j\le (12d)^2 e^{-32L}$. Rounding to nearest signs increases each product by a factor at most $\exp(C\sqrt d\max\delta_j)<1.01$ by the log derivative bound. Hence every final product is below $4md$. For a final sign $s_j$,
$$
 e^{\lambda\sigma A_{pj}u_{ij}s_j}
 \le e^{\lambda^2u_{ij}^2/2}(1+\sigma A_{pj}t_{ij}s_j)
$$
by the cosh bound on retained terms and $x\le x^2/2$ at $|x|\ge2$ otherwise. Multiplication gives the sharp peak $\lambda$ in raw units on each normalized input.

All calls have at most $mU^{244}$ inputs eventually. If this exceeds $d$, or for bounded orders, use the [full scan](../kh-sprint-2026-12-19/h1/scan.md) within budget. Otherwise every simulated entry costs one original sign and polylogarithmic work. All term lists, partitions, explicit arrays and comparisons have $\widetilde O(md)$ total construction and processing cost. There are polylogarithmically many calls. The argument charges the full routine on each call, with no matching of rows or persistence of answers.

## A boundary at higher precision

For example on a row with $A_{p0}=A_{p1}=1$, $\rho=1$ and $(Aa)_p=0$, the two inputs in (2) lie exactly on opposite band edges. The leading excesses are $2\tau^2 z_0z_1$ and $-6\tau^2 z_0z_1$. Moving the marker just below zero removes both. This ability to test a signed comparison would be much stronger at unrestricted precision.

Indeed take arbitrary dyadic order-$t$ tables $P,Q$ for sufficiently large $t$ (scan bounded orders directly). Use $M=(W_4\otimes I_t)\operatorname{diag}(P,Q,W_t,W_t)$, $v_j=2^j$ for $0\le j<t$, $K=2^{t+1}$, $y=(v,-v,K e_0,K e_0)$. Count outputs with $|(My)_p|\ge2K+1$. At outer frequencies where the first two blocks have opposite signs, the public contributions cancel and no row qualifies. The other two frequencies give $(P-Q)v\pm2K\mathbf1$, so the count is positive exactly when $P\ne Q$ by uniqueness of binary sums. Compare this count to $1/2$ by (2), using both signs in $a=\pm y-(2K+1)e_0$ and a negative constant of weight $1/(8t)$. For this extension replace $d^{10}$ in $\tau$ by $K d^{10}$ at $d=4t$, preserving the error estimates with $O(t)$-bit inputs and thresholds. The gap relative to total unsigned mass is at least $1/3$.

Simulating the decision on $P=Q$ must identify that labelled table in probes. Otherwise replace just $Q$ by another survivor, preserving the transcript and reversing the decision. With polynomial magnitudes the same test works for equality of row sums by using $v=\mathbf1$, $K=2t$ and the original scaling. Then the transcript forces only the row-sum vector by this argument, consistent with [product amplification](../h-geometry/amplification.md). Neither argument proves that the bounded problem requires identification or supplies its charged solver.
