# Decoding one bank in near-linear work without row labels

Take the two [public templates and shifts](invariant.md), with arbitrary unknown row permutations and row signs. At $d=L^3$ for sufficiently large dyadic $L$, a polylogarithmic bank lets a deterministic decoder distinguish the templates from the **unhalved test flags alone** in $\widetilde O(md)$ exact-real work. This allows $\lfloor N^{1-\epsilon}\rfloor$ additional flag errors for any fixed $0<\epsilon<1$. One public mask can be fixed to pass on the first template and fail on the second. The bank and mask are existential. The decoder uses no table reads. This does not produce a reply or solve unrestricted HS.

Fix the packet loss exponent $c\ge1$. The row labels within each shift group stay aligned across its inputs. There need be no alignment between groups. Here is a construction using diffuse inputs. Additional bank vectors implement [cancellation comparisons](ratios.md) between two outputs at the same physical row. Each row then has a list of relative magnitudes. Sorting rounded lists suffices.

## Inputs and the initial call

Write $A$ for ordinary Walsh, $B$ for Walsh on $(x+yz,y,z)$ and $\chi$ for a public shift character on $x$, including the identity. Use raw sign matrices. Let
$$
 t=\operatorname{pow2ceil}((\ln d)^{18+2\lceil c\rceil}),\qquad
 q=1/\operatorname{pow2ceil}((\ln d)^{100+20\lceil c\rceil}).
$$
Choose $t$ independent uniform sign words $S_l$. For each $\chi$ include the following vectors, each divided by its Euclidean norm.
$$
 \chi S_l,\qquad \chi(S_l+\lambda S_r)
       \quad(l\ne r,\ \lambda\in[-1,1]\cap q\mathbb Z).
$$
Products of words are entrywise. Use ordered pairs and pad to a power of two $m$ by repetitions. With probability tending to one all inner products $S_l^\top S_r/d$ for $l\ne r$ are $O(\sqrt{\ln d/d})$ by a sign tail bound. Hence
$D_{lr\lambda}=\|S_l+\lambda S_r\|/\sqrt d$ lies between $1/2$ and $2$. Every normalized entry is at most $4/\sqrt d$ in magnitude.

Use the [initial packet parameters and promised bin](bank.md#the-flat-bank-really-reaches-this-call). In the [walk grid](../hs-cube/lift.md#implementing-the-request-in-the-walk), weights $1/(2md)$ are exact, offsets vanish and each normalized input $z$ gives rounded multipliers
$$
 V_j=(\Lambda/C)z_j+O(\ln d/d^{3/2}),
 \quad \Lambda=\sqrt{2\ln(4md)},\quad C=\lceil e^4\Lambda\rceil .
$$
This follows by expanding $\tanh(\Lambda z_j)$ and including the grid error. In particular $|V_j|\le 1/\sqrt d$ eventually. The Gram is diagonal with entries $\sum_i V_{ij}^2/m\le1/d$ by orthogonality. Both screens keep every site, the score vanishes, and the residual is $fI$. The same sign draw for the promise applies since every test row has norm at most one. The same length argument gives, on every legal reply,
$$
 \sigma=\|v\|/\sqrt d\ge a/\sqrt{32},\quad
 u=v/\|v\|,\quad \|u\|_\infty\le1/\sqrt k,\quad k=da^2/32.
$$
Here $a^2=\Theta((\ln d)^{-9-2c})$ and the [flag parameter](../hs-flags/lift.md#interface-to-the-prior-proof) has $R=\Theta((\ln d)^{10+2c})$. Thus $q=o(\tau)$, $\tau=R^{-6}$, $t\tau R^2=o(1)$ and $1/R=o(a)$.

## Uniform properties used by the decoder

For a supplied raw template $T$, the singleton test values in one row $i$ of one shift are
$$
 Y_l=b\sigma\sum_j T_{ij}\chi_j S_{lj} u_j,\qquad b\sim e^{-4},
$$
with the common rounded flat multiplier $b/\sqrt d$. Let $M_i^\chi=\max_l|Y_l|\le1$. With probability tending to one the following hold simultaneously for every allowed $u$.

1. For $A$ fewer than $d/8$ rows have $M_i^1<b\sigma$.
2. For $B$ choose a shift as in [the covariance bound](invariant.md#a-small-family-of-shifts-that-cannot-all-be-hidden), with absolute correlations at most $1/2$ for all row pairs across the identity and shifted lists. On **every** partial matching of at least $d/3$ pairs between the lists, orient each pair in either order, independently. Some pair has some $l$ with magnitudes above $b\sigma$ at its first endpoint and below $b\sigma/256$ at its second.

The second assertion is the [uniform partial matching estimate](invariant.md#one-bank-and-all-matchings) for these same $t$ signings. For the first use the [same argument](ordering.md#one-bank-for-all-witnesses-and-layouts) on any subset of $d/8$ rows with a smooth nonnegative bump supported on $|x|>1$ of positive normal mean, applied to $Y_l/(b\sigma)$. Normalize by $td$. At fixed direction the mean is bounded below by a positive constant. The same weighted Hamming estimate gives failure probability $\exp(-\Omega(tk))$. Sum over the subsets and a sufficiently fine constant-radius net within the cap. This costs $\exp(O(d))$, absorbed by $tk$, and approximation changes the bump average by at most a constant times the net radius.

## Extracting and sorting the lists

Mark a physical row as bad in the analysis if any designated flag there is corrupted. There are $o(d)$ bad rows under any fixed power saving in the error count. In a good row the pair test differs from
$$
                    (Y_l+\lambda Y_r)/D_{lr\lambda}
$$
by $O(\ln d/\sqrt d)=o(\tau)$ uniformly, by the multiplier expansion and $\|v\|_\infty\le1$. Thus every clear flag offers $|Y_l+\lambda Y_r|\le5\tau$. Conversely if $|Y_l|\le|Y_r|$ some grid point gives a clear flag, by rounding the cancellation ratio and using $|Y_r|\le1$. When both vanish use zero.

Choose the first $r$ that has a clear offer for every $l\ne r$. A maximizer of $|Y_r|$ works on good rows. Write $M=M_i^\chi$. Every chosen $r$ has $|Y_r|\ge M-5\tau$. Output $1$ in position $r$ and $|\lambda|$ for the first clear offer in each other position. Use a zero list if no $r$ works. Whenever $M>0$, on good rows these numbers approximate $|Y_l|/M$ with error at most $10\tau/M$ by the triangle inequality. For example $Y_1=1/4$, $Y_2=-1/2$ gives a clear offer at $1/2$. A common row reversal leaves the cancellation unchanged. Tiny maxima need no accurate reconstruction.

For each nonidentity shift compare its lists with the identity lists. Round each component to its interval index in a grid of width $1/R$. Use half-open bins with common offsets $j/(Rt^2)$ for $0\le j<t^2$. For each offset sort both collections lexicographically and count their multiset intersection, adding the smaller multiplicity for each common list. Declare $A$ if every shift has an offset with intersection at least $d/2$, and $B$ otherwise.

Under $A$ each shift permutes the true absolute lists, since it translates Walsh rows. At least $7d/8-o(d)$ matched pairs have good endpoints and common maximum at least $b\sigma>1/R$. Each coordinate of such a pair differs in the estimated lists by at most $20\tau R$. The fraction of offsets splitting it is at most $20\tau R^2+1/t^2$. Summing over the $t$ coordinates gives $o(1)$. Averaging over offsets proves acceptance for each shift.

Under $B$ take the shift of property 2. An intersection of size $d/2$ would yield at least $d/3$ pairs of good endpoints with equal rounded lists. Orient each pair **from the smaller maximum to the larger**. For the guaranteed high and low coordinates the maxima satisfy $b\sigma<M_1\le M_2\le1$. The true normalized coordinates differ by at least
$$
         b\sigma/M_1-b\sigma/(256M_2)\ge (255/256)b\sigma .
$$
The sum of estimation errors is at most $20\tau/(b\sigma)$, and the grid width is $1/R$. Both are $o(b\sigma)$, a contradiction. The orientation matters because normalization can amplify a small value at a row with a much smaller maximum.

All grids, list dimensions and offset counts are polylogarithmic. Binary search implements interval indices and comparison sorting pays for the entire test in $\widetilde O(md)$ work. No computation of $u$ or row labels is required.

## The public mask and the span

Fix a row $B_b$ with nonzero coefficient of $x$. For every normalized bank input $w$,
$$
          \max_i |\langle A_i S_1 B_b,w\rangle|/\sqrt d=o(1/\ln d)
$$
with probability tending to one. For singleton inputs with $l=1$ the absolute bias is at most $1/L$ by the nonzero $yz$ term. Indeed summation over $z$ in the field labels leaves at most one $y$. For $l\ne1$ the uniform bound is $O(\sqrt{\ln d/d})$ by the sign tail bound conditional on $S_1$. The pair inputs follow by linearity and $D_{lr\lambda}\ge1/2$.

Take $s=S_1 B_b\varepsilon$ with independent signs of mean $2\Lambda/\sqrt d$. Each raw row sum against a normalized input under $A$ has mean $o(1/\Lambda)$ and a centered subgaussian tail with variance proxy one by Hoeffding's inequality. A union bound gives failure probability at most $2md\exp(-\Lambda^2/2+o(1))=1/2+o(1)$. Under $B$ the sum on $S_1/\sqrt d$ at row $b$ has mean $2\Lambda$ and falls to $\Lambda$ or below with probability $o(1)$. Thus a single mask with the claimed behavior can be fixed. Row signs and permutations preserve the peaks.

Finally, the normalized inputs and the actual rounded multiplier rows lie in the span of the singleton sign words. For a pair the unshifted multiplier is an odd function of two signs, hence a linear combination of them, including after symmetric rounding toward zero. Multiplication by the common shift commutes with this operation. The designated normalized singleton rows, omitting repeated inputs from padding and $\lambda=0$, have Gram matrix $I+o(1)$ in operator norm. Distinct shifts of the same signing are orthogonal, and the remaining off-diagonal entries are $O(\sqrt{\ln d/d})$ simultaneously with high probability. The number $r$ of these rows is polylogarithmic. Consequently the projector onto their span has every diagonal entry at most $2r/d$ by the inverse Gram formula.
