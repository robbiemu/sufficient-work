# A smaller radius that defeats all masks at the Walsh center

Let $d=2^k$, $W[x,y]=(-1)^{x\cdot y}$, and $\lambda=\sqrt{2\log(4d)}$. For a single dense input $x_{\rm in}=\mathbf 1$, the [H1 inequality](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) on a sign Hadamard $B$ is $\|Bs\|_\infty\le\lambda\sqrt d$. The [earlier coset bound](majority.md) exhibited a neighborhood of $W$ of radius $O(d\log d)$ with no common successful mask and a sufficient radius $\Omega(d\sqrt{\log d})$. Here distance counts changed entries.

**Claim.** For all sufficiently large $k$, no mask works throughout the radius $O(d k^{33/50})$ about $W$, even if every alternative is obtained by switching disjoint sets of columns on suitable cosets of rows. More explicitly, for every mask $s$ there is such a $B$ with distance at most $C d k^{33/50}$ and $\|Bs\|_\infty>\lambda\sqrt d$ for an absolute $C$. The bound improves to $O(d\sqrt k)$ for the explicit flat mask below. For this mask the latter order is sharp by the perturbation inequality in [the same note](majority.md#a-sufficient-condition-using-a-single-candidate).

The changes can depend on $s$. This limits a certificate based only on distance to a center. It imposes no requirement to agree with an actual probe transcript. Such a neighborhood has a near-linear adaptive identification tree by the [cofactor bound](cofactors.md) with unrestricted internal work. This is **not** a lower bound for unrestricted H1.

## Paying once per affine piece

For a nonempty affine column space $C$ define
$$
b_C(x)=d^{-1/2}\sum_{y\in C}s_y(-1)^{x\cdot y}.
$$
Suppose there are disjoint such spaces $C_i$ and labels $x_i$ with $\sum_i |b_{C_i}(x_i)|>\lambda$. We can make row zero agree with any chosen signed character $\pm W[x_i,:]$ on each $C_i$ at a cost of at most $d$ changes per space.

Indeed the columns of $C_i$ on which that character is negative form the empty set or an affine space $y_i+U_i$. In the latter case negate $W$ on the rectangle $U_i^\perp\times(y_i+U_i)$. This costs exactly $d$. For rows on different sides of $U_i^\perp$, their product is a character with zero sum on the chosen column space. Rows on the same side keep their products there. Changes on disjoint column sets add, even when the row sets overlap. Thus the resulting matrix is Hadamard. Choose each sign so that every contribution to row zero aligns with the residual from columns outside all chosen $C_i$. This gives a strict violation. An empty rectangle costs nothing.

## Splitting one piece

Assume the original mask passes at $W$, or just return $W$. Then $|b_C(x)|\le\lambda$ for every affine $C$. To see this, its indicator is the average of the characters in the annihilator of its direction, with the appropriate translation signs. Thus $b_C$ is an average of signed translates of $b_{\rm all}$.

At a current piece write $b=\pm b_C$ with either one fixed orientation. Suppose a fraction $\alpha>0$ of the $d$ labels, forming a set $S$, satisfy $b(x)\ge\tau>0$. Choose $0<\epsilon<1$ and assume
$$
\frac{1}{\alpha\sqrt d}\le\frac{\epsilon\tau}{2},\qquad
p=\frac{\epsilon\tau}{4\lambda}.
$$
There is a proper partition of $C$ by one parity $v\cdot y$, giving two children with the following guarantees in the same orientation.

| Child | Threshold | Fraction of all labels reaching it |
| --- | ---: | ---: |
| $v\cdot y=0$ | $\tau$ | at least $\alpha^2 p/4$ |
| $v\cdot y=1$ | $(1-\epsilon)\tau/2$ | at least $\alpha p/2$ |

For a proof, choose $X,Y,Z$ independently uniform on $S$. With the uniform-measure Fourier convention, $\|\widehat b\|_\infty\le1/\sqrt d$, since the Fourier coefficients of $b$ are the signed mask restricted to $C$ divided by $\sqrt d$. For $f=1_S/\alpha$, we have $\|\widehat f\|_\infty\le1$ and $\sum\widehat f^2=1/\alpha$. Consequently
$$
|\mathbb E b(X+Y+Z)|
=\left|\sum_u\widehat b(u)\widehat f(u)^3\right|
\le\frac1{\alpha\sqrt d}.
$$
Since $b\ge-\lambda$ this implies $\Pr[b(X+Y+Z)\le\epsilon\tau]\ge p$. Thus with probability at least $p/2$ over $v=X+Y$, a fraction at least $p/2$ of $Z\in S$ have $b(Z+v)\le\epsilon\tau$. Meanwhile
$$
\Pr[X+Y=v]=\frac{|S\cap(S+v)|}{\alpha^2 d^2}.
$$
Summing over at most $d$ labels, the probability of $|S\cap(S+v)|<\alpha^2 dp/4$ is at most $p/4$. Take a $v$ satisfying both desired conditions. The two children have spectra $(b(x)+b(x+v))/2$ and $(b(x)-b(x+v))/2$. Their displayed thresholds follow on the overlap and on the low-translate set, respectively. Both are nonempty because both thresholds are positive.

## How many pieces can keep a large sum?

Initially $\mathbb E b_{\rm all}^2=1$. At threshold $1/2$ one orientation has density at least $1/(4\lambda^2)$ by the peak assumption. Take all logarithms in the following parameter definitions to base two and set
$$
h=\lfloor\log_2 k-4\log_2\log_2 k\rfloor,\quad
j=\lfloor 4h/25\rfloor,\quad \epsilon=1/\log_2 k .
$$
Use the splitting lemma recursively along all paths of length $h+j$ containing exactly $h$ zero bits and $j$ one bits, splitting only at their proper prefixes. These are disjoint pieces. Each zero bit keeps the threshold and may square the density. Each one bit costs a factor $(1-\epsilon)/2$ in the threshold but **does not square the density**.

At every such prefix the threshold is at least $\tau_*=\tfrac12((1-\epsilon)/2)^j=\Omega(2^{-j})$. Thus $\log_2(4/p)=O(\log k)$, and the recurrence for the upper bound on $\log_2(1/\alpha)$ multiplies by at most two on the $h$ zero steps, by one on the others and adds $O(\log k)$ per step. Including the initial density,
$$
\log_2(1/\alpha)\le 2^h O((h+j+1)\log k)=o(k).
$$
This proves the splitting hypothesis at each step by induction, since $\sqrt d=2^{k/2}$ and $1/(\epsilon\tau_*)$ is polynomial in $k$.

The number of terminal pieces is $\binom{h+j}{j}=k^{a+o(1)}$ where
$$
a=(1+4/25)\log_2(1+4/25)-(4/25)\log_2(4/25)>0.67 .
$$
For example, the binomial probability at its mode $j$ with parameter $j/(h+j)$ lies between $1/(h+j+1)$ and one. Taking logarithms gives this estimate. Only $\lfloor\lambda/\tau_*\rfloor+1=O(k^{1/2+4/25})$ of these pieces are needed. Since $1/2+4/25=33/50<0.67$, the construction in the first section proves the claim.

## A sharp example

Take even $k=2a$ and $s(y,z)=(-1)^{y\cdot z}$ on two $a$-bit strings. Summation over $z$ gives a flat Walsh spectrum of magnitude $\sqrt d$. Partition the columns by the first $\ell$ bits of $y$, with $2^\ell>\lambda$ the smallest such power and $\ell\le a$. On the part indexed by $u$, let $w_u$ be $u$ padded with zeros to length $a$. Use label $(0,w_u)$. Summing over $z$ selects just $y=w_u$, so this part alone gives normalized correlation one. These $2^\ell$ pieces suffice. The same construction survives signed character modulation and invertible binary coordinate changes. A general flat mask need not have this displayed form.

At $d=256$ there are four pieces with $\ell=2$, and the zero piece requires no change. The other three flips cost $3d$ and raise the magnitude from 16 to 64, exceeding $\sqrt{512\log 1024}$. The general perturbation inequality alone leaves open two changes of cost $d$.

Run `python3 -B partition_check.py` here. This checks all row distances in the order-256 example. At order 1,024 with $\epsilon=\tau=1/2$ and the conservative bound 5 in place of $\lambda$, the replay checks the triple average, weighted overlap, threshold tests and the two direct parity restrictions. All 1,023 nonzero parities qualify in each of five full-space cases. There are 510 qualifying parities on a specified half. The asymptotic recursion uses the proof above.
