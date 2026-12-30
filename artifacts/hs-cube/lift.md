# Linear tests for a scored move

The [motion request](../hs-transcripts/motion.md#paying-for-a-list) asks for
a long vector in several boxes with a small quadratic score. One more
linear box suffices if we try a short list of shifts. For a flat input
with sufficiently spread output weights we can use a single larger sign
Hadamard per shift, with different caps on the two output halves.
Both reductions preserve an inverse-polylogarithmic fraction of the
requested squared length. Finding the vector cheaply remains open.

ChatGPT 6.3 Pro proposed the residual test and the lift for an output half
in §3 of the external guidance identified in the [brief](../../records/7725d63d-4908-428d-8d3e-359e672a6b75.md).
The OpenAI Codex investigation agent checked the arguments and added the
weighted lift, the arithmetic for the walk and the exact examples and replay below.

## The request and the shifts

Use a raw sign Hadamard $A$ of order $d$, with $H=A/\sqrt d$.
The walk has $N=2md$ tests $a_r$ of norm at most one and nonnegative
weights $w_r$ of sum one. Put
$$
 G=\sum_r w_r a_ra_r^\top,\qquad Q=G-\operatorname{diag}G.
$$
On a nonempty set $S$ of $k$ coordinates with $G_{jj}\le3/k$ put
$L=kQ_{SS}$. This symmetric matrix has trace zero and $L\succeq-3I$,
since the Gram part is positive semidefinite. Restrict tests to $S$
and extend answers by zero. For $0<\nu\le1$ the target is
$$
 \|v\|_\infty\le1,\qquad \max_r|a_r^\top v|\le1,\qquad
 \|v\|^2\ge\beta k,\qquad v^\top Lv\le2\nu\|v\|^2.                  \tag{1}
$$
Unsubscripted norms are Euclidean. The walk takes
$\nu=10^{-16}/(16\lceil\ln(128d^2)\rceil^3)$ and needs a known
inverse-polylogarithmic lower bound on $\beta$.

Here is the common bin argument. For a trace-zero symmetric matrix
with eigenvalues $\ell_i$ and $2\nu-\ell_i\le M$, try
$$
 \Delta=M(1-\delta)^j,\qquad \lambda=2\nu-\Delta
$$
for $j=0,1,\ldots$ while $\Delta\ge\nu$, where $0<\delta<1$.
The numbers $t_i=2\nu-\ell_i$ sum to $2\nu k$. Those above $\nu$
contribute at least $\nu k$. They all belong to the disjoint bins
$((1-\delta)\Delta,\Delta]$, including any equal to a tried upper
endpoint. Since $\sum\Delta\le M/\delta$, some bin contains at least
$\nu\delta k/M$ eigenvalues counting multiplicity. On the span of
their eigenvectors the shifted matrix has norm at most $\delta\Delta$.
There are at most $1+\ln(M/\nu)/\delta$ trials.

## One residual box for the general request

Use $M=5$ and put
$$
 T=\ln(8(2k+N)),\qquad \delta=\frac{\nu}{100T},\qquad
 \rho=\frac{\nu\delta}{10T}.
$$
For each shift ask for
$$
 \|v\|_\infty\le1,\quad \max_r|a_r^\top v|\le1,\quad
 \|(L-\lambda I)v\|_\infty\le\delta\Delta,\quad
 \|v\|^2\ge\rho k.                                                 \tag{2}
$$
Every answer satisfying (2) at any shift gives
$$
 \frac{v^\top L v}{\|v\|^2}
 \le\lambda+\frac{\sqrt k\,\delta\Delta}{\|v\|}
 \le 2\nu-(1-1/\sqrt{10})\Delta,
$$
using $\delta/\sqrt\rho=1/\sqrt{10}$.

At least one trial is feasible. Take an orthonormal basis matrix $V$
of the span found by the bin argument. On this span every row of every
linear test in (2), divided by its cap, has norm at most one.
For independent fair signs $\epsilon$ take $v=V\epsilon/\sqrt{2T}$.
Each row fails with probability at most $2e^{-T}$ by the sign tail
bound, obtained by multiplying $\cosh x\le e^{x^2/2}$ over the summands
in the exponential moment. The union bound over $2k+N$ rows costs
at most $1/4$. The squared norm is at least
$(\nu\delta k/5)/(2T)=\rho k$ for every signing.

The proof uses a spectral subspace only to show existence. The extra
rows divided by their cap may have large norms in the ambient space.
A solver must work with the given tests, have bounded cost on every
trial and return a valid answer on at least one feasible trial.

## Implementing the request in the walk

Use the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement).
Count each product by $A$ or $A^\top$ on polynomially bounded integers
separately. We give the solver a fixed rounded problem specified by
the bank, scalar weights, support and access to $A$. Forming an explicit
$N$ by $k$ array or querying exact products on unrestricted reals
would require its own cost bound.

For $1\le m\le d$ normalize nonzero inputs $u_i$ to norm one and
keep zero rows zero. At the current [relative walk](../hs-transcripts/converse.md#spending-the-products)
state $s$ let $\Lambda=\sqrt{2\ln(4md)}$, $C=\lceil e^4\Lambda\rceil$
and take $t_{ij}=\tanh(\Lambda u_{ij})$ when $|\Lambda u_{ij}|<2$,
zero otherwise. For $r=(i,p,\sigma)$ with $\sigma=\pm1$,
$$
 \begin{aligned}
 a_{rj}
 &=\frac{\sigma A_{pj}t_{ij}(1-s_j^2)}{C(1+\sigma A_{pj}t_{ij}s_j)}
   =U_{ij}+\sigma A_{pj}V_{ij},\\
 W_r&=\left(\prod_j\sqrt{1-t_{ij}^2s_j^2}\right)
       \exp\left(\sigma\sum_j A_{pj}\operatorname{atanh}(t_{ij}s_j)\right),
 \qquad w_r=W_r/\sum_l W_l .
 \end{aligned}
$$
Evaluating the fraction for both signs of $\sigma A_{pj}$ gives $U,V$
by taking half the sum and half the difference. Both values have
magnitude at most $|u_{ij}|$ since $1-\tanh 2\ge e^{-4}$, so
$|U_{ij}|+|V_{ij}|\le |u_{ij}|$. The formula also covers $G=0$.

Use grid denominator $P=d^{24}$ for sufficiently large $d$.
Round $U,V$ toward zero to get tests $\widehat a$ still of norm
at most one, with $\|\widehat a_r-a_r\|\le 2\sqrt d/P$.
Round the coefficients $\operatorname{atanh}(t_{ij}s_j)$ on the same
grid. Their magnitudes are at most two. One integer product per input
gives all the rounded exponents. Normalize the resulting weights,
round down to the grid and assign the missing mass to the first test.
Then
$$
 \|\widehat w-w\|_1\le e^{2d/P}-1+2N/P,\qquad
 \|\widehat G-G\|_{\rm op}\le \|\widehat w-w\|_1+4\sqrt d/P
 =O(d^{-22}).
$$
Indeed each exponential changes by a factor between $e^{-d/P}$ and
$e^{d/P}$ before normalization. The rank-one matrix error uses the
sum of the two test norms times their distance.

Among $n$ positions still to serve take those with
$\widehat G_{jj}\le5/(2n)$. Since $\operatorname{tr}\widehat G\le1$,
at least $n/2$ remain, and both diagonals obey $3/k$ there.
Consequently (2) applies to the rounded instance and
$\|\widehat L-L\|_{\rm op}\le2k\|\widehat G-G\|_{\rm op}=O(d^{-21})$.

With hats implicit, fix $i,\sigma$, let $\omega_p=w_{ip\sigma}$
and $\alpha_p=U_i^\top z+\sigma(A(V_i\odot z))_p$. The contributions
to $Gz$ and the diagonal of $G$ are respectively
$$
 U_i\sum_p\omega_p\alpha_p+\sigma V_i\odot A^\top(\omega\odot\alpha),
 \qquad
 (U_i^2+V_i^2)\sum_p\omega_p+2\sigma U_i\odot V_i\odot A^\top\omega .
$$
These [product formulas](../hs-transcripts/inertia.md#computing-the-vector-and-spending-a-success)
give exact actions on bounded grid vectors after clearing denominators,
at most $P^3$ for the arguments of the raw products when $z$ is on
the same grid. The work per application is $O(m)$ products and
$\widetilde O(md)$ other operations. All rounding of polynomially
bounded grid indices can use comparisons and binary search.

**Checking replies.** Check support, the input box and squared length
$\ge\rho k$ exactly. Round $v$ toward zero to $z$ on the grid only
for checking. Require
$$
 \max_r|\widehat a_r^\top z|\le3/2,\qquad
 z^\top\widehat L z\le(2\nu-\nu/3)\|v\|^2.
$$
The projection errors relative to the original tests at $v$ are
$O(d/P)$. Since $\|\widehat L\|_{\rm op}\le k$ and
$\|v-z\|\le\sqrt k/P$, the error in the quotient with denominator
$\|v\|^2$ is at most
$(2k/P+\|\widehat L-L\|_{\rm op})/\rho=o(\nu)$.
Thus every genuine answer to rounded (2) passes for large $d$.
Every accepted $v/2$ satisfies true (1) with $\beta=\rho/4$,
even if the residual was never checked. Taking $k=d$ in $T$ gives
a uniform lower bound on this fraction.

If deterministic search on this implicit input costs $\widetilde O(md)$
per trial and every bounded product costs $\widetilde O(d)$ including
setup and access, the [cumulative motion argument](../hs-transcripts/motion.md#paying-for-a-list)
gives sharp [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).
There are only polylogarithmically many shifts and requests per state.
The [scan](../kh-sprint-2026-12-19/h1/scan.md) handles bounded widths
and $m\ge d$. Bounds only on scalar reads give only the corresponding
probe implication, with unrestricted computation between reads.

## A sign Hadamard with two output caps

Now take $d\ge2$, any nonempty support $J$ of size $k$, and the flat
tests $A[p,J]/\sqrt k$ with public probabilities $w_p$. Keep all
the peak tests, including those of weight zero. Put
$$
 D=\operatorname{diag}(dw_p-1),\qquad B=\max(2,d\max_p w_p),\qquad
 Z=(H^\top D H)_{JJ}.
$$
Here $kQ_{JJ}=Z$ since every diagonal of the restricted Gram is $1/k$.
We have $Z\succeq-I$ and $\operatorname{tr}Z=0$. Uniform weights on
an output half $R$ give $D=2P_R-I$ and $B=2$. We seek
$$
 \|v\|_\infty,\ \sqrt{d/k}\|Hv\|_\infty\le1,\qquad
 \|v\|^2\ge\rho k/4,\qquad v^\top Zv\le2\nu\|v\|^2.                \tag{3}
$$
Use new parameters
$$
 M=1+2\nu\le3,\qquad T=100\ln(64d/\nu),\qquad
 \delta=\frac{\nu}{10^6 T},\qquad \rho=\frac{\nu\delta}{24T}.
$$
For each shift of the bin argument $-1\le\lambda\le\nu$.
Starting at the upper bound $3$ can break the sign counts. For
$\nu=1/4$ that would give $\lambda=-5/2$ and require $11q/8$
positive copies at $D_{pp}=1,\ B=2$.
Set $h=2\delta\Delta/B$ and let $q$ be the first power of two
at least $2/h$. Write $W_q$ for normalized Walsh with constant
first column. Define
$$
 H_0=W_q\otimes H,\qquad I=\{0\}\times J,\qquad C_0=H_0^\top D_0H_0 .
$$
For each physical output $p$ use a diagonal $D_0$ with plus signs on
the first $c_p$ copies and minus signs on the rest. Take $c_p$ nearest
to $q(1+(D_{pp}-\lambda)/B)/2$, using binary search and rounding ties
up. This lies in $[0,q]$ since $|D_{pp}-\lambda|\le B$.
The first Walsh column averages the signs. Compression to $J$
therefore gives
$$
 \left\|(C_0)_{II}-(Z-\lambda I_k)/B\right\|_{\rm op}
 \le1/q\le h/2.                                                   \tag{4}
$$
For an output half, the counts are $a$ outside $R$ and $a+q/2$
inside, where $a$ is nearest to $q(1-\lambda)/4$.
In this case $(C_0)_{II}=(Z-\lambda' I_k)/2$ exactly with
$\lambda'=1-4a/q$ and $|\lambda'-\lambda|\le2/q$.

Use the normalized sign Hadamard
$$
 \mathcal H=\frac1{\sqrt2}
 \begin{pmatrix}D_0H_0&H_0\\D_0H_0&-H_0\end{pmatrix}.
$$
The columns within each block are orthonormal and cross terms cancel.
Allow $v$ on $I$ and $w$ on $I^c$ in the two input blocks, respectively.
This permits exactly half the inputs. We identify $v$ on $I$ with its
original vector on $J$. Write $(y_+,y_-)=\mathcal H(v,w)$ and
$b=\sqrt{k/(qd)}$. The new request is
$$
 \|(v,w)\|_\infty\le1,\qquad \|y_+\|_\infty\le b,\qquad
 \|y_-\|_\infty\le hb,\qquad \|(v,w)\|^2\ge\rho k.                 \tag{5}
$$

### One trial is feasible

Use the span of dimension at least $\nu\delta k/3$ found for $Z$.
For $v$ in this span set $w=P_{I^c}C_0v$. The residual $e=C_0v-w$
is supported on $I$ and $\|e\|\le h\|v\|$ by (4).
Each input map has norm at most one. Also
$$
 y_-=H_0e/\sqrt2,\qquad y_+=\sqrt2D_0H_0v-y_- .
$$
Every row of $H_0$ restricted to $I$ has norm $b$. The output rows
for $y_-$ and $y_+$ divided by their caps have norms at most
$1/\sqrt2$ and $\sqrt2+h/\sqrt2\le2$, respectively, on this span.
Use independent signs in an orthonormal basis divided by $\sqrt{8T}$.
The squared length of $v$ alone is at least $\rho k$. The total
failure probability is at most $8qd e^{-T}<1$, using
$q<4/h\le2\cdot10^6 BT/\nu^2$ and $B\le d$.

### Every passing trial gives a move

In fact allow both output caps to grow by a factor $1\le c\le5/4$.
Orthogonality gives
$$
 \|C_0v-w\|=\sqrt2\|y_-\|\le c\sqrt{2k}\,h,\qquad
 \sqrt{\rho k}\le\|(v,w)\|\le\sqrt2\|v\|+c\sqrt{2k}\,h .
$$
Since $\delta/\sqrt\rho=\sqrt{24}/1000$ and $h\le3\delta$,
we get $\|v\|\ge(\sqrt{\rho/2}-ch)\sqrt k>\sqrt{\rho k}/2$.
Projecting the first inequality onto $I$, where $w=0$, and using
(4) and $\|v\|\le\sqrt k$ yields
$$
 \|(Z-\lambda I_k)v\|\le B(c\sqrt2+1/2)h\sqrt k
 <5\delta\Delta\sqrt k .
$$
The quotient is at most $\lambda+10\delta\Delta/\sqrt\rho<2\nu$.
Finally $y_++y_-=\sqrt2D_0H_0v$ gives
$\sqrt{d/k}\|Hv\|_\infty\le c(1+h)/\sqrt2<1$. This proves (3).

### Cost and scope

Read all probabilities and compute the counts by comparisons.
Each lifted raw entry costs one raw entry of $A$ and public signs.
Each lifted raw product in either orientation uses $O(q)$ original
integer products and $O(qd(1+\log q))$ other work by Walsh butterflies
and block sums. Inputs to those products grow by at most $2q$ in
magnitude relative to the original bound. For polylogarithmic $B,1/\nu$,
the number of shifts and $q$ are polylogarithmic. After checking
support, input box and length, round the inputs to denominator $d^{24}$
for checking the outputs. The normalized errors are at most
$\sqrt{2qd}/d^{24}=o(hb)$, even for $k=1$. Accept estimates within
$9/8$ of both caps. The allowance $c=5/4$ covers these checks at
sufficiently large orders.

This lift covers flat tests with one set of output weights. A general
affine bank still needs a solver for (2) or a different reduction.
Concentrated weights can make $q$ large. A solver for two unit boxes
does not ensure the two caps or the required length relative to $k$.

For a control, take $q=2$ and opposite diagonal signs on the two
slices, independent of $p$. Then $C_0$ exchanges the slices and
$w=C_0v$ makes $y_-=0$. The feasibility proof now uses the entire
space on $J$. The length and peak conclusions for $v$ still hold
when $h\le3\delta$, without a score claim. A solver handling these
instances uniformly on dyadic supports would already face the
[integer-product implication](../hs-structure/motion-products.md#amplifying-long-directions-without-their-images)
in scalar probes. The raw peak of $Av$ is at most $\sqrt k$ and
the squared length is at least $\rho k/4$. That implication allows
unrestricted computation and does not provide a charged implementation
of the products.

## A four-coordinate example

Take normalized binary Walsh of order four, $R=\{0,1\}$ and
$J=\{0,2\}$. Then $Z$ swaps the two inputs. At the first shift
$\lambda=-1$, all copies on $R$ have positive sign. Off $R$ the first
half are positive and the second half negative. This calculation
works for every dyadic $q\ge2$.

* Take $v=(1,-1)/2$ on $J$. Its image is $(0,0,1/2,1/2)$.
  The twist moves $C_0v$ to slice $q/2$, so $w=C_0v$ is allowed.
  Then $y_-=0$, $\|y_+\|_\infty=b=1/\sqrt{2q}$ and
  $\|(v,w)\|^2=1$. The score quotient is $-1$.
* Take $v=(a,a)$ on $J$ and $w=0$. Both output peaks equal $|a|b$.
  For $0<a\le h$ all boxes pass, yet the score quotient is $+1$,
  too large for $\nu<1/2$. The squared length $2a^2\le2h^2<\rho k$
  excludes this reply.

## Exact replay

The following Python check uses rational arithmetic on the full
compression before restricting to $J$. It includes nonintegral counts
and half-integer ties, then checks the two examples with unnormalized
Walsh sums on twice the input vectors at $a=1/2$. The latter verifies
the identities for the peaks. It does not require $1/2\le h$.

~~~sh
python3 -B - <<'PY'
from fractions import Fraction as F
from itertools import combinations, product

def W(i, j):
    return 1 - 2 * ((i & j).bit_count() % 2)

def nearest(x):
    return int(x + F(1, 2))

nu = F(1, 4)
def plus_fraction(start):
    return (1 + (1 - (2*nu-start))/2)/2
assert plus_fraction(3) == F(11, 8)
assert plus_fraction(1 + 2*nu) == 1

cases = fractional = ties = 0
for d in (2, 4, 8):
    A = [[W((p+1) % d, (3*j) % d) * (-1)**(p+j)
          for j in range(d)] for p in range(d)]
    for q in (2, 4, 8, 16):
        shifts = {F(m, 7) for m in range(-7, 8)}
        shifts |= {1 - F(2*(2*a+1), q) for a in range(q//2)}
        for R in combinations(range(d), d//2):
            D = [1 if p in R else -1 for p in range(d)]
            def gram(i, j, data, scale):
                return F(sum(A[p][i]*A[p][j]*data[p] for p in range(d)), scale)
            for lam in shifts:
                x = q*(1-lam)/4
                fractional += x.denominator > 1
                ties += x.denominator == 2
                c = [nearest(q*(2+t-lam)/4) for t in D]
                assert all(0 <= b <= q for b in c)
                sums = [sum(1 if a < b else -1 for a in range(q)) for b in c]
                adjusted = 1 - F(4*nearest(x), q)
                assert abs(adjusted-lam) <= F(2, q)
                for i, j in product(range(d), repeat=2):
                    z = gram(i, j, D, d)
                    assert gram(i, j, sums, q*d) == (z-adjusted*(i == j))/2
                cases += 1
assert (cases, fractional, ties) == (5772, 4914, 1170)

for q in (2, 4, 8, 16, 32, 64):
    indices = list(product(range(q), range(4)))
    def raw(z):
        return {(a, p): sum(W(a,b)*W(p,j)*z[b,j] for b,j in indices)
                for a,p in indices}
    for sign in (-1, 1):
        v = [1, 0, sign, 0]
        x = {(a,j): v[j] if a == 0 else 0 for a,j in indices}
        y = raw(x)
        u = {(a,p): y[a,p]*(1 if p < 2 or a < q//2 else -1)
             for a,p in indices}
        cv = raw(u)
        w = {(a,j): 0 if a == 0 and j in (0,2) else F(cv[a,j],4*q)
             for a,j in indices}
        assert all(w[a,j] == (v[j] if sign == -1 and a == q//2 else 0)
                   for a,j in indices)
        z = raw(w)
        peaks = [max(abs(u[i]+t*z[i]) for i in indices) for t in (1,-1)]
        assert peaks == ([4,0] if sign == -1 else [2,2])
        assert sum((1 if p < 2 else -1)*y[0,p]**2 for p in range(4)) == 8*sign
print(cases, fractional, ties, "and 12 example checks passed")
PY
~~~

These checks exercise the half weights and the algebra of the lift.
They do not implement a search for (2) or (5).
