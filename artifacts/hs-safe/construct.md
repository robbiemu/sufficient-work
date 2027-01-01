# A common step from the positive parts of the new sums

Here is a way to finish a block of signs in a single move. The blocks are
disjoint. We can accept **any** move meeting a public budget, without
knowing the old score or comparing two proposals. The only statistic
needed in the remaining selection problem is the sum of the positive
parts of the **new** outputs, equivalently one ordinary $\ell_1$ norm.

## The operation

Use a raw sign Hadamard $A$ of order $d$ with a column of ones at
position zero. Set $L=\lceil\ln(128d^2)\rceil$, $R=d^3$. Supply a set
$S$ of at most $d/L^4$ positions outside zero, and a bank of $1\le n\le d$
integer vectors $x_i$ with $|x_{ij}|\le d^8$, $x_{i0}<0$ and
$$
                  \|x_{i,S}\|_2\le L^{-1}\|x_{i,S^c}\|_2 .
$$
The signs outside $S$ stay positive. For the sign choices $z$ on $S$
write
$$
   D(z)=\sum_{i,p}\big[(A(x_i\odot z))_p\big]_+,\qquad
   [a]_+=\max(a,0).
$$
Promise $\mathbb E D(z)\le nd R$ for independent fair signs on $S$.
Return one word with
$$
                        D(z)\le(1+L^{-6})nd R.                       \tag{1}
$$
The expectation is a promise, never an input to be calculated.
Markov gives a fraction at least $1/(1+L^6)$ of good choices.
There are no peak tests, unsigned products, row weights, or required
reports. The allowance is absolute even for a bank with tiny expected
positive part. Column orthogonality gives the equivalent statistic
$$
             2D(z)=\sum_i\|A(x_i\odot z)\|_1+d\sum_i x_{i0}.
$$
The last term is public. In particular, the required accuracy of the
positive part is additive $L^{-6}ndR$ even if the norm is much larger.

**Transfer.** A deterministic $\widetilde O(nd)$ implementation of
(1), including setup and scalar probes, gives deterministic
$\widetilde O(md)$ [sharp HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
on arbitrary real banks at the **same table and order** in the
[project arithmetic model](../kh-sprint-2026-12-19/h1/scan.md#statement).
There is only one operation per block. A paid column suffices to make
the ones column by row signs. Holding input positions fixed lets one
extend an actual assignment of signs.

This gives a different target from [the fixed smooth energy](../hs-lift/smooth.md).
The clamped part of an input describes a real signed prefix. It enters
the same linear form as the new choices. A [scalar certificate](#using-paid-entries)
can already settle some calls. The general cost of finding a word in
(1) is open.

## A potential with a flat interval

Put $a=1/16$ and use the even function
$$
                      G(x)=\cosh([|x|-a]_+).
$$
It is continuously differentiable and $0\le G''\le G$ away from
$\pm a$. For every $x,b$,
$$
            \frac{G(x+b)+G(x-b)}2\le G(x)\cosh b.                    \tag{2}
$$
Indeed as a function of $b$ the left side has derivative zero at zero
and second derivative at most itself. For $b\ge0$, subtract the
solution with equality and integrate the second derivative minus the
function against $\sinh(b-t)$ on $0\le t\le b$.

Set $\Delta=L^{-4}$, $K=2L^5$ and $t_k=a+k\Delta$. For $0\le k<K$
let $s_k=(G(t_{k+1})-G(t_k))/\Delta$, $s_{-1}=0$ and $c_k=s_k-s_{k-1}$.
Linearly interpolate on these knots and continue the last slope.
$$
   \widehat G(x)=1+\sum_{k=0}^{K-1}c_k[|x|-t_k]_+,\qquad
   \widehat G(x)\le(1+L^{-8})G(x),\qquad
   \widehat G(x)\ge G(x)\quad(|x|\le2L).                             \tag{3}
$$
Indeed $G$ is convex on the positive ray. Interpolation on a knot
interval has error at most $\Delta^2\max G''/8$ there, at most
$\Delta^2 e^\Delta G(x)/8$ since $G'\le G$ on the ray. Past the
last knot the continued line is below $G$. Also $c_k\ge\Delta/2$
by $G''\ge1$ beyond $a$, integrating on one or two adjacent intervals.
The flat part $[-a,a]$ leaves room for a nonvanishing fixed coefficient
in every packet. Only the endpoint estimate pays for this choice.

## Pay the large columns first

Normalize each nonzero real input to $u_i$ of norm one and keep zeros.
Write $\lambda=\sqrt{2\ln(4md)}$, $b_i=\lambda u_i$. We can assume
$2mK\le d$ and sufficiently large $d$, using the
[scan](../kh-sprint-2026-12-19/h1/scan.md) otherwise. In particular
$\lambda^2\le2L$. Choose as column zero one minimizing
$\sum_i b_{ij}^2$, so $|b_{i0}|\le \sqrt{2Lm/d}\le1/32$ eventually.
Read and normalize this column.

Read in full the set $H$ consisting of zero and all positions where
some $b_{ij}^2>L^{-6}$. There are at most $1+2mL^7$ such columns.
At a prefix $P$ of positions already signed let
$$
       p_i=1_P(b_i\odot s),\qquad
       E(P)=\sum_{i,p} e^{-\|p_i\|^2/2}\,G((Ap_i)_p).                \tag{4}
$$
Here $s$ denotes the committed signs and the row index $p$ is distinct
from the vector $p_i$.

Start with $P=H$ and a deterministic signing with $E(H)\le1.5md$.
For the charge, fill all unpaid columns with ones. The resulting sign
table has a linear circuit of size $O(d(1+|H|))$, using one common
sum off $H$. Apply the
[circuit implementation](../kh-sprint-2026-12-19/h1/circuit.md)
of the [scan potential](../kh-sprint-2026-12-19/h1/scan.md#3-a-sharp-peak-from-rounded-directions)
to the restrictions $u_i1_H$ **without renormalizing**, keeping
$\lambda$ unchanged. Its envelope and derivative bounds use only
$\|u_i1_H\|\le1$. Its final nonnegative weights have sum below $1.5$
and dominate
$$
     (2md)^{-1}\exp(\sigma(Ap_i)_p-\|p_i\|^2/2),\qquad \sigma=\pm1.
$$
This follows by the scalar cosh bound there, including the discarded
entries where $|b_{ij}|\ge2$. Summing and using $G\le\cosh$ proves
the claim. No forward evaluation of the circuit per input is charged
or needed.

Partition the other positions into $q=8L^5$ blocks. Require
$$
        |S|\le d/L^4,\qquad \|1_S b_i\|^2\le L^{-4}\quad\text{for all }i.
                                                                        \tag{5}
$$
Include a dummy input of squared coordinates $1/d$ for the size test.
For each input and bin use the pessimistic estimator
$\exp(L^6(\sum_{j\in S} b_{ij}^2-L^{-4}))$. Under independent uniform
bin choices its mean is at most
$$
   \exp(-L^2+(e-1)L^6(2L)/q)\le e^{-L^2/2},
$$
using the chord bound on $\exp$ over $[0,1]$. The sum of the means is
below one eventually. Assign positions successively to minimize the
conditional sum. Each assignment replaces one factor per input and
bin, so even testing all bins separately costs $O((m+1)d q^2)$ work.
Empty blocks can be skipped.

## One call commits all the new signs

Suppose $r$ blocks have been committed, $E(P)\le B_r$, where
$$
          B_0=1.55md,\qquad B_{r+1}=(1+3L^{-6}) B_r .
$$
For the next block $S$ put $v_i=1_S b_i$,
$w_i=\exp(-(\|p_i\|^2+\|v_i\|^2)/2)$. By (2), conditioning one
fair sign at a time and using $\cosh b\le e^{b^2/2}$,
$$
  \mathbb E_z\sum_{i,p} w_i G((A(p_i+v_i\odot z))_p)
                 \le E(P)\le B_r .                                   \tag{6}
$$
The first sum is the new score. Its constant part is $d\sum_i w_i$,
known without reading a row. Write $U=B_r-d\sum_i w_i$ and
$n=2mK$. We have $0.55md\le U\le1.65md$ eventually
since $B_{q+1}\le1.65md$. Let $\beta=(1-L^{-6})nd/U$.

The packet consists of the nearest integers to $R$ times the vectors
$$
             f_{ik\sigma}=\beta w_i c_k
                     \big(\sigma(p_i+v_i)-t_k e_0\big)
                       \quad (i,k,\ \sigma=\pm1).                     \tag{7}
$$
Here $e_0$ is the coordinate vector. The constant column stays fixed
and only $v_i$ is on $S$. Let $\widehat E$ use $\widehat G$ in (4).
Since $[x-t]_++[-x-t]_+=[|x|-t]_+$ for $t\ge0$, the sum of positive
parts on the **real** vectors (7) is exactly
$$
        D_*(z)=\beta\big(\widehat E(P\cup S)-d\textstyle\sum_i w_i\big).
                                                                        \tag{8}
$$
The new signs in (8) are $z|_S$. Importantly, the public number $B_r$
used to form (7) need not be accurate on the current table.

For the size checks, $\beta=\Theta(L^5)$, $w_i\ge1/(4md)$ and
$c_k\le\cosh(2L+a)=O(d^4)$. Hence the rounded entries have magnitude
at most $d^8$ eventually. Before scaling by $\beta w_i c_k$,
the anchor coefficient is at most $-1/32$, and
the active part has norm at most $L^{-2}$. The multiplier is at least
a constant times $1/d^2$. Rounding $R f_{ik\sigma}$ changes each of
these scaled norms by at most $\sqrt d/2$, negligible against the
fixed norm of order at least $R/d^2$. This keeps the anchor negative
and gives the required ratio.
Only polynomial ranges are rounded, by binary search.

The positive part is 1-Lipschitz. By Cauchy–Schwarz,
$A^\top A=dI$ and the coordinate rounding bound,
$$
  \left|\frac{D(z)}{R nd}-\frac{D_*(z)}{nd}\right|\le\frac{\sqrt d}{2R}.
$$
By (3), (6) and (8), the expected $D_*(z)/(nd)$ is at most
$(1-L^{-6})(1+L^{-8}B_r/U)$. This proves the integer promise.
A returned word gives $D_*(z)/(nd)\le1+L^{-6}+o(L^{-6})$. By (8)
its new interpolated score is at most
$$
         d\sum_i w_i+(1+3L^{-6})U\le B_{r+1}.
$$
No argument in this score can have magnitude above $\lambda^2$.
Indeed $\widehat G$ is nondecreasing in magnitude and
$\lambda^2\le 2L$, so such a term alone would be at least
$$
       e^{-\lambda^2/2}G(\lambda^2)\ge 2e^{-a}md>1.65md .
$$
Consequently (3) gives $E(P\cup S)\le\widehat E(P\cup S)\le B_{r+1}$.
Commit that word on $S$. Every completion on which the operation
succeeds and the old budget holds now meets the new budget. There is
no orientation decision left over.

At exit the same bound on the arguments of $G$ gives the raw peak
$\lambda$ on normalized inputs, including when the heavy set was
everything. The paid columns, construction, auxiliary
arithmetic and all calls including their setup cost $\widetilde O(md)$
under the stated hypothesis. This also works with a probe hypothesis
and free computation for the corresponding probe conclusion.

## Using paid entries

Here are ways of certifying a common step without solving (1) in full.

**A test before building the packet.** For any $r>0$ and $|x|\le r$,
$$
                   G(x)\le 1+\frac{G(r)-1}{r^2}x^2.
$$
Indeed $(G(x)-1)/x^2$ is nondecreasing in $|x|$ by the cosh series.
In (4) take
$r_i=\|1_{P\cup S} b_i\|_1$ and $V_i=\|1_{P\cup S} b_i\|_2^2$.
Every choice works on every completion when
$$
        d\sum_i e^{-V_i/2}\left(1+V_i\,\frac{G(r_i)-1}{r_i^2}\right)
                         \le B_{r+1},                               \tag{9}
$$
with zero quotient at $r_i=0$. This uses the exact second moment from
orthogonality. It tests the real score directly.

For instance take one flat input and include the anchor in a prefix
of $\lfloor\sqrt d\,\ln d/(2\lambda)\rfloor$ positions. It is permissible
to reserve this as the first block after the anchor, partitioning the
rest as above. It satisfies (5). Then $r_1\sim(\ln d)/2$,
$V_1=O((\ln d)^{3/2}/\sqrt d)$ and $G(r_1)\le\sqrt d$.
Thus (9) costs at most $d(1+O(1/\sqrt{\ln d}))$, with **no further
reads**. Bounding every row by $G(r_1)$ instead would lose a growing
factor. At the full support the test fails badly.

**Orient a whole block from paid entries.** On an integer packet
put $Y_i=A(1_{S^c}x_i)$ and $Z_i=A(1_S x_i\odot z)$. For each $(i,p)$
bound both $Y_{ip}$ and every $Y_{ip}+Z_{ip}$ by one interval.
For example read columns $C\subseteq S^c$, center at $(A(1_C x_i))_p$
and use radius $\|1_{C^c}x_i\|_1$. Let $h_{ip}=1$ for intervals
entirely nonnegative, zero otherwise. Let $U_i$ consist of rows where
the interval straddles zero strictly. The elementary scalar estimate is
$$
 [Y_{ip}+Z_{ip}]_+-[Y_{ip}]_+
              \le h_{ip}Z_{ip}+1_{\{p\in U_i\}}|Z_{ip}|.
$$
Choose known vectors $a_i$ formed from the paid columns and coordinate
vectors of rows $J$ read on $S$. The contribution
$\sum_i a_i^\top Z_i$ is available for any proposed word. The
column terms vanish by orthogonality, leaving only the paid entries.
Take the orientation of that word making this sum nonpositive.
This is a common solution to (1) whenever
$$
        \sqrt d\sum_i\|x_{i,S}\|_2
           \left(\|h_i-a_i\|_2+\sqrt{|U_i|}\right)\le L^{-6}ndR.
                                                                        \tag{10}
$$
Indeed $\sum_{i,p}[Y_{ip}]_+\le\mathbb E D\le ndR$ by convexity.
Use Cauchy–Schwarz on both remainders and
$\|Z_i\|_2=\sqrt d\|x_{i,S}\|_2$. No sums $Y_{ip}$ need be obtained.
One choice is to project $h_i$ onto the paid columns, then replace
the projection on $J$ by $h_i$ there. With polylogarithmically many
columns and rows even direct arithmetic fits $\widetilde O(nd)$.
More generally the rows in $J$ can be used whenever their weighted
contribution has been certified in aggregate.

**One choice where the signs matter.** In a one-input packet take
$S=\{3\}$ and before rounding and scaling by $R$ use
$$
               (-1,5/2,5/2,\delta,0,\ldots),
                     \qquad \delta=L^{-2}.
$$
Read columns one and two after normalization. Only rows with both
entries positive can contribute, exactly $d/4$ by orthogonality.
On those rows the sums after dividing by $R$ are
$4+\widehat\delta A_{p3}z_3$ where $\widehat\delta$ is $\delta$ rounded
to mesh $1/R$. Thus the fair average positive part is exactly one.
Reading the third column only on those rows suffices. Stop as
soon as either sign occurs at least $d/8$ times there and take its opposite.
Then at most half the contributing rows increase the sum, certifying
(1) on every completion. At Walsh with column three the product of one and two,
this takes $d/8$ additional reads and the other choice fails (1)
by order $\delta$. Reading any of the three columns in full is still
cheap on this example.

The interval test and (9) leave the dense case of (1) unresolved.
Can one exploit the public slack on a reached packet when the sum of
the separate row bounds is large, without locating all its positive
rows?
