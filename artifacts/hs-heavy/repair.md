# Clipping on changing supports and a certificate for stalled corrections

For the [heavy test](../../docs/hs-pair.md#next-investigation) use the
$h=2\sqrt n$ rows in $R$ of $F$ and in $T$ of $FD$. More generally stack
$h\ge1$ selected rows from $b$ raw order-$n$ sign Hadamards as $A$, where
$b$ is fixed, $n$ dyadic with distinct selected indices within each table
and one fixed known column signing per table. Put
$$
 B=A/\sqrt{bn},\quad Q(x)=\|Bx\|^2,\quad \mu=h/(bn).
$$
Thus $\|B\|\le1$ and every column has squared norm $\mu$. Write $B_J$
for a column restriction. The goal is one sign word with
$$
                         Q(z)\le (1+\theta)a\mu n.                    \tag{1}
$$
Use $a=1,\theta=10^{-5}$ for the heavy test. Allow $0<a,\theta\le1$
with polylogarithmic reciprocals.

Here is a charged reduction. It combines the [rough words](balance.md),
the [dyadic support walk](../hs-structure/motion-products.md), and the
[quadratic comparison](../hs-pair/mean.md) without reading the heavy
panel for a kernel or the final rounding. It trades the fixed Gram
condition of the first method for a test on changing supports, and can
use more than $\sqrt n$ rows.

Fix a power of two $t\ge1$, $L\ge1$ and $0<\gamma\le1$, with
$t,L,1/\gamma$ polylogarithmic. Take
$$
 N=\left\lceil \frac{16 L^2 t}{a\gamma}
          +\frac1{2\gamma}\ln\frac{32L^2 t}{\theta a}\right\rceil,
 \qquad 4t N L^2\mu\le1.                                             \tag{2}
$$
In particular (2) permits $h$ up to $n$ divided by a suitable log power.
Use sufficiently large $n$. The only signing primitive asks for rough
signs on sets of **one** dyadic size $s=n/\operatorname{polylog}(n)$,
or smaller with padding as below. For $|S|\le s$ it gives a sign on $S$,
zero elsewhere, with
$$
                           Q(w)\le L^2\mu s .                         \tag{3}
$$

In polylogarithmically many such requests and bounded integer products
in either orientation through the raw tables, with $\widetilde O(n)$
additional work, the algorithm either reaches (1) or gives the
following obstruction.

* At a reached dyadic-size set $J$, $|J|\ge ts$, it identifies $E\subset J$
  with $|E|\le N L^2\mu |J|$. For some
  $J\setminus E\subseteq I\subseteq J$ with $|I\setminus(J\setminus E)|\le t$,
  $B_I B_I^\top$ has **at least $t$ eigenvalues in $(0,\gamma)$**.
  The algorithm gives vectors proving this, without identifying the
  restored columns or computing the spectrum.
* If $h\le\sqrt n\,\operatorname{polylog}(n)$, a version without clipping
  takes $I=J$ and forces **$t$ eigenvalues in $(a\mu,\gamma)$**.

Consequently ruling out the indicated spectra on the relevant supports
suffices. Neither that exclusion nor a cheap unrestricted implementation
of (3) by products is assumed to follow from flatness. The failure below
occurs even on Walsh with legal rough answers.

## One support

Set $\beta=(1+\theta/4)a$. For dyadic $k=|J|\ge ts$, split $J$ into $t$
parts of size $k/t$. On each, combine words from (3) on disjoint $s$-sets,
orienting each by the smaller total $Q$ as it is added. Averaging the
two orientations adds at most its own $Q$. The $k$ by $t$ matrix $Z$ of
these disjoint words satisfies
$$
       Z^\top Z=(k/t)I,\qquad \|B_J Z\|_F^2\le L^2\mu k .
$$
Use $C=2$ for clipping. For the second version take an integer
$C\ge 2+NL\mu\sqrt n$ of polylogarithmic size. Starting from $X=Z$,
make $N$ steps
$$
    X'= \operatorname{clip}_{[-C,C]}(X-B_J^\top B_J X)
                                                               \tag{4}
$$
entrywise. At every state, including the last, seek a unit $c\in\mathbb R^t$
with $\|B_J Xc\|^2\le\beta\mu\|Xc\|^2$. This is a sign test by congruence
on a symmetric matrix of order $t$. A nonpositive pivot or a zero form
gives a witness, using the sum of two coordinate vectors if only an
off-diagonal entry is nonzero before pivoting.

Write $\Delta=X-X'$. Projection onto the box gives
$\langle B_J^\top B_J X,\Delta\rangle_F\ge\|\Delta\|_F^2$.
Thus the squared measured Frobenius norm decreases by at least
$\|\Delta\|_F^2$. Cauchy–Schwarz over the steps gives
$$
     \|X-Z\|_F^2\le N L^2\mu k\le k/(4t).
$$
Hence $\|Xc\|^2\ge k/(4t)$ for every unit $c$. A success supplies
$u=Xc/(C\sqrt t)$ extended by zero, with
$$
 \|u\|_\infty\le1,\qquad \|u\|^2\ge\alpha k,\qquad
 Q(u)\le\beta\mu\|u\|^2,\qquad \alpha=1/(4C^2t^2).                     \tag{5}
$$

**Failure with clipping.** Take a step with
$\|\Delta\|_F^2\le L^2\mu k/N$ and let $E$ be the indices of rows
where an entry was clipped. Each has moved by at least one from $Z$
at $X'$, giving the stated size. The columns of $Y=B_J X$ span a
$t$-dimensional space since failure gives
$\|Yc\|^2>\beta\mu k/(4t)$ for every unit $c$. On $J\setminus E$ the
gradient is exactly the observed step. Thus for $y$ in this space,
$$
                    \|B_{J\setminus E}^\top y\|^2
                                \le (\gamma/4)\|y\|^2 .              \tag{6}
$$
Indeed the ratio is at most $4tL^2/(\beta N)$. Work inside
$\operatorname{range} B_J$. Let $d$ be the rank lost by deleting $E$.
Restore $\min(d,t)$ columns that each increase rank, possible by basis
extension. Their total Gram perturbation has norm at most
$t\mu\le\gamma/4$ by (2). When $d\le t$, (6) still gives $t$ eigenvalues
at most $\gamma/2$ and there is no kernel left in this space. When $d>t$,
the entire old $d$-dimensional kernel now has Rayleigh quotient at most
$\gamma/4$, and only $d-t$ zero eigenvalues remain. Both cases prove the
positive count. This last restoration matters if many exact zeros are
permitted.

**Failure without clipping.** Every entry of the gradient in (4) is
bounded by $\sqrt\mu\,\|B_J X\|_F\le L\mu\sqrt k$, so the larger $C$
prevents clipping. Put $P=B_J^\top B_J$. If fewer than $t$ eigenvalues
are in $(a\mu,\gamma)$, choose a unit $c$ with $Zc$ perpendicular to
their eigenspace. For $v=(I-P)^N Zc$,
$$
       \|B_J v\|^2\le a\mu\|v\|^2+e^{-2\gamma N} L^2\mu k
                        \le \beta\mu\|v\|^2
$$
by the norm lower bound and (2). This contradicts failure. The positive
spectra on the two orientations agree.

## Finish the signs

Put $m=6\log_2 n$, $\rho=\alpha/(128m)$,
$$
 M=\left\lceil \rho^{-1}\ln(32 n^4/\theta)\right\rceil,\qquad
 s=\text{largest power of two at most }\theta a n/(8M L^2t).
$$
Thus $s$ is fixed before any requests. Start at $x=0$. Freeze sites with
$r_j=1-|x_j|\le n^{-6}$. Write $\Phi(x)=\sum_{\rm live}\sqrt{r_j}$.
Group the live sites by $b_0/2<r_j\le b_0$ for
$b_0=1,1/2,\ldots,2^{1-m}$. Take the group contributing most to $\Phi$,
and any subset $J$ of it of the largest power-of-two size that fits.
Get (5) if $|J|\ge ts$. Otherwise take signs $u$ on $J$ from (3),
combining $s$-sets as above when needed, so $Q(u)\le L^2\mu ts$.

Both trials $x'=x\pm(b_0/2)u$ stay in the cube. The average $\Phi(x')$
is at most $(1-\rho)\Phi(x)$. Indeed for $v=b_0|u_j|/2$ the mean new
summand is at most
$$
     \frac{\sqrt{r_j+v}+\sqrt{r_j-v}}2
        \le \sqrt{r_j}(1-v^2/(8r_j^2))
        \le \sqrt{r_j}(1-u_j^2/32).
$$
The bound on the actual mean uses
$1-|x_j\pm v|\le r_j\mp\operatorname{sgn}(x_j)v$ with either sign at
zero. Squaring gives the first displayed inequality. Freezing only lowers the sum.
Use $\sum_J u_j^2\ge\alpha |J|$ and the factor $\sqrt2$ within a group.

At step $i$ starting at zero, choose the trial with smaller
$P_{i+1}(x')$, where
$$
  P_i(x)=Q(x)+\beta\mu(n-\|x\|^2)
                  +\frac{\theta a\mu}{8}(1-\rho)^{-i}\Phi(x).
$$
The last term does not increase on average when $i$ advances. The first
two change on average by $(b_0/2)^2(Q(u)-\beta\mu\|u\|^2)$, at most zero
in (5) and at most $L^2\mu ts$ otherwise. Through $M$ steps the potential
is therefore at most $(1+\theta/2)a\mu n$. Any live site at step $M$
would contribute more than $4a\mu n$ by itself. Round all sites to their
nearer signs. The measured norm changes by at most $\sqrt n\,n^{-6}$,
which gives (1) for sufficiently large $n$ since $\mu\ge1/(bn)$.

## Access and a failure on the first support

For (3) a loose peak $L\sqrt s$ in raw units on **one normalized
indicator size** suffices. Let $q$ be the next power of two at least $b$,
and repeat tables to pad to $q$. With raw Walsh $W_q$, take blocks
$H_{ij}=(W_q)_{ij}F_i$ and then the sign Hadamard
$\left(\begin{smallmatrix}H&H\\H&-H\end{smallmatrix}\right)$.
Row orthogonality follows by the Walsh sum across column blocks. Put $S$
in the first column block of the first half and $s-|S|$ filler sites
in the second half. Averaging the two output halves recovers all the
individual raw responses on $S$ alone. A scalar read on the lift costs
one original sign, and products in both directions use $O(q^2)$ raw
products. Under the [indicator premise](../hs-pair/sparse.md) at this
inverse-polylogarithmic density, (3) thus costs near-linear probes
with free arithmetic, taking $L=\sqrt{2\ln(8qn)}$. Exact bounded products
then use the separate [row-sum implication](../hs-safe/align.md)
of the prescribed-half premise.

In the [charged model](../kh-sprint-2026-12-19/h1/scan.md#statement)
each step combines at most $n/s+1$ rough words and uses arrays of width
at most $t$. In (4) use denominator $(bn)^j$ after $j$ steps with an
integer clip threshold. Numerators have $O((N+1)\log(bnC))$ bits. Split
these into signed binary digits by comparisons for raw products and
recombine exactly. Retain $B_J X$ before using real coefficients $c$,
and update $Bx$ by addition. Thus no arbitrary-real product is needed,
and the final reports cost two signed forward products in the local test.
Every other cost, including forming small Grams and the trial comparisons,
is $\widetilde O(n)$ in total, apart from the stated primitives.

For a boundary take $n=h_0^2=16^k$, $F=W_n$, $R,T$ the first and next
$h_0$ rows in binary order. Write a column as $(r,j)$ of low and high
labels of size $h_0$, ordered physically with equal $r$ together.
Let $\chi(j)$ be the low-bit sign of $j$. Set $D_{rj}=\chi(j)p_j$
where $p$ is positive on the first $l=2\sqrt{h_0}$ labels and negative
elsewhere. This $D$ is balanced. Columns of $B$ are identical for each
$(r,p_j)$ and orthogonal across these classes, with $\mu=1/h_0$.
The two Gram eigenvalues per $r$ are $l/h_0$ and $1-l/h_0$.

On consecutive $s$-blocks take a sign constant on the $l$ sites and
balanced on the other $h_0-l$ sites for every $r$. These words cost
$4\mu s$ and can use either orientation per block. The initial
$t$ parts can also follow these block boundaries. In (4) the constant
part shrinks by $f=(1-l/h_0)^j$ after $j$ steps and the balanced part
is fixed. No clipping occurs. Every nonzero combination has quotient
$$
             \frac{Q(v)}{\mu\|v\|^2}
                    =\frac{l^2 f^2}{h_0-l+l f^2}=4-o(1)
$$
through any polylogarithmic number of steps. Here the combination is
within one state, as in the test. These answers to (3) are legal for
$L\ge2$. It does not follow that a solver must choose them.

Even the sharp indicator condition on the lift allows such choices at
large orders. On an $s$-block multiply a common word on the high labels
by signs on the $s/h_0$ low labels with raw Walsh peak at most
$\sqrt{2s/h_0}$. Use the quadratic sign $(-1)^{x\cdot y}$ on equally
many bits and ignore one bit if necessary. Summing first in $y$ gives
this bound, since each aligned block is a binary coset. On the $h_0$
high labels start with the same quadratic sign of sum $\sqrt{h_0}$,
make the first $l$ signs positive and balance the remainder. This costs
at most $l+(\sqrt{h_0}+l)/2$ flips. The new word has raw Walsh peak
at most $8\sqrt{h_0}$, or $12\sqrt{h_0}$ after multiplying by $\chi p$
by comparison with the negative character modulation. Thus the two raw
peaks and the peak on the lift with no filler are at most $12\sqrt{2s}$.

**A further trial.** One adaptive scalar correction removes this failure.
For a seed $z$ on a part, let $g=B_J^\top B_J z$. Try $v=z-cg$ where
$c=\|g\|^2/Q(g)$ for $g\ne0$, the minimizer of $Q(z-cg)$. Test the
actual box, length and energy in (5) after scaling by $C\sqrt t$.
Products on $g$ use signed digits as above. Here $g$ is $l/h_0$ times
the constant part of $z$, so this trial retains the entire balanced
part and has zero energy. Simpler still, balancing both classes in the
original word gives a full sign of cost zero. The single correction
does not give the same cancellation for a mixture of different
positive eigenvalues. A general way to treat those mixtures remains open.

Here is the first support at $n=256$ with two parts. This checks the
quotients and correction only, outside (2) and the large-order peak bound.
It prints `4 8/5 0` twice.

~~~sh
python3 -B - <<'PY'
from fractions import Fraction
from itertools import product
h = 16
cols = list(product(range(h), repeat=2))
def sign(x):
    return (-1)**x.bit_count()
A = [[sign(y & (r+h*j)) * (1 if y<h else sign(j&1)*(1 if j<8 else -1))
      for r,j in cols] for y in range(2*h)]
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def energy(x):
    return Fraction(sum(dot(row,x)**2 for row in A), 512)
def ratio(x):
    return h*energy(x)/dot(x,x)
ys = []
for part in (0,1):
    z = [int(r//8 == part)*(1 if j<8 else sign(j&1)) for r,j in cols]
    y = [dot(row,z) for row in A]
    g = [Fraction(dot(col,y),512) for col in zip(*A)]
    w = [a-b for a,b in zip(z,g)]
    c = dot(g,g)/energy(g)
    v = [a-c*b for a,b in zip(z,g)]
    assert all(dot(y,old)==0 for old in ys)
    ys.append(y)
    assert c==2 and dot(v,v)==64 and max(map(abs,v))==1
    assert (ratio(z),ratio(w),ratio(v))==(4,Fraction(8,5),0)
    print(ratio(z),ratio(w),ratio(v))
PY
~~~
