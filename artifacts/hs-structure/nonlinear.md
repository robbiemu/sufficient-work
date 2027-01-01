# Choosing columns after a bad score

Let $A$ be a sign Hadamard, $H=A/\sqrt d$, $d=2k$, and let $J,R$ be
arbitrary halves of the inputs and outputs. Use the notation of the
[two-column test](halves.md#two-columns-with-opposite-scores),
$$
 C=H^\top(I-2P_R)H,\qquad B=C_{J,J},\qquad W=C_{J,J^c},\qquad
 \Gamma x=(x,\sqrt2 H_{:,J}x).
$$
In particular $B$ has zero diagonal, $\|B\|_{\rm op}\le1$ and
$WW^\top=I-B^2$. We seek the [motion direction](../hs-transcripts/motion.md)
on these halves, with $0<\nu\le1$ inverse polylogarithmic,
$$
 \|\Gamma v\|_\infty\le1,\qquad \|v\|^2\ge d/\mathrm{polylog}(2d),
 \qquad v^\top Bv\ge-2\nu\|v\|^2.                               \tag{1}
$$

We give a deterministic algorithm under a condition on the **concentration
of columns**. It permits arbitrary spectra and unknown low-rank terms on
both sides of the transform. The rank bound and the entry bounds below
are promises. The algorithm does not need the decompositions. The score
inequality below needs no such promise. We use the
[row orthogonalization idea](spans.md#extracting-a-vector-with-bounded-products)
after picking sources from the observed rows. The source choice can
leave the starting spaces in the [fixed-span obstruction](spans.md).

## Two arrays

Take $n_0=\lceil 1600\nu^{-2}\ln(2d)\rceil$ and use the polynomial
$$
 F(\lambda)=\Pr\!\left[\operatorname{Bin}\left(n_0,(1+\lambda)/2\right)
                \ge n_0(1/2-3\nu/8)\right],\qquad L=F(B)W.
$$
It lies in $[0,1]$ on $[-1,1]$. For $\delta=(2d)^{-20}$, it is at
least $1-\delta$ on $[-\nu/2,1]$ and at most $\delta$ on $[-1,-\nu]$
by the binomial tail bound. In particular
$$
              L^\top(B+\nu I)L\succeq-\delta^2 I.                  \tag{2}
$$

Use known polylogarithmic upper bounds $K\ge1$ and $r\ge0$. A sufficient
condition is that each of $\Gamma B,\Gamma L$ be a sum of a matrix of
rank at most $r$ and a matrix with the respective entry bounds
$$
             K/\sqrt d,\qquad K\|L e_q\|/\sqrt d
                    \quad\text{in column }q.                      \tag{3}
$$
All entry bounds are in absolute value. The second bound allows
vanishing columns. A version requiring only part of one array is
specified below. For all sufficiently large $d$ the cost is
polylogarithmically many bounded integer products by $A,A^\top$ and
$\widetilde O(d)$ other work. The algorithm can check its answer even
when (3) is unknown.

### A score or a row of large norm

For any $j\in J$ put $x=B e_j$ and $s(x)=x^\top(B+\nu I)x$. Then
$$
                  6\|L^\top e_j\|^2\ \ge\ \nu/2-s(x).             \tag{4}
$$
Indeed the scalar inequality behind (4) is
$$
 6(1-\lambda^2)F(\lambda)^2
       \ge \lambda(1-\lambda^2)+\nu(1/2-\lambda^2).
$$
For $\lambda<-\nu/2$ the right side is nonpositive. Otherwise it is
at most $3(1-\lambda^2)/2$ and $F\ge1/2$. Take the $j$th diagonal
entry of the resulting matrix inequality, using $B_{jj}=0$ and
$LL^\top=(I-B^2)F(B)^2$.

Thus each column with $s(x)<\nu/4$ points to a row of $L$ with squared
norm at least $a=\nu/24$. A row of large norm by itself might only
give a column of norm of order $1/\sqrt d$ by taking its largest entry.
We inspect several such rows together.

### Counting large residuals

We use the following elementary [volume argument](../hs-transcripts/learned-errors.md#the-number-of-failed-checks).
Suppose vectors of norm at most two each have distance at most $h/8$
to the same space of dimension at most $r$, where $1/d\le h\le1$.
If each has distance at least $h$ to the span of its predecessors,
their number is at most
$$
                   N=\lceil 12(r+1)\log_2(2d)\rceil .
$$
For $l$ vectors the volume is at least $h^l$ by orthogonalization.
Expand the determinant in their span after splitting each vector into
its projection onto the common space and its error, then projecting
both terms into the span. Terms using more than $r$ common-space
vectors vanish. Each other term is at most $(h/8)^l(16/h)^r$ by the
product of norms. Thus $4^l\le(16/h)^r$.

## The algorithm

Put
$$
 b=\frac{a}{256K^2},\qquad t=\lceil8N/b\rceil,\qquad
 m=\lceil4(t+N)/a\rceil .
$$
All these counts are polylogarithmic. Work at widths where $2m\le k$
and the thresholds used below are between $1/d$ and one.

Inspect the first $2m$ columns $B e_j$ on $J$ and compute their scores.
If at least $m$ have $s(B e_j)\ge\nu/4$, take the first $t$ of those
as the columns of $U$. In this case only the bound (3) for these
columns of $\Gamma B$ is needed.

Otherwise take the first $m$ indices failing that test as $S$. Obtain
the rows $M=L_{S,:}$ by applying $L^\top$ to their coordinate vectors.
Now only the bound (3) for the columns of $\Gamma L$ at indices $q$
with $M e_q\ne0$ is needed.

* Repeatedly choose a column $M e_q$ of largest distance to the span
  of those already chosen, breaking ties by index. For each choice,
  measure the whole column $L e_q$. Keep it if $\|L e_q\|^2\ge b$.
  The span includes even the discarded choices.
* Stop with the first $t$ kept columns as $U$, allowing at most $t+N$
  choices. Indeed $\|M\|_F^2\ge ma$ by (4) and $\|M\|_{\rm op}\le1$.
  Projecting off the preceding span removes at most $t+N$ squared
  Frobenius mass. Since there are $k=d/2$ columns, the largest residual
  norm is at least $h=\sqrt{ma/d}$.
* For a discarded choice the entry-bounded part of $M e_q$ has norm
  at most $K\sqrt{mb/d}=h/16$. Thus all discarded columns lie within
  $h/8$ of one space of dimension at most $r$. Each still has residual
  at least $h$ against just its discarded predecessors. The volume
  argument permits at most $N$ discards.

In both cases compute $\Gamma U$. Process its rows in order in
$\mathbb R^t$, retaining a row when its distance to the preceding
retained span exceeds $h_*=8K\sqrt{t/d}$. Their norms are at most
$\sqrt3$ since $\|U\|_{\rm op}\le1$. The entry-bounded part of every
row has norm at most $h_*/8$ by (3). Thus at most $N$ rows are
retained. On an orthonormal basis of the orthogonal complement,
every member $z$ has $\|\Gamma U z\|_\infty\le h_*$.

For columns of $B$, the sum of $s(Uz)$ over this basis is at least
$t\nu/4-2N$, by taking the trace and charging at most two per removed
dimension. Some $y=Uz$ has $s(y)\ge\nu/8$ and $\|y\|^2\ge\nu/16$.
For columns of $L$, the sum of $\|Uz\|^2$ is at least $tb-N$ by
the same trace argument. Some $y=Uz$ has $\|y\|^2\ge b/2$ and
$s(y)\ge-\delta^2$ by (2), with $\delta^2\le\nu b/2$ for sufficiently
large $d$. In either case use $v=y/h_*$. This proves
(1), with
$$
                      \|v\|^2\ge\frac{d b}{128 K^2 t}.
$$
If a count is exceeded or a check fails, the procedure may report
failure on an unpromised instance.

### Products and precision

On a bounded integer vector, a block of $dC$ uses one product in each
orientation with a public sign change and restrictions. In the
[exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement),
find integer thresholds by comparisons. One can evaluate the
binomial polynomial exactly on the required columns. Expand its tail
using the two commuting integer maps $dI\pm dB$ with common denominator
$(2d)^{n_0}$. Each has operator norm at most $2d$. Even evaluating each
term separately requires only polylogarithmically many applications and
the integer numerators, including the extra factor $dW$ or its transpose,
have $O((n_0+1)\log(2d))$ bits. Split integer arguments into binary
digits by comparisons and subtractions, then add the scaled product
results. This uses only polynomially bounded integer products. The
counts include the initial scores and both orientations of $L$.
Form $BU$ and $\Gamma U$ column by column in this way before taking
real linear combinations, so the final tests need no real products
by the unknown table.
All remaining work on the tall or wide arrays uses
$O(d\,\mathrm{poly}(m,t,n_0))$ exact-real operations, including the scans
for the largest residuals. No singular vectors or hidden subspaces are
given as data.

## A common spike in many columns

Here is a sign-table family where a polynomially long prefix can give
only zero or short answers in the [individual column test](halves.md).
The algorithm above works for either of two input orderings. In the
first ordering it can find a useful source outside a long initial
segment of $J^c$.

Take any two normalized sign Hadamards $M_0,M_1$ of order $n$ with
positive first row and column. Choose any set $A_0$ of $\lfloor n^{2/3}\rfloor$
row indices. Write $s=n/|A_0|$ and
$$
 u_*=\frac{1_{A_0}-\mathbf1/s}{\sqrt{|A_0|(1-1/s)}},\qquad
 z_i=M_i^\top u_*\quad(i=0,1).
$$
Both $z_i$ have first entry zero and peak at most $1/\sqrt{s-1}$,
by summing the nonconstant columns over $A_0$.
There is a permutation matrix $P$ preserving
$A_0$ and its complement such that
$$
         T=M_0^\top P M_1=e_0e_0^\top+z_0 z_1^\top+G,\qquad
         \|G\|_{\max}\le16\sqrt{\ln(2n)/n}.                       \tag{5}
$$
Indeed choose independent uniform permutations inside the two sets.
The mean permutation is projection onto vectors constant within each
set, spanned by $\mathbf1/\sqrt n,u_*$. For any entry of $T$, expose successive
images under the permutation. Two possible choices at one step have
completions paired by exchanging two images, changing the entry by
at most $4/n$. Each increment of the conditional mean is therefore
bounded in magnitude by $4/n$. The conditional exponential moment
bound for a centered variable in $[-4/n,4/n]$ gives two-sided tail
$2\exp(-nu^2/32)$ at $u$. A union bound proves (5).

Set $d=8n$, $U_0=W_4\otimes M_0$, $V_0=W_4\otimes(PM_1)$ with
normalized order-four Walsh $W_4$, and use
$$
 H=2^{-1/2}\begin{pmatrix}U_0&V_0\\ U_0&-V_0\end{pmatrix},\qquad
 R=\text{bottom half}.
$$
The two input sides are called $u,v$ and each has four blocks
$c=0,1,2,3$ of length $n$. The matrix $C$ exchanges sides, mapping
from $v$ to $u$ by $I_4\otimes T$ and back by its transpose.
On block zero put just $u$ in $J$, on block one neither side, on
block two both sides, and on block three put a half $I$ of $u$ and
a half $Q$ of $v$ in $J$.

* Put the $u$ positions of block zero first in $J$. All their $B$
  columns vanish. The measured rows of $L$ are supported on the
  $v$ positions of block zero, where the map is $F(0)T$ onto the
  live $u$ positions. Those columns have norm $F(0)$ and output
  entries of magnitude $F(0)/\sqrt d$ before the $\sqrt2$ factor,
  since $HC=(I-2P_R)H$. Thus the required part of (3) follows from
  (5) with $r=2$ and $K=O(\sqrt{\ln(2d)})$. The first $2n$ positions
  of $J^c$ could all be in block one, where even $W$ vanishes.
* Alternatively put the $u$ positions of block two first in $J$.
  Each $B$ column there has norm one and unshifted score zero,
  being supported only on the opposite side. The same proof with
  $T^\top$ verifies the needed part of (3) for $B$.

To force the common spike, specialize to $n=2^{3l}$ and $s=2^l$.
Let $M_i=Y_i\otimes X_i$ for any such sign Hadamards of orders
$s,s^2$, and take $A_0=\{0\}\times[s^2]$. Summing the first row of
$Y_i$ against the column sums of $X_i$ gives
$$
    z_0=z_1=1_{D_0}/\sqrt{s-1},\qquad
    D_0=\{(c,0):c\ne0\}.
$$
In either ordering put the labels in $D_0$ first within the
initial block. For large $d$, $s-1\ge2m$. In the second ordering
every initial column on these labels has peak at least $1/(2(s-1))$
by (5). In the first ordering the first pivot also has its label in
$D_0$, since on the
observed rows every entry there is larger in magnitude than all those
outside $D_0$. Even if these same $s-1$ opposite labels were
supplied initially, scaling any one of the individual $T$ columns to
the cube gives squared length at most $4(s-1)^2$. In contrast, the
difference of two of these columns removes the entire $z_0 z_1^\top$
term, has squared norm two and peaks $O(\sqrt{\ln(2d)/d})$ in both
bases. The algorithm needs no description of which combinations cancel.
Placing $J$ first in the physical input order also defeats the two
[sparse attempts](halves.md#two-attempts-with-sparse-signs) at large
orders. Each gives constant signs on its initial segment, all within
one $u$ block, and the first row sees every one with the same sign.

### Mixed singular values and large absolute row sums

The last block can ensure both features at once. Put $S_0=T_{I,Q}$
and take independent uniform halves $I,Q$ for this argument. Then
$$
 \mathbb E\operatorname{tr}\!\left[S_0S_0^\top(I_{\rm id}-S_0S_0^\top)\right]
     =\left(\frac{n}{4(n-1)}\right)^2
                     \left(n-\sum_{ij}T_{ij}^4\right).
$$
Here $I_{\rm id}$ denotes identity. The trace sums
$|\sum_{j\in Q}T_{ij}T_{i'j}|^2$ over $i\in I,i'\notin I$ since
$T P_Q T^\top$ is a projection. A distinct ordered pair crosses this
cut with probability $n/(4(n-1))$. For a zero-sum array the expected
square of its sum over $Q$ is that same fraction times its squared
norm, by expanding and using the probabilities of including one or
two given positions. Column orthogonality gives the formula.
Outside the constant anchor the entries of $T$ are $O(1/s)$ by (5),
so the expectation is $(1+o(1))n/16$.

With probability tending to one the off-diagonal entries of
$M_0 P_I M_0^\top$ are $O(\sqrt{\ln(2n)/n})$, by the same permutation
exposure bound applied to a random half of a balanced sign string.
The trace above is at most $n/8$, so we can have this entry bound and
trace at least $n/32$ together. A linear number of squared singular
values $\theta$ of $S_0$ then have $\theta(1-\theta)\ge1/32$.
They give eigenvalues $\pm\sqrt\theta$ in $B$, hence a linear
number of singular values of $H_{R,J}$ away from zero and one.

The off-diagonal squared row sum of $M_0 P_I M_0^\top$ is $1/4$
since its diagonal is $1/2$. Its off-diagonal absolute row sum is
therefore $\Omega(\sqrt{n/\ln(2n)})$. For any top row of $H P_J H^\top$,
adding the absolute values in corresponding top and bottom columns
dominates the absolute contribution from the $u$ side, by the two
opposite signs of the $v$ term. At distinct inner indices only block
three contributes on the $u$ side. Summing over the four outer indices
restores the full absolute value of the entry of $M_0 P_I M_0^\top$.
Thus the [small absolute row sum bound](../hs-transcripts/source.md#a-restricted-flat-input-with-arbitrary-weights)
need not hold here.

### A finite cancellation and a boundary

Take $M_0=M_1$ normalized Walsh at $n=64$ and write a label as $16h+x$,
$0\le x<16$.
Fix $h=0$ pointwise and rotate $h=1,2,3$ by the $x$th digit of
$2221001110022010$, starting at digit zero. The following exact
calculation checks the cancellation on block zero. Run with Python 3.

~~~python
digits = "2221001110022010"
def perm(j):
    h, x = divmod(j, 16)
    return x if h == 0 else x + 16 * (1 + (h - 1 + int(digits[x])) % 3)

def sign(i, j):
    return (-1) ** bin(i & j).count("1")

def column(j):
    return [sum(sign(i, g) * sign(j, perm(g)) for g in range(64))
            for i in range(64)]

p, q = column(16), column(32)
v = [a - b for a, b in zip(p, q)]
assert [max(map(abs, u)) for u in (p, q, v)] == [24, 24, 20]
assert sum(a*a for a in v) == 8192
assert max(abs(sum(sign(i, g) * v[g] for g in range(64)))
           for i in range(64)) == 128
~~~

The two columns are in units of $1/64$. Placing $v/20$ on the live
$u$ slice of block zero gives squared norm $8192/400$, input peak
one and scaled output peak $128/(20\sqrt{256})$. The score is zero.
This checks the cancellation alone at small order.

Set $P$ to identity with equal Walsh factors at increasing orders,
and use the first ordering. Then the
active $L$ columns are scaled coordinate vectors. Any combination of
$t$ of them inside the input cube has squared norm at most $t$. The
column and row tests can stop with failure on this Walsh example.
The rank and spread hypothesis excludes this case for the selected
columns. An algorithm for all halves, the cost of bounded products on
raw tables, and unrestricted
[HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) remain open.
