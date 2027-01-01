# Choosing a circulant column by checking a short list

Keep the supplied sign Hadamard $A$ of order $d$ and put $H=A/\sqrt d$.
Fix any ordered nonempty input set $J$ of size $k$ and any half $R$ of
the outputs. Set $D=2P_R-I$ and $Z=H_{:,J}^\top D H_{:,J}$.
Trace zero guarantees a nonpositive score somewhere in every complete
orthogonal basis. We construct a short list, allowing a different real
orthogonal circulant on $J$ at each trial. A column meets the score
tolerance of the [motion request](../hs-transcripts/motion.md#paying-for-a-list)
under a promise on the rows.

**Flat case.** Supply a dictionary of $\widetilde O(d)$ real rows $b$
on $J$ of norm at most $\sqrt k$, by a linear circuit of size
$\widetilde O(d)$ with a known common rational denominator of
polylogarithmic bit length. The realized matrix must be rational.
Internal gates may use exact reals. Assume every raw row restricted to
$J$ has some representation
$$
 A[p,J]=\sum_b c_b b+e+v,\qquad
 \sum_b |c_b|\le K,\quad \|e\|_1\le K\sqrt k,\quad v\in V.              \tag{1}
$$
Only the bounds $K\ge1$ and $r\ge\dim V$ are needed. The space $V$,
coefficients, errors and row correspondences may all be unknown.
Let $K,r,1/\nu$ be polylogarithmic in $2d$ with $0<\nu\le1$.

A deterministic algorithm returns the first column $q$ of a real
orthogonal circulant of order $k$ satisfying
$$
 \sqrt k\|q\|_\infty,\quad \sqrt d\|H_{:,J}q\|_\infty
 \ \le\ \mathrm{polylog}(2d),\qquad q^\top Zq\le\nu .                 \tag{2}
$$
The construction uses polylogarithmically many forward products by
$A$ on polynomially bounded integers and $\widetilde O(d)$ further work
including scalar probes in the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement).
Charge production of the dictionary separately. Every returned column
is checked. The algorithm may report failure outside the promise.
The list works for **all** output halves, with the selection made after
seeing $R$. No full product of $H_{:,J}$ with a circulant is needed.
The [shifted row version](#learning-whole-orbits) starts without a
dictionary. It allows unknown independent cyclic offsets on the rows
and a common hidden space after alignment.

There is also a [bank version](#learning-from-failed-checks) giving the
general scored move and sharp HS under a related promise and cheap
bounded products. The main tool is a way to protect **every pair** of
dictionary rows at once. This permits a polylogarithmic total coefficient
bound even when a single template at small entrywise error is unavailable.

robbiemu proposed revisiting circulants. The side discussion with
ChatGPT 6.3 Pro suggested the auxiliary basis and the trace test in
the [brief](../../records/7725d63d-4908-428d-8d3e-359e672a6b75.md).
The OpenAI Codex investigation agent developed the pairwise calculation
and the selection argument here. They combine the
[joint phase computation](../h-circulant/joint.md),
[row combinations](../hs-transcripts/atoms.md) and
[learning from failed checks](../hs-transcripts/learned-errors.md).
The [complete-orbit argument](../h-circulant/uniform.md) averaged a
bank's weights over cyclic shifts. Here we average tested second moments
over phase choices. No flat sign word or existence premise about one is used.

## A list preserving all inner products

Let $G$ be an $n\times k$ rational matrix of row norms at most one,
$n\ge k$, given by a linear circuit of size $S$ counting wire incidences,
with $B=C G$ integral for a known positive integer $C$ of
polylogarithmic bit length. In this lemma logarithms can use $2n$,
or $n$ can be padded with zero rows up to the ambient size.
For $0<\eta\le1$ with $1/\eta$ polylogarithmic, construct
$T=\mathrm{polylog}(2n)$ sign vectors $z_t$ of length $k$ such that
$$
 \max_{i,j}\left|
 \frac1T\sum_t (Gz_t)_i(Gz_t)_j-(GG^\top)_{ij}
 \right|\le\eta .                                                    \tag{3}
$$
The deterministic cost is $\widetilde O(S+n)$ arithmetic operations.

We use the [capped sign merge](../kh-sprint-2026-12-19/h1/scan.md#2-an-exactly-capped-polynomial-in-a-merge-tree)
in the [rational circuit implementation](../h-circulant/balance.md#the-direction-operation).
For integer $L=\lceil\ln(256n)\rceil$ put $F=16\cdot10^4L^5$.
Pad to $n$ columns. The cap part gives $\|Gz\|_\infty\le F$ using
polylogarithmically many common block queries. These are unweighted.
Given any signed matrix $W$, the same merge gives
$$
 \sum_{ij} W_{ij}(Gz)_i(Gz)_j\le \sum_{ij}W_{ij}(GG^\top)_{ij}        \tag{4}
$$
if we can compare two proposed block energies per level. Indeed use
the energy $\sum_U y_U^\top W y_U$ with $y_U$ the signed sum of
columns of $G$ in block $U$. A proposal merges children $x,y$ into
$x+\tau y$. Simultaneously reversing every proposed $\tau$ preserves
the cap test. The two energies average to the old one by cancellation
of both cross terms. The singleton energy is the right side of (4).

Use positive integer weights $W^+_{ij},W^-_{ij}$ initially one.
Set
$$
 M=F^2+1,\quad h=\lceil 4M^2/\eta\rceil,\quad
 T=\lceil 2h\ln(2n^2)/\eta\rceil .
$$
At each step take $W=W^+-W^-$, find $z$ by (4) and update with
$u=Bz$, $S_0=BB^\top$ as follows.
$$
 W^\sigma_{ij}\gets W^\sigma_{ij}
 \big(h C^2+\sigma(u_i u_j-S_{0,ij})\big),\qquad \sigma\in\{+1,-1\}.
                                                                        \tag{5}
$$
For the analysis only, divide all weights by $(h C^2)^t$ after $t$
steps. The normalized update factors are $1+\sigma X_{ij}/h$ with
$X_{ij}=(Gz)_i(Gz)_j-(GG^\top)_{ij}$ of magnitude at most $M$.
The normalized sum never increases by (4). For each sign of each
pair, $\ln(1+x)\ge x-x^2$ at $|x|\le1/2$ gives
$$
 \left|\frac1T\sum_t X_{ij,t}\right|
 \le \frac{h\ln(2n^2)}T+\frac{M^2}h\le\eta .
$$

### Computing a dense signed objective

Use the [Chinese remainder construction and remainder tree](../kh-sprint-2026-12-19/h1/crt.md#charged-construction-and-decoding).
Choose pairwise coprime prime powers $p_i$ just above $2\Lambda$,
where
$$
 \Lambda=2n k^2 C^2\big((h+M)C^2\big)^T.
$$
Write $P=\prod_i p_i$ and $E_i\in[0,P)$ for the integer with residue
one at $i$ and zero elsewhere. Keep **one integer per column per sign**,
$w^\sigma_j\equiv W^\sigma_{ij}\pmod{p_i}$ for every $i$, initially
one. Compute $g=B^\top E$ and $b=Bg$ once. Thus $b_j$ codes the
$j$th column of $S_0$. Use the linear circuit and its transpose on
the indicated exact registers.

For each proposed partition with signed indicators $s_U$ of its
blocks, form the single integer
$$
 Y=\sum_U (s_U^\top g)
      \big(s_U^\top B^\top(w^+-w^-)\big).                              \tag{6}
$$
One transposed application and summation over disjoint supports
suffice. The centered residue at $i$ is exactly
$$
 \sum_{U,j} (Bs_U)_i W_{ij}(Bs_U)_j.
$$
Indeed $|(Bs_U)_i|\le C|U|$ counting unpadded positions and
$\sum_U|U|^2\le k^2$. Equation (5) bounds each weight by
$((h+M)C^2)^T$, giving the stated $\Lambda$. Decode the $n$ residues
and add them to get $C^2$ times the energy for comparison.

Update all columns of the weights by ordinary integer multiplication
$$
 w^\sigma_j\gets w^\sigma_j\big(h C^2+
              \sigma(u_j E^\top u-b_j)\big).
$$
Symmetry of $S_0$ gives (5) in each residue. There is **no reduction
per column**. Each factor has magnitude at most
$(h+2nk^2P)C^2$, since $|u_i|\le kC$. Thus the weights have
$O(T\log(2(h+2nk^2P)C^2))$ bits, and (6) adds only
$O(\log(2nkCP))$ bits up to absolute factors.
Each $p_i$ has polylogarithmic bit length and $\log P=\widetilde O(n)$.
The cited tree constructs the $E_i$ in $\widetilde O(n)$ operations.
For (6) one comparison division by $P$ at the root costs at most
linear work in the displayed bit bound by doubling and subtraction.
Each tree level thereafter costs $O(\log(2P))$.
These charges include all appearances of the dense objective.
The separate unweighted cap queries use the cited rational
implementation with their own moduli. In particular no packed
integer is sent to an unknown Hadamard product routine. This proves
(3) in the arithmetic model. Its long registers can use far more
than near-linear total storage in bits.

## Turning the signs into circulant columns

Let $f_i$ be any dictionary of unit or shorter rows on $k$ positions
including the coordinates. We will use (3) to produce vectors $x_t$
of norm $\sqrt k$ with
$$
 \max_{ij}\left|f_i^\top
    \left(\frac1T\sum_t x_t x_t^\top-I\right) f_j\right|\le\delta,    \tag{7}
$$
where we identify rows with column vectors in inner products.
Each $x_t/\sqrt k$ is the first column of an exactly orthogonal
real circulant.

Use the unnormalized negative-exponent DFT. For a real vector $z$
on frequencies, assign multipliers $\lambda_a=z_a$ at the real modes
$0$ and, if present, $k/2$. For $1\le a<k/2$ put
$$
 \lambda_a=(z_a+i z_{k-a})/\sqrt2,\qquad
 \lambda_{k-a}=\overline{\lambda_a}.
$$
Set $Lz=\sqrt k\,\mathrm{IDFT}(\lambda)$. This real linear map is
orthogonal by Parseval since $\sum_a|\lambda_a|^2=\sum_a z_a^2$.
For sign $z$ all multipliers have modulus one, as required for
orthogonality of the circulant.

For a rational circuit dictionary $F_0$ stacking the $f_i$, take
$G$ to approximate $F_0L/2$ and use $\eta=\delta/8$. Pad the number
$n$ of rows up to at least $\max(d,k,\lceil1/\delta\rceil)$.
We use
the [dyadic chirps and exact output construction](../h-circulant/phase.md#a-charged-construction-for-arbitrary-lengths)
with precision parameter $(10n)^{-24}$.
Round the chirp factors and scalar normalizations before composing
the circuit. The chirp identity writes a Fourier entry as a product
of three unit factors, the middle one indexed by a difference, so
the middle operation is a convolution. The entry errors in $L$ can
be made below $(10n)^{-20}$ with common denominators of $O(\log n)$
bits. The resulting $G$ has row norms at most one.

For output at arbitrary $k$ take a unit square root of each
nonreal-mode multiplier with nonnegative real part and write it as
$(1+i t_a)/(1-i t_a)$ with $|t_a|\le1$. Use opposite $t$ on mates
and zero on real modes. The cited construction approximates the
inverse transform of $i t$ and antisymmetrizes to get a real skew
circulant $B_0$. Square $(I+B_0)(I-B_0)^{-1}$ and apply the real-mode
signs separately. This gives an exactly orthogonal circulant with
operator error below $(10n)^{-18}$ by the Lipschitz bound there.
The inverse uses fast polynomial extended Euclid modulo $X^k-1$.
All this costs $\widetilde O(k+\log n)$ per vector. Take $x_t$
from these exact outputs. A rational circuit approximation to
$F_0$ with row errors below $(10n)^{-20}$ works too. Indeed the
row errors of $2G$ relative to $F_0L$ are below $(10n)^{-18}$
since the operator error of the approximate $L$ is at most
$k(10n)^{-20}$. Thus $|(F_0 x_t)_i-2(Gz_t)_i|\le
2\sqrt k(10n)^{-18}$. The errors in each product of two such
scalars and in the row inner products together cost at most
$10(k+1)(10n)^{-18}<\delta/2$. Multiplying the error in (3) by
four proves (7).

In particular every $a$ representable as $\sum_i c_i f_i$ with
$\sum_i|c_i|\le B_*$ has empirical squared norm error at most
$B_*^2\delta$, by expanding the square. All such representations
are protected simultaneously.

## Learning from failed checks

We give the bank case including (1). Write $u_i$ for normalized
inputs or zeros, $1\le i\le m\le d$. Use at most $2m$ labels
with known $U,V_0$ such that $|U_j|+|V_{0j}|\le |u_{ij}|$ for
the label's $i$. Test on $J$ the rows
$$
 a=(U+V_0\odot a_p)|_J,\qquad a_p=A[p,:].
$$
The bank promise is a raw dictionary as in (1) on $d$ positions
with $\max_i\|u_i\odot b\|\le1$ for every atom. Assume a known
bound of polylogarithmic bit length on entry magnitudes. Replace
the error bound of (1) by $\max_i\|u_i\odot e\|_1\le K$.
Use the same common space $V$ for all raw rows. The flat case
takes $u=V_0=1_J/\sqrt k$, $U=0$ and pads the dictionary and
the witnesses by zero off $J$, absorbing the unused entries of
$a_p$ in $e$.

Start with no learned rows. Include as atoms for (7) every
coordinate and, for every label, the restrictions of
$$
 U,\qquad V_0\odot b,\qquad V_0\odot a_p\quad(p\text{ learned}).
$$
All have norm at most one. There are $\widetilde O(md)$ rows and
the circuit costs $\widetilde O(md)$ by one dictionary application
per label plus the explicit learned rows. For real label data
round $U,V_0$ to a common dyadic grid finer than
$(10n)^{-24}/(1+\max_b\|b\|_\infty)$ using the supplied upper
bound. This gives the row precision required above with
polylogarithmically many comparisons per entry.

Set
$$
 X=2d(K+1)(r+1),\quad N=\lceil100(r+1)\ln X\rceil,\qquad
 B_*=(1+2K)(1+2\sqrt N),\qquad \delta=\epsilon/(4B_*^2)
$$
for any requested inverse-polylogarithmic $0<\epsilon\le1$.
Compute (7). Check on every actual test the signed difference
$$
                  \frac1T\sum_t(a^\top x_t)^2-\|a\|^2.              \tag{8}
$$
Use estimates accurate to $\epsilon/8$ and accept if their absolute
values are at most $\epsilon/2$. Otherwise read one offending raw
row, append it to the learned rows for **all** labels and retry.
A failing test could not have price at most $B_*$.

For the cost, apply $A$ to $V_0\odot x_t$ padded by zero and to
$2U\odot V_0$ restricted to $J$ for the cross term in $\|a\|^2$.
The other norm terms are known since $a_{pj}^2=1$. Round each
argument to denominator $\lceil 10^4 d^3/\epsilon\rceil$.
The scalar errors are at most $d$ divided by this denominator,
and the exact projections are bounded by $\sqrt k$. This gives
the stated accuracy even after squaring and averaging.
Each iteration takes $\widetilde O(m)$ bounded forward products
and $\widetilde O(md)$ other work.

### Why the same row need never be matched to a template

Fix witnesses to the bank promise. Put $w_j=\max_i|u_{ij}|$,
and for the $l$th learned row write $h_l=w\odot v_l$ for the
hidden component. These vectors lie in a common space of dimension
at most $r$ and satisfy $\|h_l\|\le (1+2K)\sqrt m$ by bounding
each $\|u_i\odot v_l\|$ and summing squares. For any label the
hidden contribution of a past row is a combination of current
atoms of price at most $1+2K$. Indeed subtract its template
and its error from the learned row after scaling by $V_0$.
The error uses only coordinate atoms.

Suppose a new $h_l$ has a representation
$$
 h_l=\sum_{j<l}\alpha_j h_j+z/\sqrt d,\qquad
 \sum_{j<l}|\alpha_j|+\|z\|\le 2\sqrt N .
$$
Multiply by $V_0/w$ with zero at $w_j=0$, and restrict to $J$.
The last term now costs at most $\|z\|$ in coordinate atoms.
Adding the new row's own template, error and $U$ gives total
price at most $B_*$, contradicting failure.

On the hidden space put $M_l=d^{-1}I+\sum_{j<l}h_jh_j^\top$.
If $h_l^\top M_l^{-1}h_l\le1$, take
$\alpha_j=h_j^\top M_l^{-1}h_l$ and $z=M_l^{-1}h_l/\sqrt d$.
Their squares sum to at most one, so the forbidden representation
holds for $l\le N$ by Cauchy–Schwarz. Each insertion therefore
more than doubles the determinant. After $N$ insertions its
ratio to the initial determinant would exceed $2^N$, yet it is
at most
$$
                  (1+dN(1+2K)^2m)^r\le X^{7r}<2^N,
$$
since $m\le d$ and $1+101X^2\ln X\le X^7$ for $X\ge4$.
Dimension zero allows no insertion.
This proof is independent of which label exposed a failure.
The algorithm never computes the witnesses. Bound the retries by
$N$ and report failure on exhaustion.

## Learning whole orbits

Here is a second promise giving the same bounds. Start with no
templates. Give a public group $\mathcal G$ of signed permutations
of the $d$ input positions with the following operation. For any
one observed raw row $a$, build in $\widetilde O(d)$ work a linear
circuit of size $\widetilde O(d)$ whose $\widetilde O(d)$ sign rows
include every $\gamma a$, $\gamma\in\mathcal G$. For example take
all cyclic shifts, with one fixed border position if desired. Use
one cyclic correlation with $a$ and repeat the border contribution
at each output. All realized entries in these orbit circuits are
signs.

Suppose there are unknown $\gamma_p\in\mathcal G$ and $v_p$ in
one unknown space of dimension at most $r$ satisfying
$$
      a_p=\gamma_p v_p+e_p,\qquad
      \max_{1\le i\le m,\,\gamma\in\mathcal G}\|u_i\odot\gamma e_p\|_1\le K .       \tag{9}
$$
For flat $J$, $\|e_p\|_1\le K\sqrt k$ on the full row suffices.
In particular the allowed errors can include $O(\sqrt k)$ flipped
signs in each row. Add the entire orbit of each learned row,
scaling and restricting it separately for each label as before.
The actual shifts are never determined.

For the proof let $w_j^*$ be the largest $|u_{i,l}|$ among labels
and positions $l$ reachable from $j$ by the underlying permutations.
This vector is constant on orbits of positions. Put $h_p=w^*\odot v_p$.
Each coordinate has magnitude at most $1+K$ by (9), since a shift
of $\gamma_p^{-1}e_p$ can move the coordinate to a position attaining
the maximum. Thus $\|h_p\|\le(1+K)\sqrt d$ and the same determinant
bound holds with $d$ in place of $m$.

In a proposed representation of the new $h_l$ by past $h_j$, apply
$\gamma_l$, then multiply by $V_0/w^*$ with zeros as before. Each
past term becomes $V_0\odot\gamma_l\gamma_j^{-1}(a_j-e_j)$ and
costs at most $1+K$ by the orbit circuit and (9). The scaled residual
still costs at most $\|z\|$ since $\gamma_l$ is orthogonal. The
current error and $U$ cost at most $K+1$ together. This proves
the same insertion bound and all the list conclusions.

For example take the [dyadic field construction](../h-circulant/recover.md#promise-and-result)
with the columns in multiplicative order off zero. Allow arbitrary
row signs and permutation. The nonzero rows are shifts of one
bordered row up to sign, and the all-ones row adds at most one
dimension. Permuting any $\lfloor\sqrt k\rfloor$ nonzero columns
among themselves preserves the Hadamard property and costs at most
$2\sqrt k$ per row in $\ell_1$. This gives (9) on every support of
size $k$ with $r=2$ and $K=2$. The dictionary of shifts is learned
only if needed. The product cost on a raw table remains separate.

## Spending a successful list

At acceptance the absolute value of (8) is at most $\epsilon$
for every test and likewise for coordinates by (7). These bounds
alone imply $|a^\top x_t|,\|x_t\|_\infty\le\sqrt{2T}$ for each
$t$. In the flat case $a_p|_J/\sqrt k$ is the test and
$q_t=x_t/\sqrt k$. Thus
$$
 q_t^\top Zq_t=\frac1d\sum_p D_{pp}
       \big((a_p|_J)^\top x_t/\sqrt k\big)^2 .
$$
Since $\sum_p D_{pp}=0$, the mean score is at most $\epsilon$.
Take $\epsilon=\nu/4$ and minimize the estimated score. The
preceding product precision bounds the error by $\epsilon/8$
per score, so (2) follows. The peaks have bound $\sqrt{2T}$.
For output probability weights $w_p'$ one can equally choose
a member with weighted mean of these squared projections at
most $1+\nu$.

For the [general scored request](../hs-transcripts/motion.md#paying-for-a-list)
let $G_0=\sum_a w_a aa^\top$ for the supplied probability weights
and $Q=G_0-\operatorname{diag}G_0$. The mean of $x_t^\top Qx_t$
is at most $2\epsilon$ since $\operatorname{tr}G_0\le1$ and (8)
controls the Gram term while (7) controls the diagonal term.
The diagonal can also be evaluated to $\ell_1$ error $\epsilon/8$
by the [transpose product estimates](../hs-transcripts/inertia.md#computing-the-vector-and-spending-a-success)
with increased polynomial precision. For example round each
label's output weights to denominator $\lceil 10^4d^5T/\epsilon\rceil$
before applying $A^\top$ to the cross term. Entry errors in the
diagonal sum to at most $4md^2$ divided by this denominator,
using $|U_j|,|V_{0j}|\le1$. Even multiplied by $2T$ this costs
less than $\epsilon/8$. Minimize the estimated quadratic and set
$v=x_t/\sqrt{2T}$. Then
$$
 \|v\|_\infty,\ \max_a |a^\top v|\le1,\qquad
 \|v\|^2=k/(2T),\qquad v^\top Qv\le(2\nu/k)\|v\|^2 .
$$
Here again $\epsilon=\nu/4$. There is no spectral or residual
box assumption.

For sharp HS one can skip even the diagonal calculation.
Use the successful list at $J=[d]$ in the
[relative walk](../hs-transcripts/converse.md#spending-the-products)
with $\epsilon$ equal to its $\beta$ and $g=T$ there.
Equation (8) and the coordinate errors give precisely the upper
and lower second moments used in that proof. Include $U$ alone
as already done. Pad the circuit dimensions for the largest
allowed learned set so $T$ is fixed throughout. The construction
uses $\widetilde O(m)$ bounded forward products and
$\widetilde O(md)$ further work in total. Thus the original
peak bound follows in charged near-linear time if setup and
these products fit that budget.

## Small checks and boundary

At $k=d=4$ take Walsh in binary order, $R=\{0,3\}$, real modes
both $+1$, and $\lambda_1=(1\pm i)/\sqrt2$. The columns are
$$
 q_\pm=\tfrac14(2+\sqrt2,\mp\sqrt2,2-\sqrt2,\pm\sqrt2).
$$
The first two Walsh outputs are $1/2$ for both columns. The last
two are $(0,1/\sqrt2)$ and $(1/\sqrt2,0)$ respectively. The scores
are $1/2$ and $-1/2$ at identical peaks. The changing pair of
phase signs has zero empirical cross term.

To check that cancellation in (6), take $G=I_2$, $C=1$, first
signs $(1,1)$. After (5) the difference of weights is two on
each off-diagonal entry and zero on the diagonal. For this
single comparison moduli $11,13$ suffice. Run with Python 3.

~~~python
E = (78, 66)
w = (2*E[1], 2*E[0])
for t in (1, -1):
    Y = (E[0] + t*E[1]) * (w[0] + t*w[1])
    rows = [(Y+p//2) % p - p//2 for p in (11, 13)]
    assert rows == [2*t, 2*t]
    assert sum(rows) == 4*t
~~~

The minimizing choice is $(1,-1)$ and the two sign samples have
identity empirical second moment. The replay checks the arithmetic
of one reversal.

The following second check uses a rectangular $B$, compares both
proposals with explicit dense sums and carries the unreduced
integers through five updates. For this arithmetic check take
$C=3$, $h=13$ and $M=3$ since there are only two signs.
The small parameters test (5) and (6) alone. The chosen energies
in order are $0,-100,0,-1367552,0$. Run with Python 3.8 or later.

~~~python
from math import prod
B = ((1,2), (2,-1), (1,1))
mods = (7**16, 11**16, 13**16)
assert min(mods) > 2 * (2*3*4*9*(16*9)**5)
P = prod(mods)
E = [P//p * pow(P//p,-1,p) for p in mods]
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def apply(A,x):
    return [dot(row,x) for row in A]
tr = list(zip(*B))
g = apply(tr,E)
b = apply(B,g)
w = [[1]*3 for _ in range(2)]
W = [[[1]*3 for _ in range(3)] for _ in range(2)]
for expected in (0,-100,0,-1367552,0):
    c = apply(tr, [x-y for x,y in zip(*w)])
    def energy(z):
        u = apply(B,z)
        Y = dot(z,g)*dot(z,c)
        rows = [(Y+p//2)%p-p//2 for p in mods]
        assert rows == [u[i]*sum((W[0][i][j]-W[1][i][j])*u[j]
                        for j in range(3)) for i in range(3)]
        return sum(rows)
    z = min(((1,1),(1,-1)),key=energy)
    assert energy(z) == expected
    u = apply(B,z)
    for q,s in enumerate((1,-1)):
        for j in range(3):
            w[q][j] *= 13*9 + s*(u[j]*dot(u,E)-b[j])
            for i,p in enumerate(mods):
                W[q][i][j] *= 13*9 + s*(u[i]*u[j]-dot(B[i],B[j]))
                assert w[q][j] % p == W[q][i][j] % p
~~~

For a larger promise example let $d=g^2$, $g$ a power of four, and use
the [Walsh blocks](../hs-transcripts/atoms.md#paying-for-the-largest-remaining-groups)
with a flat input. Allow each row to agree with some global
Walsh row outside $\sqrt g$ blocks, and to be
any signed inner Walsh row on each changed block. In the dictionary
include global Walsh rows and each single-block Walsh row scaled
by $\sqrt g$. The raw norm of each is $\sqrt d$. Each block change
costs at most $2/\sqrt g$ by subtracting and replacing. Hence
$K=3$ suffices without block labels for the changes. Reversing
$\sqrt g$ entire blocks costs $2\sqrt g$
in normalized entrywise error relative to the starting row.
This illustrates the gain from paying for pairs of atoms.
The cited construction gives genuine sign Hadamards in this class.

One fixed short dictionary cannot cover arbitrary sign Hadamards
under (1). Take $k=d$ and multiply the columns of Walsh by
independent fair signs. With positive probability every normalized
row $a$ has inner product $O(\sqrt{\ln d/d})$ with every normalized
dictionary row, by the sign tail bound and a union bound. For any
choice of $V$, some row has projection length at most $\sqrt{r/d}$
by orthogonality. Divide (1) by $\sqrt d$ and take its inner product
with this row. The error costs at most $K/\sqrt d$, and the
normalized hidden component has norm at most $1+2K$. This forces
$$
 1\le O(K\sqrt{\ln d/d})+K/\sqrt d+(1+2K)\sqrt{r/d},
$$
impossible at large orders. On this example a single physical row
can supply the missing column signs up to a Walsh character, so
adaptive dictionary construction remains an important possibility.

The list achieves inverse-polylogarithmic score slack. It does
not guarantee an exactly nonpositive score, locate a good shift
of a prescribed circulant, or pay for general bounded products
from a raw table. Unrestricted [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
stays open. Can failed products also identify a useful dictionary
when the unexplained rows have no common low-dimensional part?
