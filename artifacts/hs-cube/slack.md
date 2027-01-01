# How much length may the kernel search lose?

The [single search problem](raw.md) asks for the entire promised
length. That can be expensive very close to a face of the cube.
**An arbitrary fixed power of a logarithm in lost squared length is
affordable.** We can even promise a specific large covariance, determined
by the table and two public coordinate weights. There is no unknown
semidefinite feasibility problem in this promise.

We give a deterministic algorithm below when the matrix is available by
a fast circuit and a polynomial of low degree separates the nonzero
spectrum from zero. Neither assumption is made about the original
supplied Hadamard in the implication for [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).
Obtaining the direction at the required cost on unrestricted raw inputs
remains open.

## The weaker request

Use the normalized sign Hadamard of order $2n$ with exactly $n$ allowed
inputs as in [the raw formulation](raw.md#one-sufficient-search-problem).
Write $A_+,A_-$ for its two output halves **restricted to these inputs**.
Give $1\le l\le n$, $b=\sqrt{l/n}$, and $0<s\le l$ with
$l/s$ polylogarithmic in $2n$. Give a diagonal matrix $D$ whose entries
are either one or $1/a$ for one public power of two $a\ge1$ of polylogarithmic
size. Let
$$
 B_-=A_-D^{-1},\qquad P=\operatorname{proj}_{\ker B_-},\qquad Z=D^{-1}P .
$$
The projection is orthogonal. Thus $Z$ takes the unit ball onto the
section $A_-x=0$, $\|Dx\|\le1$. The promise is
$$
 \|Z\|_{2\to\infty}\le1,\qquad
 \|A_+Z\|_{2\to\infty}\le b,\qquad
 \|Z\|_F^2\ge s .                                                    \tag{1}
$$
Here $2\to\infty$ is the largest Euclidean row norm. One may additionally
require every nonzero singular value of $B_-$ to exceed an inverse
polynomial in $2n$. Neither $P$ nor a basis is given. The rank of $P$
is at least $s/a^2$.

For any **fixed** $c_0\ge 12$ set $W_0=(100\ln(4n))^{c_0}$.
For an inverse-polynomial precision $h>0$ ask for **one input** with
$$
 \|x\|_\infty\le1,\quad \|x\|^2\ge s/W_0,\quad
 \|A_+x\|_\infty\le W_0 b,\quad \|A_-x\|_\infty\le h b.              \tag{2}
$$
In fact $b$ in place of $W_0 b$ is possible existentially.
Apply $Z$ to independent fair signs. The mean squared length is
$t=\|Z\|_F^2$ and the fourth moment is at most $3t^2$ by pairing the
indices. Cauchy–Schwarz on the event of squared length at least $t/2$
gives probability at least $1/12$. Each of the $2n$ input and wide
output bounds fails after dividing by $\sqrt{2\ln(100n)}$ with
probability at most $2/(100n)$. The narrow outputs vanish identically.
This argument would work for any factor with (1) and zero narrow
image.

**Sufficiency.** A deterministic $\widetilde O(n)$ charged algorithm
for (2) on the promised inputs, including the original scalar reads,
would give deterministic $\widetilde O(md)$ charged HS at all dyadic
orders. The powers in the polylogarithmic promises can depend on
$c_0$. All polynomial precisions below can use fixed exponents for the
parameters of the [walk](../hs-transcripts/motion.md#paying-for-a-list).

### Buying the products

In the [two different inner transforms](raw.md#reading-the-image-from-the-second-input-block)
take $D=I$ in (1) and $s=l=k$. The kernel is exactly
$$
        x=((v,0),(0,W^\top H v)),\qquad \operatorname{supp}v\subseteq J ,
$$
with $W$ normalized Walsh. It has dimension $k$ and the norm of the
displayed input is $\sqrt2\|v\|$. Thus the output $(Hv,-Hv)$ on this
unit section has row norms at most $\sqrt{k/(2d)}=b$.
The narrow map measures the difference of the two graph coordinates,
after an isometry and division by $\sqrt2$. In fact $\sqrt2\|A_-x\|$
bounds the distance to the kernel by correcting just the second block.
All nonzero singular values are at least $1/\sqrt2$.

Use $h=d^{-4}$ or smaller. Any reply gives $\|v\|^2\ge k/(4W_0)$
for large $d$, with the same $O(dh)$ raw image error as before.
This suffices for [integer recovery](../hs-structure/motion-products.md#rounding-with-an-arbitrary-source-of-motion)
by polylogarithmically many calls, including in the transpose orientation.
No knowledge of the projector is needed to set up these instances.

### Spending the products

Use [all shifts on one table](raw.md#all-shifts-on-one-table) with
the following changes to the [equation parameters](equations.md#data-for-a-trial).
Names $n,l,b$ here first refer to one trial. The combined request
has $n'=Rn$, $l'=R^2l$, $b'=\sqrt R\,b$ as there. Keep
$\mu=\nu/2$, $T_0=100\ln(64M/\mu)$. Set
$$
 W_*=(1000\ln(4M))^{c_0},\qquad
 \delta=\frac{\mu}{10^8 T_0 W_*},\qquad
 \rho=\frac{\mu\delta}{10 T_0},\qquad
 \rho_*=\frac{\rho}{W_*}.
$$
Round $10^4/\rho_*$ up to a power of four for the number $P_0$ of
primary copies. All the extra factors are polylogarithmic in $M$.
In particular eventually $n'\le M^3$, so $W_0$ evaluated at $n'$
is at most $W_*$. Keep $l=2B^2k$ for the slot count $B$.
Use
$$
              s=R P_0\rho k,\qquad h'=h/R
$$
with $h$ the per-trial tolerance from the
[half-support construction](equations.md#imposing-the-half-supports).
Then $l'/s=2RB^2/(P_0\rho)$ has the required size.

Give weight $1/\sqrt{P_0}$ in $D$ to the $P_0$ primary copies of $v$
in both slots and both input halves of every trial, including any
directly tied duplicates of these full copies. All other coordinates
have weight one. To prove (1), undo the output Walsh mixing. In
each trial the exact kernel consists precisely of the inputs
$x(v)=((u,0),(0,u))$ with the slots determined by the equations on
**any** primary $v$ supported on $J$. Indeed (8) in the equations note
forces all selected equations, and (3) there determines $q,z$
uniquely given $v$. Use a circuit without free padding variables,
fixing unused inputs to zero. The half-support doubling determines the
remaining coordinates.

For $\|Dx(v)\|\le1$ even the unweighted norm of $v$ is at most $1/2$
by repetition. Also $\|q\|,\|z\|\le1$. The early chains use contractions
and all remaining internal variables have norm at most $M^{-10}$.
This proves the input bound in (1). Each active slot after its raw
block has peak at most $\sqrt k$. For $v,q$ and their chains use the
support size. The early $z$ terms use $Wz=cTv$ with rows of $T$ of
norm at most one. For the rest use $\sqrt M\,M^{-10}$. Summing gives
$B\sqrt k$ before normalization. Thus the entire positive half in
one trial has row norms at most $b$. The orthogonal mixing combines
different input blocks with squared coefficients summing to one,
so each resulting row norm is at most $b\le b'$.

On the good spectral subspace $U_j$ of each bin,
$$
             \|x(v)\|^2\ge 4P_0\|v\|^2,\qquad
             \|Dx(v)\|^2\le 100\|v\|^2 .
$$
For the latter, take $\|v\|=1$. Each of $q,z$ is a contraction there.
Each chain costs at most $4/3$ including its initial input, the full
primary copies together cost one before duplication, and the internal
cost is $o(1)$. Ties, slots and halves each cost a factor at most two.
Use an orthonormal basis of the direct sum of the images $Dx(U_j)$ and
extend it to a basis of the domain of $Z$. On each of the first
$\sum_{\rm copies}\dim U_j$ basis vectors, $Z$ has squared output
norm at least $P_0/25$. As in (3) of the raw argument, the sum of
dimensions is at least $k$ and $R\rho\le2/T_0$. Thus
$\|Z\|_F^2\ge P_0k/25\ge s$. This proves (1) for the actual weighted
projector.

Select a longest trial block of the reply. Its squared length is at least
$P_0\rho_* k$. Undoing the output mixture bounds its wide and narrow
peaks by $W_* R b$ and $hb$. The
[extraction estimate](equations.md#every-accepted-reply-gives-a-move)
now uses $\rho_*$ in place of $\rho$. Indeed $P_0\rho_*\ge10^4$ and
$3\delta\sqrt{500/\rho_*}<1/4$. It gives $\|v\|^2\ge\rho_*k/500$ with
the required score. Return $v/(100 W_* R B)$ to pay for the wide cap.
The motion still has inverse-polylogarithmic relative squared length.
All choices are uniform for the walk. This proves sufficiency.

### Conditioning of the exact kernels

For completeness the last construction also has the optional
inverse-polynomial gap. Work in one trial before the output mixing.
For $x=((u,0),w)$ let $e=\|A_-x\|$. Then
$\|C(u,0)-w\|=\sqrt2 e$ with $C$ from the half-support construction.
Let $E=P_Y U_0|_X$ using the notation there. Taking the coordinates
of the difference on the forbidden support of $w$ gives
$$
                         \|E^\top E u\|\le\sqrt2 e .
$$
This uses the top left block $U_0^\top P_Y U_0$ of $C$.

On its domain $E$ has a polynomial bound
$\operatorname{dist}(u,\ker E)\le M^{O(1)}\|E u\|$.
To see this take the plus primary $v$ of $u$ and recompute all
variables exactly from it. Reversing slot pairs and substituting
tied variables costs at most a polynomial times $\|E u\|$, including
the factor $\sqrt N$ to undo normalization. The
[gate error recurrence](equations.md#avoiding-spurious-length) is
linear in this error without any box assumption. It gives both
main residuals and the discrepancy of every internal variable from
its value on the actual $v,q,z$, to the same polynomial scale.
Correct $q$ by dividing the first residual by $\omega$ and $z$ by
applying the inverse raw Walsh to the second. They retain their
required supports. Recomputing the circuit costs at most another
polynomial factor by its depth and dense gate counts. The recomputed
tuple belongs to $\ker E$.

It follows by squaring the positive singular values that
$\operatorname{dist}(u,\ker E)\le M^{O(1)}\|E^\top E u\|$.
Correct $u$ and replace $w$ by its forced value under $C$.
This costs $M^{O(1)} e$ in total. The same bound holds on the
direct sum, after the output isometry, and after weighting the domain
because $\|D\|\le1$. This proves the stated gap. It need not be an
inverse power of a logarithm.

## Constructing one direction without a basis

Here is a charged algorithm for (2) with an additional hypothesis.
Use the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement).
Suppose the raw sign table has a supplied linear circuit of size
$\widetilde O(n)$ including setup and wire counts, usable on exact
registers. Circuit internals may contain real constants. Let
$L=B_-^\top B_-$ and $h_0$ a power of two between $\min(1,h)/2$
and $\min(1,h)$. Set
$$
                        \xi=h_0/(100a n^2).
$$
Give a polylogarithmic degree budget $t$. Suppose **for each coordinate**
$i$ there is a possibly different real polynomial $p_i$ with degree
at most $t$, $p_i(0)=1$ and
$$
                   \|e_i^\top(p_i(L)-P)\|\le \xi .                \tag{3}
$$
No polynomial, spectral measure, projector or partition of the
coordinates need be given. Then a deterministic algorithm obtains
(2), even with wide bound $b$, in $\widetilde O(n)$ charged work.

For example suppose the part of the spectrum seen by each $e_i$
has all positive eigenvalues at least $\tau$ with at most $r$
exceptional **distinct** smaller values, all at least $n^{-C}$.
Here $1/\tau,r$ are polylogarithmic and $C$ is constant. Multiply
$\prod_{\lambda\ \mathrm{exceptional}}(1-x/\lambda)$ by
$(1-x/a^2)^j$. On $[\tau,a^2]$ the absolute value is at most
$(1+a^2 n^C)^r e^{-j\tau/a^2}$. A polylogarithmic $j$ suffices.
This works even with many exceptional eigenvalues globally.

### Find all row filters at once

The circuit of $L$ is rational in its realized entries, with denominator
$2n$ since the factors $\sqrt{2n}$ cancel. For every $i$, solve the
least squares problem
$$
       \min_{c_{i1},\ldots,c_{it}}
        \left\|e_i^\top\left(I+\sum_{j=1}^t c_{ij} L^j\right)\right\|^2 .
$$
The component on $\ker B_-$ is fixed at $e_i^\top P$. Thus the
minimization really approximates the desired projection. The Gram
entries including the constant term are $(L^{j+k})_{ii}$.
Obtain them for **all** $i$ by measuring the squared norms of all
rows of $L^j,L^k,L^j+L^k$ and polarizing. For a rational circuit use
the [one-axis calculation](../kh-sprint-2026-12-19/h1/crt.md#encoding-one-axis)
with an integer numerator, singleton blocks and degree two. A single
transpose application codes every row, summing squares across the
input positions gives one register, and one remainder tree decodes
all the answers. Bounds on entries here are $(2n)^{O(t+1)}(1+a)^{O(t+1)}$
after clearing denominators. Their logarithms are polylogarithmic, so
the same doubling, prime power and remainder tree bounds give total
$\widetilde O(n)$ work across the polylogarithmic number of queries.

Solve each small rational normal system on independent columns,
setting the remaining coefficients to zero. Any null combination
of the rows has zero inner product with the constant term, so
the systems are consistent. Determinant bounds on these minors
give polylogarithmic bit lengths per coefficient. **Round the
coefficients to one common grid**, since multiplying all the
row denominators together could make later queries too expensive.
Use a dyadic mesh at most
$\xi/(1+t(1+a^2)^t)$ and write $\widehat c_{ij}$ for the rounded
values. This costs polylogarithmic work per coefficient by comparisons.
The realized circuit
$$
             Q= I+\sum_{j=1}^t\operatorname{diag}(\widehat c_{:j})L^j
$$
has a common denominator of polylogarithmic bit length.
It satisfies $QP=P$ and $\|Q-P\|_F\le2\sqrt n\,\xi$ by (3) and
$\|L\|\le a^2$. Symmetry of $Q$ is unnecessary.

### Extract a long vector with both caps

Put $Y=D^{-1}Q$. The squared Frobenius norm of $Y$ is at least $s$
since $YP=Z$. Also $\|Y-Z\|_F\le2a\sqrt n\,\xi$. Thus the row
norms of $Y,A_+Y,A_-Y$ are at most $2,2b,h_0 b$ respectively.
These inequalities and the Frobenius lower bound can themselves
be checked by singleton queries. No spectral promise need be checked.

Stack the three matrices, scaling each by a power of two so the
corresponding upper bound after scaling is in $(1/2,1]$. In the
last two cases scale the **raw** products using bounds multiplied
by $\sqrt{2n}$ so the resulting circuit remains rational.
Apply the [capped merge](../kh-sprint-2026-12-19/h1/scan.md#2-an-exactly-capped-polynomial-in-a-merge-tree)
to the stacked circuit with **increasing** energy on the first group.
Specifically choose the larger of the two proposed sums of squared
block norms for $Y$ at every level. The two proposals average to the
old energy and both respect the same cap by global reversal. This
is the diagonal case of the [signed objective](orbit.md#a-list-preserving-all-inner-products).
All common queries use the same integer circuit method, now with
polylogarithmic degree and numerator bit bounds. Thus with
$F=16\cdot 10^4\lceil\ln(256n)\rceil^5$ the sign word $z$ obtained
has $\|Yz\|^2\ge s$ and the three unscaled peaks are at most
$4F,4Fb,2Fh_0b$. Return $Yz/(4F)$. Since $16F^2\le W_0$ this
proves the claim. In particular the upper and lower estimates
need no relative accuracy in a possibly small trace.

### A small example and two boundaries

Use the order-four inner product example from [the raw proof](raw.md#reading-the-image-from-the-second-input-block).
With $H=W$ and $J=\{0,2\}$, group each free $v_j$ with its matching
$w_{2j}$. With $D=I$ each pair contributes a block
$\frac12\left(\begin{smallmatrix}1&-1\\-1&1\end{smallmatrix}\right)$
of $L$. The other four coordinates give $I_4/2$.
Here degree one per coordinate gives $P$ exactly. The rows in each
pair use $1-x$ and the remaining rows use $1-2x$. No common linear
polynomial with constant term one can kill both eigenvalues.
Applied to signs, each pair averages its two signs and the other
coordinates vanish. Opposite signs on every pair would yield zero
motion despite passing the caps. The increasing energy rule keeps
at least the two units of squared length given by the trace before
rescaling.

For an arbitrary original Hadamard the graph for buying products
still has just these two possible positive eigenvalues. The columns
used in the graph are orthonormal, so one can rotate the coordinates
of the second block in this calculation. But the raw table need not
come with a fast circuit. A routine for short integer products cannot
be used directly on a packed register. Conversely the equations
construction has only an inverse-polynomial gap guarantee, which
does not give (3). These obstacles occur in different parts of the
proposed solution.
