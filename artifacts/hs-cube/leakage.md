# Rounding a direction that moves other coordinates

The [fractional rounding argument](../hs-structure/motion-products.md#rounding-with-an-arbitrary-source-of-motion)
uses a fresh direction on a requested set at each step. The direction
can have **dense support** if sufficiently little motion crosses the
current rounding targets elsewhere. Only its full image has to be paid
for. We give a version with one direction on an order-$2n$ Hadamard per
step, and two limits on what ordinary full-width answers guarantee.

## A sufficient condition

Use a raw order-$n$ sign matrix $A$, known $0<\rho\le1$ with
$1/\rho$ polylogarithmic in $2n$, and
$$
 L=\lceil\log_2(256n)\rceil,\qquad \epsilon=2^{-2L},\qquad C=3L,
 \qquad T=\lceil256LC\ln(16nC)/\rho\rceil .
$$
For any nonempty requested set $S$ of power-of-two size $k$, obtain
one $w$ and an estimate $y$ with
$$
 \|w\|_\infty\le1,\qquad \sum_{j\in S}w_j^2\ge\rho k,\qquad
 \sum_{j\notin S}|w_j|\le\frac{\rho k}{16C},\qquad
 \|y-Aw\|_\infty\le\frac1{4T}.                                      \tag{1}
$$
The vector can be chosen adaptively. In particular we never ask for
the image of its restriction to $S$. We can weaken the third test
further using the current state below.

**Consequence.** For integer $z$ with $\|z\|_\infty\le B$,
$1\le B\le n^{O(1)}$, we can compute $Az$ exactly with at most
$T\lceil\log_2(2nB+1)\rceil$ calls and $\widetilde O(n)$ other work.
Use the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement)
with charged arithmetic, comparisons, logarithms and indexed access.
If a deterministic procedure supplies (1) in $\widetilde O(n)$ work
including scalar reads and setup, the whole cost is deterministic
$\widetilde O(n)$. Orthogonality is unnecessary for this implication.

### Move toward an integer of the required parity

Start $x=0$. At each coordinate measure
$$
 r_j=\operatorname{dist}(x_j,z_j+2\mathbb Z),\qquad
 \Phi=\sum_j h(r_j),\qquad
 h(r)=\int_0^r\left(1+\ln\frac{1+\epsilon}{u+\epsilon}\right)du .
$$
We have $0\le r_j\le1$. On $[0,3/2]$ the function $h$ is increasing
with $h'\le C$ and $h''(r)=-1/(r+\epsilon)$. On $[0,1]$ it satisfies
$r\le h(r)\le Cr$. It costs constant work per evaluation by using
the antiderivative $s\ln s-s$ of $\ln s$. We can update a nearest
parity target by comparing it with its two neighbors after each move.

While $\Phi>1/16$, group the coordinates by $b/2<r_j\le b$ for
$b=1,1/2,\ldots,2^{1-2L}$. The omitted contribution is at most
$Cn\epsilon\le1/32$. Take the group of largest contribution and let
$S$ be any subset of the largest power-of-two size $k$ that fits.
The group contributes at least $\Phi/(4L)$ and at most $2kCb$, so
$bk\ge\Phi/(8LC)$. Obtain (1) and take the better of $x\pm bw/2$
for $\Phi$. Put $d_j=b|w_j|/2$.

On $S$, the two new distances are bounded in some order by
$r_j\pm d_j$, by retaining the old nearest target. Both bounds lie in
$[0,3b/2]$, where $h''\le-1/(2b)$ since $b\ge2\epsilon$.
The mean drop is at least $d_j^2/(4b)=bw_j^2/16$.
Elsewhere the new distances are bounded by $r_j+d_j$ and
$|r_j-d_j|$. Concavity at $r_j$ bounds the mean increase by
$C(d_j-r_j)_+$. Thus the third condition in (1) can be replaced by
$$
              \sum_{j\notin S} (|w_j|-2r_j/b)_+
                           \le \rho k/(16C).                          \tag{2}
$$
Even unrestricted movement up to the nearest target costs nothing
in this estimate. With $m>0$ coordinates outside $S$ crossing their
targets, an $\ell_2$ bound $\rho k/(16C\sqrt m)$ on their subvector
of $w$ suffices by Cauchy–Schwarz.

The chosen step drops $\Phi$ by at least
$$
                 b\rho k/16-b\rho k/32
                    \ \ge\ \rho\Phi/(256LC).
$$
The initial bound $nC$ gives termination in at most $T$ calls.
Round $x$ to nearest parity targets $p$. Now $\|p-x\|_1\le1/16$
and $\|p\|_\infty\le1+T/2$. Combining the $y$'s with the signed
step sizes approximates $Ap$ within $1/16+1/8<1/2$ in every row.
Round by comparisons to recover $Ap$ exactly.

Replace $z$ by $(z-p)/2$ and repeat. Every successive integer input
is bounded by $\max(B,1+T/2)$. After $q=\lceil\log_2(2nB+1)\rceil$
rounds the sum of the $Ap$'s weighted by successive powers of two
determines the original $Az$ modulo $2^q$, uniquely in $[-nB,nB]$.
All integer searches have polynomial bounds. Forming the bands and
updating the state cost $O(nL)$ per step. Allowing general integers
of the required parity lets us revisit coordinates that were exact
at an earlier step.

## A single full-width call per step

For a raw Hadamard $A$ take $D_S=I-2P_S$ with $P_S$ the coordinate
projection. Use the raw order-$2n$ Hadamard
$$
             M_S=\begin{pmatrix} A&A D_S\\ A&-A D_S\end{pmatrix}.
$$
This is a signed column change of the ordinary doubling. Each cell
costs one sign of $A$ and constant work after storing membership.
For a full-width reply $(v,u)$ of peak at most one put
$$
                  w=(v-D_Su)/2.
$$
Its raw image is half the second block of the reply's image. Raw
error $1/(2T)$ there suffices. Check the energy of $(v+u)/2$ on
$S$ and the leakage of $(v-u)/2$ off $S$ by (1) or (2).
The tests use only the input direction. A solver passing them pays
for the products above, also for $A^\top$ if applied in that orientation.
Equivalently one can combine two separately priced images under $A$
and $AD_S$ at error $1/(4T)$ each if their directions pass the tests.

The extra conditions are feasible with long, flat answers. Taking
$v=u$ to be common independent signs gives zero leakage and full
energy on $S$. The two output blocks are twice the sign sums on
$S^c$ and $S$. A union bound on the sign tails permits peak at most
$2\sqrt{2n\ln(8n)}$ simultaneously. This is an existence argument.

At $n=4$ use raw binary Walsh, $S=\{0,1\}$ and $\eta=1/8192$.
Take $v=(1,1,1,-1+2\eta)$ and $u=(1,1,1-2\eta,-1)$.
Then $w=(1,1,\eta,\eta)$ and $Aw=(2+2\eta,0,2-2\eta,0)$.
The leakage $2\eta$ fits (1) even at $\rho=1/4$. With odd positions
exactly $S$, a first positive step puts both other coordinates at
$\eta/2$ despite their having started at their targets.

**A fixed sign can defeat the test.** At $n=4^a$ let $A$ be raw
Walsh and $s=(1,1,1,-1)^{\otimes a}$, so $As=\sqrt n\,s$.
For every $S$ the answer $(s,D_Ss)$ has all coordinates tight,
exact image $(2\sqrt n\,s,0)$ and $w=0$. Reversing the second sign
gives $w=s$, with maximal leakage on $S^c$ at the initial state
with odd set $S$. Signed permutations of the input columns can be
undone on the answer. These signs make all input coordinates tight.
Their normalized output peak is $\sqrt 2$. Dividing both halves by
$\sqrt 2$ meets both unit boxes with squared length $n$ at order $2n$,
and the first choice still gives $w=0$. Thus full-width length and
exact images alone do not force these tests.

## Why a relative Euclidean error alone can fail

Take dyadic $n=bt$, $b\ge2$, and use raw Walsh $W$. For $a,u$ of
range $b$ and $i,j$ of range $t$ put
$$
       A_{(a,i),(u,j)}=W_b[a,u]D_a[i,j],\qquad
       D_0\ \text{arbitrary raw Hadamard},\qquad D_{a\ne0}=W_t .
$$
Rows with different $a$ cancel over $u$, and equal $a$ uses
orthogonality of $D_a$. For each $j$ subtract the mean over $u$
by a projection $Q$. For every $S$ choose a signed indicator $s$
with block sums at most one in magnitude by pairing selected slots
within each $j$ and giving each pair opposite signs. Set
$w=Qs/(1+1/b)$. We have
$$
 \|w\|_\infty\le1,\qquad
 \|w_S\|^2\ge k((b-1)/(b+1))^2,\qquad
 \|w_{S^c}\|^2\le k/b.
$$
Indeed at most $k$ blocks have a nonzero mean, of magnitude $1/b$.
Every $Aw$ vanishes at $a=0$ and is obtained exactly from the
public Walsh completion. Yet all linear combinations of replies
have block sums zero. If $z$ has odd sum in one block, every
$p\equiv z\bmod 2$ stays at $\ell_1$ distance at least one from
all those combinations. The product on an input confined to $u=0$
contains the private product by $D_0$.

Even a loose peak can be imposed when $b$ is any fixed power of
a logarithm up to dyadic rounding. Group pairs by their ordered
slots and singletons by slot. Within a group the $j$'s are distinct.
Choose the initial signs by the [Walsh selector](../../drafts/deterministic-walsh-sign-selection.tex)
on that group's indicator over $j$. Each group of size $g$ contributes
at most $2\sqrt{2g\ln(4t)}$ at any $a\ne0$, using the difference of
two Walsh entries for a pair. Summing over $O(b^2)$ groups gives
$O(b\sqrt{k\ln(4t)})$ by Cauchy–Schwarz and costs $\widetilde O(n)$
including all public transforms. Thus arbitrarily small inverse-log
relative $\ell_2$ leakage can still hide a block product from this
rounding method. These examples do not exclude a different reduction
using other tables or the probes made to obtain the direction. The
general full-width implication and [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
remain open.
