# Two output limits for the entire scored walk

The [geometric reduction](lift.md) has a simple residual test for
general scores and a sign Hadamard realization for spread flat scores.
Here is a different realization. It handles every reached request,
including concentrated weights, small supports and arbitrary real banks.
Its price is **precision**. The ratio of output limits can be inverse
polynomial. The [flat](lift.md#a-sign-hadamard-with-two-output-caps)
and [diffuse-bank](affine.md) realizations retain inverse-polylogarithmic
ratios under their hypotheses.

The starting point is ChatGPT 6.3 Pro's §3 in the
[round brief](../../records/7725d63d-4908-428d-8d3e-359e672a6b75.md).
OpenAI Codex developed the construction below. It uses the channel
in [§2](triples.md#feedback-from-a-maximizing-line) to impose
simultaneous equations. The same channel that hides information
from a peak oracle gives room to choose the coefficients of these
equations independently.

## What would suffice

Use the [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
setting at dyadic $d$ and $1\le m\le d$ with raw sign Hadamard $A$.
Consider a search problem on a normalized sign Hadamard $\mathcal H$
of dyadic order $2n$. Exactly half the input coordinates are allowed.
For $1\le l\le n$, $b=\sqrt{l/n}$, $0<h\le1$ and $0<\alpha\le1$
the request on that support is
$$
 \|x\|_\infty\le1,\qquad
 \|(\mathcal Hx)_+\|_\infty\le b,\qquad
 \|(\mathcal Hx)_-\|_\infty\le hb,\qquad
 \|x\|^2\ge\alpha l .                                               \tag{1}
$$
The subscripts denote the first and last output halves.
Here $1/\alpha$ is polylogarithmic and $1/h$ polynomial in $2n$.

For sufficiently large dyadic $d$ and **every**
[motion request](../hs-transcripts/motion.md#paying-for-a-list)
in the walk, we give a deterministic list of polylogarithmically many
instances (1) of size $n=\widetilde O(md)$, with these properties.

* At least one is feasible, even with the entire last output half zero.
* Any solution on any trial gives the required scored move, even allowing
  twice the stated caps on the outputs.
* Setup, checking and extraction use $\widetilde O(md)$ work and
  $\widetilde O(m)$ bounded integer products by $A,A^\top$.
  Each lifted entry takes at most one original entry and polylogarithmic
  work. Each bounded integer product in either lifted orientation
  requires $\widetilde O(m)$ original products and
  $\widetilde O(md)$ other work.

Consequently a deterministic solver charged $\widetilde O(n)$
[exact-real work](../kh-sprint-2026-12-19/h1/scan.md#statement)
including scalar reads, plus polylogarithmically many bounded products
on the lifted input, would give sharp HS if arbitrary original bounded
products cost $\widetilde O(d)$ including setup and access. It must stay
within budget on all trials. Success on one promised feasible trial
suffices, and it can use the stronger feasibility promise in the first
bullet. We have no such general solver or product implementation.
For larger banks and bounded orders the scan already fits the budget.

## Data for a trial

Let $a_{ip\sigma}=U_i+\sigma V_i\odot A[p,:]$,
$\||U_i|+|V_i|\|_2\le1$, $w_{ip\sigma}\ge0$ of total mass one,
$G=\sum w aa^\top$ and $Q=G-\operatorname{diag}G$. The requested
support has size $k_0\ge1$, with $G_{jj}\le3/k_0$ there.
The target score on nonzero $v$ is $k_0 v^\top Qv/\|v\|^2\le2\nu$
with $0<\nu\le1$ inverse polylogarithmic. As usual extend $v$ by zeros.

Use the [rounding and product formulas](lift.md#implementing-the-request-in-the-walk)
with the next power of two at least $d^{24}$ as denominator.
This gives dyadic $U_i,V_i$ rounded toward zero and nonnegative
dyadic normalized weights. Hereafter hats are implicit for these data.
The change in $G$ has operator norm $O(d^{-22})$, and a projection on
an input in the unit box changes by $O(d^{-23})$. The diagonal
can be calculated exactly on this grid by bounded products.
For the walk the input weights themselves need only be obtained to
the accuracy in that note.

Put $M=d\,2^{\lceil\log_2(2m)\rceil}$, so $2md\le M<4md$.
Discard positions with $\sum_i V_{ij}^2>2m/k_0$, leaving a set $J$
of size $k\ge k_0/2$. This uses the **mean** over inputs. Define
$$
 L=k Q_{JJ},\qquad
 T v=\big((A(V_i\odot v))_{i=1}^m,\ (U_i^\top v)_{i=1}^m,\ 0\big)
          \in\mathbb R^M .
$$
A permutation for padding is immaterial. Then $\operatorname{tr} L=0$,
$L\succeq-4I$, and
$$
 \|Tv\|^2\le (2md/k_0+m)\|v\|^2\le(3md/k)\|v\|^2 .                 \tag{2}
$$
Each row of $T$ has norm at most one. Recording each offset once
prevents a factor $d$ on its contribution in (2).

Use the [geometric bins](lift.md#the-request-and-the-shifts) with
$$
 \mu=\nu/2,\quad T_0=100\ln(64M/\mu),\qquad
 \delta=\mu/(10^8 T_0),\qquad \rho=\mu\delta/(10 T_0).
$$
Start with $\Delta=5$, decrease by the factor $1-\delta$ while
$\Delta\ge\mu$, and put $\lambda=2\mu-\Delta$. Some trial has
a subspace $U$ of dimension at least $\mu\delta k/5$ where the
restriction of $L-\lambda I$ has operator norm at most $\delta\Delta$.
This uses $2\mu-\lambda_{\min}(L)\le5$. Take dyadics
$|\lambda'-\lambda|\le\delta\Delta/4$ and
$2\delta\Delta\le\omega\le3\delta\Delta$ with $O(\log M)$ bits.
Choose a power of two $c$ between $\sqrt k/8$ and $\sqrt k/4$.

For this trial our three main vector variables, padded to length $M$,
are $v,q$ on $J$ and an unrestricted-support $z$. Write $W$ for the
**raw** Walsh matrix of order $M$. Impose
$$
         (L-\lambda'I)v=\omega q,\qquad Wz=cTv .                   \tag{3}
$$
The equations are homogeneous. On $U$, the map $v\mapsto q$ is a
contraction. For all $v$ the map to $z=cW^\top Tv/M$ is a contraction
by (2). Bounding the **Walsh image** of $z$ will enforce every original
peak. The input bound on $q$ will enforce the spectral residual test.

## Turning linear equations into blocks of signs

We give implementation details because a general dense embedding would
lose the work bound. Use raw sign Hadamards of order $M$ as coefficients.
A basic equation has the form
$$
                          \sum_j F_j u_j=0                         \tag{4}
$$
on vector variables of length $M$ with prescribed coordinate supports.
An absent term contributes zero. Each occurring coefficient is one
raw sign Hadamard, possibly negated. Arrange that each variable occurs
at most once in one equation. It can occur in any number of different
equations.

### Arithmetic on the vectors

At every dyadic order $a$ there is a raw sign Hadamard $S_a$ with
$S_a+S_a^\top=2I$. Start with $(1)$ and double by
$$
 S_{2a}=\begin{pmatrix}S_a&S_a\\-S_a^\top&S_a^\top\end{pmatrix}.
$$
Block multiplication proves both assertions. The recurrence costs
$O(a\log(2a))$ for either product by adding and subtracting inputs
before recursing, and an entry costs $O(\log(2a))$.

The following operations therefore require only constantly many
equations and variables.

* Linear equations with coefficients $0,\pm1$ use $W$ on both
  sides. To mask coordinates write $x=y+z'$ with $y,z'$ supported
  on the mask and its complement.
* For a permutation $P$, the equation $y=Px$ uses
  $(S_M+S_M^\top)y=(S_M P+S_M^\top P)x$. For a raw Walsh gate
  $y=Wx$ use $(S_M+S_M^\top)y=Wx+Wx$.
* A parallel bank of raw $A$ gates uses
  $2(I_{M/d}\otimes A)=S_{M/d}\otimes A+S_{M/d}^\top\otimes A$,
  and similarly for $A^\top$. Use $S_M+S_M^\top$ on its output.
* If a variable occurs twice in one equation, give it one second
  variable with the same support and tie the two by Walsh equality.
  Only one such extra variable per variable is needed. Use binary
  additions and halvings so multiplicity never exceeds two.

Compute (3) by such operations. To broadcast the $d$ input positions
into the $M/d$ blocks, double by permutations and sums on disjoint
places. Reverse by pair sums to add blocks. Sums within each block
and broadcasting their value use the same procedure. Diagonal
multiplication by fixed dyadics of $O(\log M)$ bits uses binary masks,
additions and doublings or halvings. In particular, for one $i,\sigma$
form the vector of projections by adding $U_i^\top v$ to the signed
$A$ output for $V_i\odot v$. Multiply pointwise by $w_{ip\sigma}$.
For the transpose, multiply the sum over $p$ by $U_i$ and add
$\sigma V_i$ times the $A^\top$ output of the weighted projections.
Sum over $i,\sigma$, subtract the precomputed diagonal term, scale
by $k$ and mask the output back to $J$ before testing the residual.
The last mask matters. With order-two Walsh, $J=\{0\}$, $U=0$,
$V=(1/2,1/2)$ and unit mass on the positive first row, $L=0$ yet
$Q(1,0)=(0,1/4)$. The parallel transforms above are the only gates
requiring access to the unknown table in
computing $L$. The simpler $T$ uses part of the same calculation.
Form both differences in (3) and require their outputs zero, by
empty supports or a Walsh test.

This is a circuit on whole vectors with polylogarithmically many gates.
Its depth is $O(\log M)$ with only constantly many dense transforms
on a path. There are a constant number of successive diagonal,
broadcast and summation stages with parallel work over coordinates.
All vector permutations and masks are public after the stated
preprocessing. They take $\widetilde O(M)$ work to specify.
Products by the blocks take $\widetilde O(M)$ other work and at most
$O(M/d)$ original bounded products per block. Integer summation can
increase the input bounds by polynomial factors only. Negations
and transposes have the same charges.

### Avoiding spurious length

Compute (3) on **scaled** copies of $v,q,z$. Use a chain of $a$ exact
halvings for each input, enforced by Walsh equations, to scale by
$\gamma=2^{-a}$. Use the above circuit from these last copies, leaving
its two outputs constrained to zero. Homogeneity gives the same
equations. Use $a=O(\log M)$ large enough that when the main variables
are in the unit box, every internal circuit variable after the chains
has norm at most $M^{-10}$. Also make $a\ge1$, so all occurrences of
the unscaled $z$ and all its copies before the **last** halving use
only $\pm W$ as coefficients.

Here and below the precision choices can be made uniformly. Propagate
an upper bound for Euclidean sizes through the unscaled circuit.
The initial bound is $\sqrt M$ per input. Each sparse stage on a
path costs a constant per binary operation, and a dense raw transform
has norm $\sqrt M$ or less. The maximum propagated size is polynomial
by the depth and dense gate counts. Use this bound to choose $a$.

Make $P_0=\lceil10^4/\rho\rceil$ full copies of $v$, counting the
original, tying each extra copy to it by a Walsh equality. These
copies guarantee that length in the trial pays for motion on $J$.
The chain variables of $q$ have total squared length at most
$4k/3$ before making extra copies. Those of $z$ have the same
bound using (2) and (3). These two bounds use $\|q\|_\infty\le1$
and $\|v\|_\infty\le1$ respectively.

**Stability.** For main variables in their unit boxes one can fix
$\epsilon=M^{-O(1)}$ so the following holds. If every equation (4)
has residual of Euclidean norm at most $\epsilon$, the two residuals
of (3) are at most $M^{-6}$ in Euclidean norm. Each tied variable,
chain variable and internal variable differs by at most $M^{-6}$
from its intended value on the actual main inputs.

For detail, Walsh equality with residual $\epsilon$ costs at most
$\epsilon/\sqrt M$ in the variables. Substitution of a tied variable
in an equation therefore costs at most $\epsilon$ in the equation.
There are constantly many terms per equation. For a gate, invert the
output coefficient $W$, $2W$ or $2I$ as appropriate. The split into
complementary supports is a pair of orthogonal projections. Each gate
has local Euclidean error at most $10\epsilon$. Propagate these errors
by the same size recurrence starting with zero and adding
$10\epsilon$ at each gate. The final zero tests add at most
$10\epsilon$ as well. Division by $\gamma$ at the two outputs still
leaves a polynomial amplification. This gives a computable choice by
taking the next smaller power of two below $M^{-8}$ divided by one
plus the maximum amplification. There is no exact comparison of a
rounded real product with zero in using this guarantee.

## One raw sign Hadamard with selected equations

For each variable introduce two slots $u_j^+,u_j^-$ with its prescribed
support. Let $B$ be the total number of slots, including the $P_0$
copies and any tied variables. Write $u$ for this tuple. Use a block
row with the pair of coefficients $(W,-W)$ on every variable. Make
one further block row per variable reversing that pair just there.
Finally for each equation use the pair $(F_j,F_j)$ on every occurring
variable and $(W,-W)$ elsewhere. All blocks are sign Hadamards of
order $M$. If the slots agree and the equations hold, every one of
these block rows gives zero.

Choose powers of two $r,s$ covering the block row and slot counts
respectively. Increase $r$ if needed so $rs\ge B^2$. Pad the array of
blocks $F_{ab}$ to $r$ by $s$ with raw Walsh blocks, using $\pm W$
also for the unused appearances of unscaled $z$ and its early
chain variables. Write $W_i$ for raw Walsh of order $i$. The matrix
of order $N=Mrs$ with entries
$$
 K_{(a,l,p),(b,j,t)}=W_s[l,b]\,F_{ab}[p,t]\,W_r[a,j]               \tag{5}
$$
is a raw sign Hadamard. Apply $W_r$ within each $(b,t)$, then the
independent $F_{ab}$, then $W_s$ within each $(a,p)$. These three
orthogonal stages up to scale prove the claim and implement each
product. One entry needs at most one original entry. We have
$N=\widetilde O(M)$ and eventually $N\le M^2$.

Use only $j=0$ on input with the slot supports, calling this set $X$.
Identify $u$ with that input padded by zeros. On output let $Y$
select $l=0$ on all required block rows, with all $p$. Then
$P_Y Ku$ consists exactly of the displayed block equations. Also,
for any $a,b$, Walsh inversion across $l$ gives
$$
                   \|F_{ab}u_b\|_\infty\le\|Ku\|_\infty .           \tag{6}
$$
Here $u_b$ denotes one slot. In particular a wide output cap on $Ku$
will directly control $Wz$.

If $\|P_Y Ku\|\le\epsilon/(10B)$, subtraction of the first block row
from a reversed row gives
$\|u_j^+-u_j^-\|\le\epsilon/(10 B\sqrt M)$. Replacing each minus
slot by the corresponding plus slot therefore changes any one block
equation by at most $\epsilon/10$. Division by two gives the stability
hypothesis for (4) on the plus slots. If also $\|u\|_\infty\le1$, we get
$$
                  \|u\|^2\le 100 P_0\|v\|^2+100 k .                \tag{7}
$$
Indeed take the plus slots for $v,q,z$. Before tied copies and slot
duplication, the vector $v$ and its repetitions and chain contribute
at most $(P_0+1)\|v\|^2$ up to $o(1)$. The $q,z$ chains contribute
at most $3k+o(1)$ since (3) now holds to $M^{-6}$ and
$\|W^{-1}\|=1/\sqrt M$. Other variables have total squared length
$o(1)$. Tied variables and duplication each cost a factor at most
two up to $o(1)$, since the errors are inverse polynomial on
polylogarithmically many vectors of norm at most $\sqrt M$.
This proves the loose constants in (7).

## Imposing the half supports

Put $U_0=K/\sqrt N$, $n=2N$ and
$$
 F=2^{-1/2}\begin{pmatrix}U_0&U_0\\U_0&-U_0\end{pmatrix},\quad
 D=\operatorname{diag}(I,2P_Y-I),\quad C=F^\top D F,\quad
 \mathcal H=2^{-1/2}\begin{pmatrix}D F& F\\D F&-F\end{pmatrix}.
$$
Both $F$ and $\mathcal H$ are normalized sign Hadamards. Use the
input $x=(x_0,w)$ where $x_0=(u,0)$ is allowed on
$I=\{0\}\times X$ in the first half, and $w$ is allowed on $I^c$
in the other half. Exactly $n$ coordinates are allowed.
Choose
$$
 l=2 B^2 k,\qquad b=B\sqrt{k/N},\qquad
 \alpha=P_0\rho/(2B^2),\qquad h=\epsilon^2 M^{-20}.
$$
Then $l\le n$, $\alpha l=P_0\rho k$, and all parameters have the
promised ranges. The key compression is positive semidefinite,
$$
             x_0^\top Cx_0=\|P_Y U_0u\|^2 .                          \tag{8}
$$
If $P_Y Ku=0$, then $C x_0=(0,u)$ exactly. Taking this for $w$ gives
output $(\sqrt2 DF x_0,0)$ with peak $\|Ku\|_\infty/\sqrt N$.
This choice respects the support and input bounds whenever $u$ does.

### Feasibility

In the good bin take $v$ to be independent fair signs in an orthonormal
basis of $U$, divided by $\sqrt{2T_0}$. For every sign choice,
$\|v\|^2\ge\rho k$. Take the exact $q,z$ from (3) and set all
remaining variables as prescribed, with equal copies and slots.
There is positive probability that all of the following hold.

* Each entry of $v,q,z$ is at most one in absolute value, as is every
  entry of $Tv$.
* For every block appearance of any primary $v,q$ or its copies and
  chain, the absolute entries after the raw block are at most $\sqrt k$.
  Those inputs use only $J$, and the associated maps from $U$ to $J$
  have operator norm at most one. Thus before the division by
  $\sqrt{2T_0}$ each row of this operation has norm at most $\sqrt k$.

Indeed the row norms for the first item are at most one.
The sign tail bound charges at most $2e^{-T_0}$ per test and there
are fewer than $M^4$ tests for large $M$. On this event the early
$z$ variables meet the same block peak bound because they occur
only under $\pm W$, and $\|Wz\|_\infty\le c$ by (3). All internal
signals and the last copies of the chains have norm at most
$M^{-10}$, so multiplying by a raw block gives peak below one.
The input box holds and summing over active slots yields
$\|Ku\|_\infty\le B\sqrt k$. Use the exact $w$ from (8).
The repeated copies alone supply $\|x\|^2\ge P_0\rho k$.

### Every accepted reply gives a move

Allow caps $2b,2hb$ in (1). Then
$$
 \|Cx_0-w\|\le2\sqrt{2n}\,hb=4Bh\sqrt k,\qquad
 \|Ku\|_\infty\le2(1+h) B\sqrt k .
$$
The first bound follows from the narrow half. Add the outputs for
the second bound. Since $x_0^\top w=0$, (8) gives
$$
             \|P_Y Ku\|^2\le N\|x_0\|\,4Bh\sqrt k
                       \le(\epsilon/(10B))^2
$$
for large $M$, using $\|x_0\|\le\sqrt N$, $N\le M^2$ and
$B=\mathrm{polylog}(M)$. This is the reason for the small $h$.
Equation (7) applies. The closeness of the two input norms gives
$\|u\|^2\ge P_0\rho k/4$. Consequently
$$
                 \|v\|^2\ge \rho k/500
$$
since $P_0\rho\ge10^4$. By (6) on the plus slot for $z$, (3) to
the stated precision and $c\ge\sqrt k/8$, we have
$\|Tv\|_\infty\le 40B$. Thus every original affine test has absolute
value at most $80B+o(1)$.

For the rounded score,
$$
 \frac{v^\top Lv}{\|v\|^2}
 \le \lambda+\delta\Delta/4+
          (3\delta\Delta\sqrt k+M^{-6})/\|v\|
 \le 2\mu-\Delta/2 .
$$
Indeed $3\delta\sqrt{500/\rho}<1/4$. Restoring the data gives
an $O(d^{-21})$ error at the $k$ scale. Since $\Delta\ge\mu$,
$\mu=\nu/2$ and $k_0/k\le2$, the original quotient at the $k_0$
scale is at most $2\nu$. Return $v/(100B)$, still supported on
the original live set. Its squared length is at least
$\rho k_0/(10^7 B^2)$ and it meets both boxes.

### Costs and use

Indices of the block factors and of the supports are public and
short. The counts of blocks, gates, shifts and trials are
polylogarithmic. Each raw lifted entry follows (5) and the two
doublings and requires at most one sign of $A$. The block product
charges above apply in both orientations including padding, signed
permutations and all Walsh butterflies. Integer inputs to the
original products grow by at most polynomial factors. Nowhere is a
call on arbitrary real data needed. Check support, length and input
box exactly. For checking the output, round each proposed input
toward zero to a grid with denominator at least
$10\sqrt{2n}/(hb)$, using the next power of two. One bounded integer
product then estimates each output within $hb/10$. Accept at $3/2$
times the required caps on these estimates. This accepts all true
solutions and is covered by the allowance in the proof.

One can fix the padding, number of copies, bounds on precision and
lower bound for the relative squared length using just $m,d,\nu$.
The [cumulative motion argument](../hs-transcripts/motion.md#paying-for-a-list)
therefore applies across the whole walk under the stated solver and
product assumptions. In a probe-only model the computation may be
unrestricted, but the products must still be charged.

## A small equation and a boundary

At $M=2$, $S_2$ has rows $(1,1),(-1,1)$. Adding its transpose kills
the two off-diagonal entries. To require $x=y$ use the single
equation $Wx-Wy=0$. The two pairs of slots have first block row
$(W,-W,W,-W)$. Reversing each pair in turn forces the slots within it
equal. The equation row $(W,W,-W,-W)$ then gives $2W(x-y)$.
For $x=y=(1,0)$ all four selected blocks vanish while the two
nonzero Walsh outputs of $x$ both equal one. Using $w=(0,u)$ makes
the final narrow half exactly zero. The unselected Walsh rows retain
the information about the individual signals.

If only the residual box in (3) were imposed, a short primary
vector could hide a bad quotient. For example take $L$ swapping
two coordinates, $\lambda'=-1$, and $v=(\omega/2,\omega/2)$.
Then $q=(1,1)$ reaches both faces even as $\omega$ tends to zero,
although $v$ has quotient one. The repeated primary coordinates and
(7) exclude precisely this source of spurious length.

This construction does not remove the need to **find** a long
vector with the indicated caps. The narrow cap can be much tighter
than in the flat spread case. In particular a procedure for one
unit output box with no support restriction would not suffice.
