# A single raw cube primitive would cover access as well as signing

The [linear equations construction](equations.md) uses bounded products
in preparing and solving scored requests. Here we obtain **those products
from the cube solver itself**, in charged time. The supplied sign
Hadamard remains arbitrary. We also combine all the shifts in a scored
request into **one promised feasible instance**. The two constructions
below were developed by OpenAI Codex from the two-output proposal in
ChatGPT 6.3 Pro's [guidance](../../records/7725d63d-4908-428d-8d3e-359e672a6b75.md)
and the earlier [fractional motion result](../hs-structure/motion-products.md).

## One sufficient search problem

Let $\mathcal H$ be an arbitrary order-$2n$ normalized sign Hadamard
of dyadic order supplied by scalar entries. Take any $1\le l\le n$,
$b=\sqrt{l/n}$ and $0<\alpha\le1$ of inverse-polylogarithmic
size. A vector supported on the first $n$ inputs is promised to exist
with
$$
 \|x\|_\infty\le1,\qquad \|x\|^2\ge\alpha l,\qquad
 \|(\mathcal Hx)_+\|_\infty\le b,\qquad (\mathcal Hx)_-=0 .           \tag{1}
$$
The signs on the subscripts distinguish the first and last output
halves. Return **only the input vector** with the same support, input
bound and length guarantee. The output tests may be relaxed to
$$
       \|(\mathcal Hx)_+\|_\infty\le2b,\qquad
       \|(\mathcal Hx)_-\|_\infty\le 2hb                            \tag{2}
$$
for requested inverse-polynomial $h>0$. Any specified half support
can be used by permuting columns.

**Consequence.** A deterministic $\widetilde O(n)$
[exact-real](../kh-sprint-2026-12-19/h1/scan.md#statement)
algorithm including all access and setup would solve
[unrestricted HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
at dyadic orders in $\widetilde O(md)$ total time. It suffices to
serve the particular instances below. No guarantee on infeasible
inputs is required. One can require exact vanishing in a proposed
algorithm, or simply use a fixed sufficiently large exponent in
$h=(2n)^{-C}$. All precision demands below are polynomial with
absolute exponents for the walk's parameters.

This is a sufficient condition. Existence in (1) is part of the promise.
There is no algorithm here for the general search in (2).
Restricting the solver to polylogarithmically many **unpaid** full
products instead would give a different implication.

## Reading the image from the second input block

Let $A$ be the supplied order-$d$ raw sign Hadamard, $H=A/\sqrt d$,
and $W$ normalized Walsh of order $d$. Put $n=2d$ and
$$
 F=\frac1{\sqrt2}\begin{pmatrix}H&W\\H&-W\end{pmatrix},
 \qquad D=\operatorname{diag}(I_d,-I_d),\qquad
 \mathcal H=\frac1{\sqrt2}\begin{pmatrix}DF&F\\DF&-F\end{pmatrix}.
$$
These are normalized sign Hadamards for $F,\mathcal H$. The signs
in any entry of the final order-$4d$ table require at most one
sign of $A$. Its orthogonal involution of interest is
$$
 C=F^\top D F=\begin{pmatrix}0&H^\top W\\W^\top H&0\end{pmatrix}.
$$

For any nonempty $J$ of size $k$ set $l=k$, $b=\sqrt{k/(2d)}$
and $\alpha=1/(8\ln(16d))$. Allow $x=(x_0,w)$ with $x_0=(v,0)$
on $I=\{0\}\times J$ and $w=(w_1,w_2)$ on the complement of $I$ in
the other half. This is a half support. To check feasibility take
independent signs on $J$ divided by $\sqrt{8\ln(16d)}$ for $v$,
and set $w=Cx_0=(0,W^\top Hv)$. The last outputs vanish. The first
outputs are $\sqrt2 DF x_0=(Hv,-Hv)$. A row of $H$ restricted to
$J$ has norm $\sqrt{k/d}$, and one of $W^\top H$ has norm at most
one. The sign tail bound and a union bound give positive probability
of $\|Hv\|_\infty\le b$ and $\|W^\top Hv\|_\infty\le1$. The squared
length is $2\alpha k$.

Now take **any** answer satisfying (2) with $h=d^{-4}$, or smaller.
Because the last outputs are $F(Cx_0-w)/\sqrt2$,
$$
 \|Cx_0-w\|\le2h\sqrt{2k},\qquad
 \left\|\sqrt d\,W w_2-Av\right\|_\infty\le 2h\sqrt{2kd}.
$$
Here the input vector returned to the algorithm includes $w_2$.
The only transform required to read the image is Walsh.
For sufficiently large $d$, $\|v\|^2\ge\alpha k/4$ since
$\|w\|\le\|v\|+2h\sqrt{2k}$ and $\|x\|^2\ge\alpha k$.
This argument uses the narrow bound alone for soundness. The
first output box was needed for the promise.

Apply [rounding with images](../hs-structure/motion-products.md#rounding-with-an-arbitrary-source-of-motion)
with $\rho=\alpha/4$ on every requested support. Its number $T$
of moves per signed indicator is polylogarithmic, so the raw
image error is below $1/(4T)$ eventually. The rounding chooses
successive directions on coordinates with similar remaining
distances to the endpoints. The signed sum of the directions with
step sizes of magnitude at most $1/2$ approximates a signed
indicator to $\ell_1$ error $1/16$. Applying the same coefficients
to the recovered images leaves coordinate error at most
$1/16+1/8<1/2$. This determines the exact integer image by rounding.
Subtract the recovered signed indicator on odd positions of the
requested integer input, halve, and repeat. The residue modulo a
power of two larger than twice the output bound determines the
original product. Thus any polynomially bounded integer product by
$A$ costs $\widetilde O(d)$ including access. The same argument
applies to $A^\top$. The direction solver may make different choices
on every call.

At $d=4$ take $H=W$, $J=\{0,2\}$ and $v=(1,0,-1,0)/2$.
Then $Hv=(0,0,1,1)/2$, $b=1/2$ and $w=(0,v)$ in block notation.
The returned last input block gives $\sqrt d\,Wv=(0,0,1,1)$,
the raw image. Replacing the two different inner transforms by two
copies of $H$ makes $C$ a plain swap. That variant would reveal
$v$ again with no information about $Hv$.

## All shifts on one table

We use the notation and constants of the
[equations result](equations.md#data-for-a-trial). One could run
a solver separately on each shift if its cost and behavior on
infeasible inputs were controlled. The following construction
removes even that condition.

Let $U_j$ denote the spectral bin for $\Delta_j$, with dimension $p_j$.
The disjoint bins give
$$
        \sum_j \Delta_j p_j\ge \mu k,\qquad
        \sum_j \Delta_j\le 5/\delta .
$$
Use $c_j=\lceil\Delta_j/\mu\rceil$ copies of trial $j$.
Pad with repeats to the next power of two $R$, keeping an exact
power of two. Since each $\Delta_j\ge\mu$,
$$
 R\le20/(\mu\delta),\qquad
 \sum_{\rm copies} p_j\ge k .                                       \tag{3}
$$
Choose uniform gate sizes and padding for all trials. In particular
use the same $B,P_0,\rho,n,l,b,\alpha,h$ as in the
[half-support step](equations.md#imposing-the-half-supports),
taking $n\ge Rl$ by further padding the outer block rows.
Reserve the maximum number of gates by inserting zero variables
and repeated or vacuous equations if necessary. Choose the smallest
admissible precision tolerance across the finitely many trials.
All padding factors above the base order $M$ remain polylogarithmic.

Take the orthogonal direct sum of the $R$ trial tables. On outputs
apply a normalized Walsh of order $R$ across copies at each position,
separately within the two output halves. Group like halves together.
The result is a normalized sign Hadamard of order $2Rn$. Each entry
is a single trial entry times a Walsh entry. The union of allowed
supports has exactly half the input positions. Ask for (1) with
$$
 n'=Rn,\qquad l'=R^2l,\qquad b'=\sqrt R\, b,\qquad
 \alpha'=\alpha/R,\qquad h'=h/R .
$$

For feasibility use the random-sign existence argument **on every
bin**, including bins smaller than the one guaranteed by averaging.
On dimension $p_j$ the primary squared length is $p_j/(2T_0)$.
The same row tail bounds hold in every such subspace. Use zero at
dimension zero. The $P_0$ copies in two slots and the equal length
in the second input half give squared length at least
$4P_0 p_j/(2T_0)$ on trial $j$. Thus by (3) the total is at least
$$
       2P_0 k/T_0\ \ge\ R P_0\rho k=\alpha'l'.
$$
The mixed wide peak is at most $\sqrt R\, b$ by the triangle
inequality and the last outputs still vanish.

Choose the copy of greatest squared input length in the reply.
It has length squared at least $\alpha l$. Inverting the Walsh
mixing in the bounds, every copy has wide peak at most $2Rb$ and
narrow peak at most $2hb$. This inference needs no inspection of
the actual outputs. The [extraction proof](equations.md#every-accepted-reply-gives-a-move)
uses only the narrow peak for (7), length and score, so these
conclusions persist. The upper bound on $\|Ku\|_\infty$ becomes
$2(R+h)B\sqrt k$. Consequently divide the extracted $v$ by
$100RB$ in place of $100B$. The remaining fraction of motion is
still inverse polylogarithmic.

All trial data can be prepared by the integer products obtained in
the first construction. The table for the single call has order
$\widetilde O(md)$ and its entries are available by a public
choice of signs or a single raw sign probe and polylogarithmic
work. Applying the [cumulative argument](../hs-transcripts/motion.md#paying-for-a-list)
with this solver at each request proves the stated consequence.

## What remains

The two uses have different shapes. To recover products the narrow
half couples the two input blocks through $W^\top H$. To serve a
scored request it enforces simultaneous linear equations. On a
promised feasible point the second mechanism can use a simple copy
for the auxiliary half. Replacing the tight bound by a constant
fraction of the first cap would lose the absolute accuracy needed
for integer rounding and the stability estimate for the equations.
A solver with paid raw access is the missing algorithm. Neither
construction proves that finding an ordinary HS mask entails finding
a point in every such kernel.
