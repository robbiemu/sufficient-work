# What motion outside the kernel reveals on two halves

Let $M$ be a supplied raw sign Hadamard at dyadic order $d=2k$ and $H=M/\sqrt d$.
Fix input and output halves $J,R$ and put
$$
             Z=2H_{R,J}^\top H_{R,J}-I.
$$
Vectors on $J$ are padded by zero before applying $M$ or $H$.
The [two-half request](halves.md) seeks a long vector in the input
and output cubes with $v^\top Zv\le 2\nu\|v\|^2$.

**Result in scalar probes.** Fix $0<\gamma<1/2$. Suppose a deterministic
algorithm using $\widetilde O(d)$ probes can return a list of at most $K$
real vectors with at least one meeting
$$
       \|v\|_\infty\le1,\qquad \|Mv\|_\infty\le d^{1-\gamma},
       \qquad \|Zv\|^2\ge\alpha k.                               \tag{1}
$$
Here $K,1/\alpha\ge1$ are polylogarithmic in $d$, and the successful
option may vary over completions. Then exact row sums and all polynomially
bounded integer products on arbitrary supplied sign Hadamards of dyadic
order $t$ cost $\widetilde O(t)$ deterministic probes.

It suffices to serve the family below, even with its layout and $Z$
given for free. Both halves can be prescribed by position. On this family
$Z^3=Z$, so the last test measures squared length **outside the kernel**.
Every instance used in the reduction has a $-1$ eigenvector satisfying
both $\|v\|_\infty,\sqrt2\|Hv\|_\infty\le1$ and putting
$\Omega(k/\ln d)$ input coordinates exactly on faces. Thus a solver
attaining even an inverse-polylogarithmic strictly favorable Rayleigh
margin on long vectors in such instances would have the product
consequence, since $|v^\top Zv|\le\|Zv\|^2$ here. Equation (1) itself
allows either sign of the score.

This differs from [asking on smaller live sets](motion-products.md).
The two halves stay fixed. A public transform at the input makes
differences of paired outputs reveal products on the desired smaller
sets. A kernel example below explains why this argument does not yet
give the implication from the original score or a small spectral
residual alone.

## Two copies of each private table

Take dyadic $t,q,N$ with $q\mid t$ and $d=4qNt$. Partition $[t]$
into sets $S_c$ of size $s=t/q$, for $0\le c<q$. Use $W_l$ for
normalized Walsh and $\chi_l=\sqrt l W_l$ for its sign table.
Indices start at zero.

Inputs are $(b,j,z,h)$ of ranges $N,t,q,4$ and $J$ has $h=0,1$.
At fixed $b,j,h$, apply $W_q$ on $z$ to get coordinates indexed by $c$.
At fixed $b,j,c$ apply an order-four normalized sign Hadamard on $h$.
For input zero off $J$, write $u_0,u_1$ for the two Walsh coefficients
at this $b,j,c$ and $a=(u_0+u_1)/2$, $e=(u_0-u_1)/2$. Choose the
order-four map to give
$$
  \begin{array}{c|cccc}
             &0&1&2&3\\\hline
    j\notin S_c &a&a&e&e\\
    j\in S_c    &a&e&a&-e .
  \end{array}                                                       \tag{2}
$$
The first map is $W_4$ with its input columns ordered $0,2,1,3$.
Swap the middle rows and negate the last row for the second.

For each $(b,c,i)$, $i=0,1$, take an independent arbitrary raw
order-$t$ sign Hadamard $A_{bci}$. Apply $A_{bci}/\sqrt t$ across
$j$ separately on channels $2i,2i+1$, using the **same** table twice.
Finally apply $W_N$ on $b$, leaving the channel unchanged. The resulting
map $H$ is orthogonal. Each entry has just one path of magnitude
$1/\sqrt d$ through the four maps. One scalar probe of $M$ therefore
costs one private sign, up to a public sign. Conversely any private
sign is accessible by one probe given the layout.

Take $R$ to be the odd output channels. The last two stages preserve
the energy in each channel. Thus $Z$ is public. In the $u$ coordinates
it is zero off $j\in S_c$, and on $j\in S_c$ it acts by
$$
                (u_0,u_1)\longmapsto(-u_1,-u_0)
$$
since odd energy minus even energy there is $2(e^2-a^2)=-2u_0u_1$.
Each of $-1,+1$ has multiplicity $Nt$. The kernel has dimension
$2(q-1)Nt$.

The two differences of consecutive channel inputs in (2) are both zero
off $S_c$, and are $u_1,u_0$ respectively on $S_c$. Define
$$
 w_{bci}(j)=1_{j\in S_c}\,u_{1-i}(b,j,c)/\sqrt q .
$$
For $\|v\|_\infty\le1$ these have peak at most one. They satisfy
$$
       \sum_{b,c,i}\|w_{bci}\|^2=\|Zv\|^2/q.                       \tag{3}
$$
At outer frequency $f$ and inner row $y$, the **raw** output at channel
$2i$ minus that at $2i+1$, with $c$ fixed, equals
$$
                 2q\sum_b \chi_N[f,b](A_{bci}w_{bci})_y.           \tag{4}
$$
The factor is $\sqrt d\sqrt q/\sqrt{Nt}=2q$. Thus the differences
cancel all uncontrolled inputs to the private tables.

## Feasible faces in the favorable space

Write $c(j)$ for the owner of $j$. Take a set $B$ of
$\lfloor N/(8\ln(4d))\rfloor$ outer labels, with $N\ge16\ln(4d)$.
On both live input channels set
$$
            v(b,j,z,h)=1_{b\in B}\,\sigma_{bj}\chi_q[c(j),z].
$$
Then $u_0=u_1$ and they vanish off the designated slot. Hence $Zv=-v$
and all $2qt|B|$ used coordinates are tight. With independent fair
$\sigma_{bj}$, every nonzero coordinate of $Hv$ is a sum of $s|B|$
independent signs with coefficient magnitudes $\sqrt{q/(Nt)}$.
The variance is $|B|/N$. The two-sided tail at $1/\sqrt2$ is bounded
by $2\exp(-N/(4|B|))$, so a union bound gives the claimed point.
Its entire image vanishes on $R$. No knowledge of a private table is
needed to specify the eigenspace. The choice of signs meeting the box
can depend on the tables.

## Extracting products from a list

Fix a sufficiently large dyadic $t$ and any requested set $S$ of
power-of-two size $s\le t$. Use $q=t/s$ and a fixed power $N=t^p$
with integer $p>\max(4/\gamma,1/(1-2\gamma))$. In particular
$d^\gamma\ge t^4$ and $\log d=O_\gamma(\log t)$. In each private
table use a public column permutation sending the local set $S_c$
to $S$ in the original coordinates. All tests and identities above
continue to hold. Put $m=2qN$, the number of independent tables.

Let $Q$ be the optimal worst-case deterministic probe depth on one
unknown order-$t$ sign Hadamard $A$ to get **some** $w$ supported
on $S$, of peak at most one and squared length at least $\alpha s/2$,
and an estimate of $Aw$ within $1/t$ in each coordinate. Use the
[remaining-depth argument](motion-products.md#amplifying-long-directions-without-their-images)
on every table independently, answering each probe to maximize the
optimal depth still required there. This drops it by at most one.
If a table has positive remaining depth, every such $w$ has some
coordinate of $Aw$ with width greater than $2/t$ over the surviving
tables. Otherwise interval midpoints suffice. Survivors on distinct
tables are independent choices.

Suppose fewer than $\alpha m/4$ tables have reached zero depth. Discard
options failing the support, input peak or $Z$ test of (1), all public.
Every remaining option has total mass in (3) at least $\alpha ms$,
while no single term exceeds $s$. Thus at least $\alpha m/2$ terms
reach $\alpha s/2$, of which at least $\alpha m/4$ still have positive
depth.

Use the [localization for lists](../hs-transcripts/list.md) on the
outer labels $b$. Partition by their first $\log_2 h$ bits for $h$
the least power of two at least $16K/\alpha$. For each option at least
$\alpha h/8$ cells contain at least $\alpha m/(8h)$ qualifying
positive-depth tables, by the cell capacity $m/h$. Assign a distinct
such cell to each option. Within that cell some pair $c,i$ has at least
$\alpha N/(8h)$ qualifying tables. At some inner row $y$ the sum of
the widths over the cell for this $c,i$ exceeds
$$
                       \frac{\alpha N}{4h t^2}>
                       \frac{2d^{1-\gamma}}q .
$$
The second inequality follows from $d^\gamma\ge t^4$ at large $t$.

Widths add by independence. Choose surviving tables in that cell making
the absolute sum greater than $d^{1-\gamma}/q$. By Walsh orthogonality
the sum restricted to the cell times $2q$ is a signed average of (4)
over frequencies supported on the fixed bits. Therefore some physical
output exceeds the allowed peak, regardless of choices outside the
cell. Doing this simultaneously defeats every option on one completion.

Consequently the large tree spends at least $\alpha m Q/4$ probes.
Since $d/m=2t$, this gives $Q=\widetilde O(t)$ uniformly in $S$.
Use a common inverse-polylogarithmic lower bound on $\alpha$ at
the orders in question. The [fractional rounding and integer
lifting](motion-products.md#rounding-with-an-arbitrary-source-of-motion)
now give the exact product in $\widetilde O(t)$ probes. The error
$1/t$ is below the required inverse-polylogarithmic tolerance for all
large $t$. This argument allows unrestricted computation, including
determining the small decision trees.

### Reverse implication at the loose peak

On these displayed instances with the layout given and $N=t^p$ as
above, cheap exact products also suffice for (1) in probes. Compute
$A_{bci}1_{S_c}$ on every table with $\widetilde O(d)$ probes in total.
Use the favorable-space formula with all outer labels and
$\sigma_{bj}=\sigma_b$. Every nonzero output of $Hv$ is now a known
signed sum in $\sigma_b$ with squared coefficient norm at most
$(q/(Nt))Ns^2=s$. Enumerate the signs. The sign tail bound ensures
peak at most $\sqrt{2s\ln(4d)}\le d^{1/2-\gamma}$ for large $t$
by the choice of $p$. This attains $\|Zv\|^2=k$ and does not establish
the reverse implication at the unit output box.

## A kernel point with the same face count

For $q\ge2$ replace $c(j)$ by $c(j)+1$ modulo $q$ in the face
construction. Now $Zv=0$. Only channels zero and one can be nonzero,
and they are equal. Each slot still receives $s$ inputs so the same
tail calculation applies. On the subfamily with all $A_{bc0}$ public
Walsh and all $A_{bc1}$ arbitrary, one can find such a point with
**zero private probes** by enumeration. It passes the exact score with
equality and any filter test that fixes zero up to negligible error.
Its outputs give no information about the second collection of tables.

For instance take $t=q=N=2$, $S_c=\{c\}$, $B=\{0\}$ and all signs
positive, using this $B$ directly at the small size. At order $32$ both
constructions put eight inputs at one in magnitude. Each used slot has
$a=\sqrt2,e=0$ for a single $j$ before the private maps. Each final
nonzero has magnitude $1/\sqrt2$. The favorable choice uses channels
zero and two, and the shifted choice uses zero and one. The corresponding
values of $\|Zv\|^2$ are eight and zero.

The unresolved step for [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
is whether the two-half request **allowing all motion in the kernel**
can force the same products or be solved directly. In particular,
the original score and the review's upper spectral cutoff both allow
the shifted point. The extra test in (1) is material.
