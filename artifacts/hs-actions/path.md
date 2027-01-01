# How far a kernel projector gets from one signed subtotal

Suppose the [first flag call](flags.md#first-call-fix-a-signed-subtotal)
has found a signed subtotal attained by a long boxed vector. We even
give a coordinatewise approximation to that vector. How much does
adaptive access to the [orthogonal projector](conditioning.md#evaluating-a-proposed-projection)
onto the **same** kernel help?

One projection and rescaling can be optimal up to logarithmic factors.
The examples below are genuine half-by-half submatrices of sign
Hadamards with an absolute singular gap. A path controls which part
of the projector can affect the next reply. The sum and difference
of two neighboring parameters have equal weights in squared norm,
but the difference is concentrated on very few positions.

## Access and bound

Let $M=2^u$, $R=128$ and $n=2R^2M$. Choose an integer query budget
$Q\ge1$ and a power of two $g$ tending to infinity with
$Qg\log M=o(\sqrt M)$. Fix constants $a,b>0$. Consider a deterministic
algorithm with unrestricted computation and at most $Q$ adaptive
products by $P$, the orthogonal projector onto $\ker C$. Allow either
of the following.

* Exact replies for integer vectors with peak at most $n^b$. A known
  common rescaling of each query is free.
* Real vectors with peak at most $n^b$ and replies with arbitrary
  Euclidean error at most $n^{-a}$. The algorithm must handle every
  allowed sequence of errors.

There are no other observations of the matrix. For all sufficiently
large $M$ there are two instances with the same public data and
replies. Both use the same specified half of the rows and half of the
columns of their respective normalized order-$2n$ sign Hadamards. For
each resulting $C$ the following hold.

* In the [dense problem](dense.md#a-sufficient-problem) take $s=M$.
  The full kernel has known dimension $K$, all coordinate leverages
  are at most $K/M$, and every positive singular value of $C$ exceeds
  an absolute positive constant.
* A public set $D_0$ of $8M$ positions and $p=1_{D_0}$ are given.
  Some $x_*\in\ker C$ has unit peak, equals one on $D_0$ and satisfies
  $\|x_*-p\|_\infty\le2/g$. In particular $p^\top x_*=8M$.

Any common answer $y$ of peak at most one satisfying $\|Cy\|_2\le n^{-1}$
on both instances obeys
$$
                       \|y\|_2=O(g Q^2\log M).                     \tag{1}
$$
The answer need not preserve the subtotal. Allowing polylogarithmic
peak multiplies the bound by at most the same factor.

For instance take $g,Q$ of order $M^{1/8}$, rounding $g$ to a power of
two. Then (1) is $O(M^{3/8}\log M)$, too short for the dense target.
For polylogarithmic $Q$ and $g$ of order $M^\alpha$ with any fixed
$0<\alpha<1/2$, (1) matches the elementary lower guarantee up to log
powers. In fact
$$
       \|Pp-x_*\|_2\le2\sqrt n/g,\qquad
       \|Pp\|_\infty\le1+2\sqrt n/g .
$$
Thus rescaling $Pp$ into the box gives length $\Omega(g)$ on **every**
instance with this approximation promise. Inexact replies add at most
$n^{-a}$ to either error bound and give a residual at most $n^{-a}$
after dividing by the enlarged peak bound. For $a<1$ this last residual tolerance is weaker than $n^{-1}$. The obstruction (1) holds also at residual $n^{-a}$, by using $\epsilon=O(n^{-a})$ in the common-answer estimate.

## Hiding a fixed number of signs

Set $m=\operatorname{pow2ceil}(Q u^2)$ and $k=m/2$. Given at most $2Q$
integer linear forms on $m$ positions with polynomially bounded
coefficients, there is a common zero $z\in\{0,\pm1\}^m$ with exactly
$k$ nonzeros.

To see this write $m=4v$, with $v$ a power of two. Color all
$(2v-1)$-subsets by the values of the forms on their indicators. There
are at most $2^{O(Q\log M)}=2^{o(m)}$ colors, so some color contains
$2^{m-o(m)}$ sets. For sets $A,B$ in this class form the binary matrix
with entries
$$
                       \binom{|A\cap B|}{v-1}\pmod 2 .
$$
Its rank is at most $\binom m{v-1}$ by factoring through the
indicators of contained $(v-1)$-subsets. This is at most
$(4/3)^m3^{m/4}<2^{0.82m}$ by the binomial expansion. Over the binary
field $(1+t)^v=1+t^v$, so the displayed entry is one exactly when
$|A\cap B|$ is $v-1$ or $2v-1$. The matrix has diagonal one and cannot
be the identity. An off-diagonal one gives $z=1_A-1_B$ as required.
The same argument works on either prescribed half of $2m$ positions.

## The path

Use the parameters
$$
 L=Q+2,\qquad D=\operatorname{pow2ceil}(L),\qquad
 h=\operatorname{pow2floor}\left(\frac1g\sqrt{\frac{M}{2mD}}\right),
 \qquad r=(gh)^2,\qquad w=\frac{M}{Dr}.
$$
Here $h$ grows, $w\ge2m$, and all product dimensions are powers of
two. Each of four registers $A,B,S,V$ has length $M$. View $B,S$ as
$D$ packets of length $rw$. In packet $i$, for $1\le i<L$, use a
signed ternary vector $z_i$ of length $w$ with exactly $k$ nonzeros in
the first $2m$ positions. For real parameters $t_1,\ldots,t_L$ set
$$
 \begin{aligned}
 A&=t_1\mathbf1_M,\\
 B_i&=\frac{t_i+t_{i+1}}g\,(\mathbf1_r\otimes z_i),\\
 S_i&=h(t_i-t_{i+1})(e_1\otimes z_i).
 \end{aligned}                                                    \tag{2}
$$
Use one-based indices and zero unused packets. Partition $V$ into
$M/(2m)$ groups of $2m$ positions. In each group allow an independent
multiple of a signed ternary vector $f_j$ with exactly $k$ nonzeros.
These groups supply a large kernel dimension. We will choose all the
signs and supports during the transcript.

The [realization below](#a-sign-hadamard-with-a-constant-gap) copies
the entire tuple eight times on public coordinates, with zeros
elsewhere. Write $J$ for this placement, so $J^\top J=8I$.
Before placement the contribution of edge $i$ to squared norm is
$$
          kh^2\big((t_i+t_{i+1})^2+(t_i-t_{i+1})^2\big)
                    =2kh^2(t_i^2+t_{i+1}^2).                     \tag{3}
$$
In particular the columns $u_i$ of the map from $t$ are orthogonal.
Writing $f_j$ also for the column on the whole tuple, we have
$$
 P=\frac18J\left(\sum_{i=1}^L\frac{u_i u_i^\top}{\|u_i\|^2}
                   +\sum_j\frac{f_j f_j^\top}{k}\right)J^\top .
                                                                    \tag{4}
$$
Here $K=L+M/(2m)$. Coordinates in the placed space are constant up
to sign on disjoint groups of at least $8k$ entries, or zero. Thus
the maximum leverage is at most $1/(8k)\le K/M$. Take $D_0$ to be
the copies of $A$. The witness uses $t_i=1$ for all $i$ and $V=0$.

### What the first flags can reveal

For any known linear measurement of row $\ell_1$ norm at most one and
threshold $\tau>4/g$, report set when its absolute value on $p$ is at
least $3\tau/2$. This gives simultaneous legal bits for $x_*$ on both
instances, since the uncertainty in each value is at most $2/g$.
This includes the scaled coordinates and both signs of the pair
measurements in the [first construction](flags.md#first-call-fix-a-signed-subtotal)
whenever $1/\tau$ is polylogarithmic and $g$ grows faster than any
log power. Repeated slots, ties and halvings preserve the estimate.
The internal arithmetic registers there are below threshold from the
scaling, so they can all be reported clear. The length promise there
holds from the copies of $x_*$ alone. Thus even those first-call bits
can be supplied on a common transcript. This says nothing about fresh
bits for changed affine constraints.

### Answering the queries

Start with exact products. At query $i\le Q$ choose $z_i$ to annihilate
the contributions of $B_i$ and $S_i$ separately on **all** queries
through step $i$. For each query $v$ apply $J^\top$, sum the $r$
length-$w$ parts of its $B_i$ packet and take the first part of its
$S_i$ packet. These are the two forms to annihilate on $z_i$. The
coefficients remain polynomially bounded. Use the fixed-weight
construction on the first $m$ coordinates.

Return (4) with just the terms for $u_1,\ldots,u_i$. These columns
are determined, since $u_i$ reaches only as far as edge $i$. On query
$i$, the next column $u_{i+1}$ has zero pairing from edge $i$ by
the current choice, and from edge $i+1$ by its later choice. Every
subsequent column will also have zero pairing. Earlier replies
therefore remain exact. Pad an early stop with zero queries.

Choose the last edge $L-1=Q+1$ and every $f_j$ to annihilate all
queries. Make two choices, supported respectively on the first and
second sets of $m$ positions within the available $2m$ for each
vector. This completes two instances. On the last edge and the
entire register $V$ their permitted supports are disjoint.

For the real-query model round each query first to a common grid of
mesh at most $n^{-a-2}$ with polynomial denominator, and return the
exact product on that rounded vector. Clearing the denominator gives
the same integer argument with a larger fixed exponent. The rounding
error in Euclidean norm stays below $n^{-a}$ under either projector.

### Bounding a common answer

By the gap proved below, $y$ is within $\epsilon=O(n^{-1})$ in
Euclidean norm of an exact vector for each completion. The two exact
vectors differ by at most $2\epsilon$. On the first vector, the last
edge and $V$ together have norm at most $2\epsilon$ by disjointness.
Equation (3) bounds $|t_{L-1}|,|t_L|$ by $2\epsilon/(h\sqrt k)$.
Every nonempty $S_i$ support gives
$$
                  |t_i-t_{i+1}|\le(1+\epsilon)/h .
$$
Consequently every $|t_i|=O(L/h)$. Using (3) once more and counting
the eight copies gives
$$
       \|y\|_2^2=O(ML^2/h^2+kL^3+\epsilon^2)
                 =O(g^2mL^3).
$$
This proves (1), including for algorithms that never return a linear
combination of their observations.

### Matching the path bound from observed responses

On this family with the public packet layout, the upper bound on guaranteed length in (1), capped at $\sqrt n$, is sharp to constants. One can attain
$$
             \Omega\big(\min\{\sqrt M,g Q^2\log M\}\big)
$$
with the same $Q$ projector products, even in the noisy model above. This observation uses the whole response, including the small packet coordinates.

First query $p$. On any copy of the first $S_1$ packet the response has first part
$$
                       \frac{hM}{M+2kh^2} z_1 .
$$
The multiplier is known and bounded below by a positive constant, since $2kh^2\le M$. Suppose $z_i$ is known and $i<Q$. Query a vector obtained by placing $e_1\otimes z_i$ in $S_i$, zero elsewhere, and copying by $J$. On a copy of $S_{i+1}$ the first part of the answer is $-z_{i+1}/4$. In fact the only connecting column is $u_{i+1}$, with inner product $-hk$ before duplication, squared norm $4kh^2$ and next coefficient $h$. All query entries are ternary. Rounding to the nearest of the three possible values recovers the next entire word under error $n^{-a}$ for every fixed $a>0$ and large $n$.

After learning $z_1,\ldots,z_Q$ set
$$
                 t_i=(Q+1-i)_+/\max\{Q,h\},\qquad V=0 .
$$
The last edge vanishes, so every necessary slot in (2) is known. The peak is at most one because the steps are at most $1/h$ and $2/g\le1$. The output is exactly in the kernel and the anchor alone gives length at least $\sqrt{8M}\min(1,Q/h)$. Since $m$ is of order $Q\log^2 M$ and $D$ of order $Q$, this proves the claim. It gives no way to recognize this layout from an arbitrary submatrix.

## A sign Hadamard with a constant gap

We realize precisely the placed space of (2). All devices here are
used to prove existence. The solver sees neither the devices nor the
sign table.

### Enforcing signed constants

For each register prescribe disjoint groups where entries must be
constant up to given signs, with zero off their union. Use the whole
anchor as one group, one group per live packet of $B$ or $S$ on its
specified support, and one group for each $f_j$ on its support.
Write $W$ for normalized order-$M$ Walsh, $D_H$ for the diagonal sign
matrix equal to $+1$ on the union and $-1$ elsewhere, and $D_\sigma$
for the diagonal signs of the groups, extended by ones. For a register
$x$ impose
$$
    Wx-WD_Hx=0,\qquad
    WD_\sigma x-W\Pi_j D_\sigma x=0\quad(1\le j\le16),             \tag{5}
$$
where the permutations act independently on the groups and fix
unused coordinates. These are differences of normalized sign
Hadamards applied to the same register.

Here is a choice giving an absolute error bound for (5). On a group
of size $N$ choose 16 independent uniform permutations. For a fixed
set of size $l\le N/2$ the chance of fewer than $l$ directed edges
leaving it is at most
$\binom{16l}l(l/N)^{15l}$. Indeed specify $15l$ edges that must stay
inside and use sampling without replacement for each permutation.
Summing over sets and $l\ge1$ gives at most
$$
           \sum_{l=1}^{\lfloor N/2\rfloor}
                [16e^2(l/N)^{14}]^l <1 .
$$
Choose a successful family separately for each group. For a
nonnegative vector $v$ supported on at most half a group, integrate
the crossing count of the level sets of $v^2$ in both directions.
This gives
$$
 2\|v\|^2\le\sum_{j,i}|v_i^2-(\Pi_jv)_i^2|
       \le 8\|v\|\left(\sum_j\|v-\Pi_jv\|^2\right)^{1/2}.
$$
Subtract a median of any real vector and apply this inequality to
the positive and negative parts. Their squared edge differences sum
to at most the original squared edge difference. Distance squared to
the constants is thus at most 16 times the total squared permutation
residual. Summing over groups and using the first mask equation on
unused coordinates proves the asserted stability.

### Enforcing all edges at once

After (5) write $A=t_1\mathbf1_M$ and let $b_i,s_i$ be the amplitudes
of the prescribed patterns on $B_i,S_i$, zero outside $1\le i<L$.
Let $T$ move packet $i$ to $i+1$ for $1\le i<L-1$, killing all other
packets. It is a permutation after a mask. The required equations are
the single vector identity in dimension $D$
$$
              gh\,b+s-T(gh\,b-s)-2h t_1 e_1=0.                   \tag{6}
$$
Indeed the two combinations on edge $i$ must be $2h t_i$ and
$2h t_{i+1}$ respectively.

We give a full length-$M$ equation of normalized sign Hadamards for
(6). For any square dyadic order $j$ let $W_j$ be normalized Walsh,
$F_j=W_j\operatorname{diag}((-1)^{\sum_\ell x_{2\ell}x_{2\ell+1}})$
on binary column labels $x$, and $G_j=F_jW_j$. The order-four
calculation and tensor products give sign Hadamards $F_j,G_j$ and
$F_j\mathbf1_j=\sqrt j\,G_j e_1$, as in the
[line construction](line.md#a-constant-number-of-gates).
Write $d=(2h)^2$, $e=(g/2)^2$, so $de=r$. Use
$F_r=F_d\otimes F_e$ and $G_r=G_d\otimes G_e$.

Within each packet, signed permutations send $\mathbf1_r\otimes z_i$
for $B$ and $e_1\otimes z_i$ for $S$ to the same patterns with $z_i$
replaced by $c$, the indicator of the first $k$ positions in $w$.
Call the two signed permutations $U_B,U_S$. Apply
$$
       (W_D\otimes F_r\otimes W_w)U_B,\qquad
       (W_D\otimes G_r\otimes W_w)U_S
$$
to $B,S$ respectively. Their images are $W_D(gh\,b)$ and $W_Ds$
tensored with the common vector $G_r e_1\otimes W_w c$. For the
shifted terms insert the packet shift after the signed permutation
and before the tensor transform. For the anchor mask $A$ onto
the support of $e_1\otimes\mathbf1_d\otimes e_1\otimes c$ and apply
$W_D\otimes F_d\otimes G_e\otimes W_w$. Its image is
$W_D(2h t_1e_1)$ tensored with the same common vector. Thus adding
the five terms with the signs of (6) imposes exactly (6). Each
term is a normalized sign Hadamard after an optional coordinate mask,
since masks can be moved through signed permutations.

The residual in this length-$M$ equation after (5) is $\sqrt k$
times the norm of the left side of (6). To restore (6), keep
$gh\,b-s$ and $t_1$ fixed and subtract that left side from
$gh\,b+s$. This correction stays in the active packets. Its squared
cost in $B,S$ is $k/2$ times the squared norm of the left side, since
their squared amplitude weights are $rk$ and $k$. Thus the error
bound is independent of the path length.

### Slots, doubling and the gap

Use the [two outer Walsh layers](../hs-cube/equations.md#one-raw-sign-hadamard-with-selected-equations)
with both outer orders $R$. Each register gets four slots, as two
pairs. A baseline block row uses $(W,-W)$ in every pair. Eight more
rows each reverse one pair. Four more each use $(W,W,-W,-W)$ on one
register and the baseline elsewhere. Subtracting the baseline
enforces equality of consecutive slots within each register.

Each remaining block row imposes one full vector equation. Each
register has room for two terms. To realize twice a term $H x$ use
$(H,H)$, for twice a masked term $H P_I x$ use
$(H,H(2P_I-I))$, and for an absent term use $(W,-W)$. Absorb
negative signs into $H$. The row count is $13+4\cdot17+1=82$.
Fill unused blocks with Walsh. More explicitly, for the chosen
normalized blocks $H_{ab}$ and raw outer Walsh signs $\chi$ use
$$
 U[(a,\ell,p),(b,j,t)]
        =\chi_{\ell b}(H_{ab})_{pt}\chi_{aj}/R .
$$
Here the constant outer Walsh row and column have index zero.
Select the sixteen input slots at $j=0$ and the 82 block rows at
$\ell=0$, with all inner coordinates. These public sets $X,Y$
give $E=P_Y U|_X$ on the order-$R^2M$ normalized sign Hadamard.

With residual $\|Ev\|=\eta$ each consecutive slot difference costs
at most $R\eta$ by the row subtractions. Replacing all copies by the
first costs $O(\eta)$ since $R$ is absolute. Now (5) has errors
$O(\eta)$ after removing the constant outer scale. Restore (5) as
proved above, changing the tuple by $O(\eta)$. The remaining
length-$M$ equation still has error $O(\eta)$ since each of its five
terms is a contraction. Its correction gives
$\operatorname{dist}(v,\ker E)\le C_0\|Ev\|$ for an absolute $C_0$.

Finally apply the [half-support doubling](dense.md#compiling-linear-constraints)
to $U,X,Y$. In that notation the allowed inputs are $(x_0,w')$ with
$x_0=(v,0)$ on the first support and $w'$ on its complement. The
orthogonal involution $D'$ satisfies
$\|D'x_0-w'\|=\sqrt2\|C(x_0,w')\|$. Its compression to the first
support is $E^\top E$. Thus $v$ is within
$C_0^2\sqrt2\|C(x_0,w')\|$ of a corrected $v'\in\ker E$.
On that kernel $D'(v',0)=(0,v')$, so changing the other half costs at
most the same amount plus the original involution residual. This
proves the absolute gap and exactly the eight copies used in (4).

## Small check and boundary

Take $M=2048$, $L=3$, $k=2$, $g=4$, $h=2$ in (2), before copying.
The public anchor projects onto $u_1$ with coefficient $128/129$.
The peak is $256/129$. The two choices of final edge in the following
check give identical anchor projections. A common exact solution has
$t_2=t_3=0$ and therefore $|t_1|\le1/2$ at unit peak. The largest
common squared length is 516, against a witness of squared length
2112 on either path. This example checks the path calculation only,
outside the asymptotic mask sizes and without the independent groups.

~~~python
from fractions import Fraction as F

def columns(last):
    def vector(t):
        x = [t[0]] * 2048
        for i, z in enumerate(([1, -1, 0, 0], last)):
            x.extend(F(t[i] + t[i+1], 4) * a for a in z * 64)
            x.extend(2 * (t[i] - t[i+1]) * a for a in z)
        return x  # omit the zero padding
    return [vector(t) for t in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]

def dot(x, y):
    return sum(a*b for a, b in zip(x, y))

A = columns([1, -1, 0, 0])
B = columns([0, 0, 1, -1])
assert A[0] == B[0]
for U in (A, B):
    assert all(dot(U[i], U[j]) == 0 for i in range(3) for j in range(i))
    assert [dot(x, x) for x in U] == [2064, 32, 16]
    assert F(2048, dot(U[0], U[0])) * max(map(abs, U[0])) == F(256, 129)
    x = list(map(sum, zip(*U)))
    assert max(map(abs, x)) == 1 and dot(x, x) == 2112
    assert dot(U[0], U[0]) / max(map(abs, U[0]))**2 == 516
~~~

The [real rotation obstruction](../hs-structure/whole-cube.md)
allows exact products on arbitrary real vectors with the original
orthogonal map and its transpose. Here the original maps have exact
sign entries, and access is to their kernel projectors under the
specified precision rules. With arbitrary exact real queries one
can separate the finite set of possible projectors at each order in
one call. For example use $(1,t,\ldots,t^{n-1})$ with $0<t<1$
avoiding the finitely many roots for distinct projectors, and allow
unlimited enumeration. In the unrestricted real-subspace variant of
(2), arbitrary exact queries can instead be handled by replacing
each ternary mask by a vector of squared norm $k$ and peak at most
one in the common null space on its chosen $m$ positions. A vertex
of the cube section saturates at least $m-2Q\ge k$ positions, by
the dimension count, so scaling down suffices. Formula (3) and the
transcript are unchanged. For the bound on the differences use that
the mask has peak at least $\sqrt{k/m}$, and for leverage use its
squared norm $k$ and the peak bound directly in (4).

Access to entries or products of the sign table can reveal the
private masks used in (5). Neither that access nor new flag calls
on auxiliary kernels is covered by (1). The result leaves
[unrestricted HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
open.
