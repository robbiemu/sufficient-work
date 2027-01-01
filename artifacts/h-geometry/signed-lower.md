# An adaptive lower bound even when the signs are free

For every sufficiently large power of two $T$ there is a **fixed** integer
vector $x\in\{1,\ldots,T\}^T$ with the following property. On a supplied
order-$T$ sign Hadamard $H$, returning **any** sign vector $s$ and the
exact product $H\operatorname{diag}(s)x$ takes
$\Omega(T(\log T)^{3/2})$ deterministic scalar entry probes in the worst
case. The signs may depend on the whole adaptive transcript.

By the [outer amplification](amplification.md), for every sufficiently
large power of two $d$ this forces $\Omega(d(\log d)^{3/2})$ probes for
[HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) itself on
one positive integer bank row, even when **only the mask** is requested.
All setup counts and computation between probes is unrestricted. Both
bounds are compatible with near-linear time. Logarithms are base two
except for $\ln$.

The [subset product argument](product-lower.md) gives many matched inputs
with one common product for a prescribed vector. Changing its signs can
destroy the match. Here we use independent inputs to two parties and
bound the size of a transcript rectangle on which *any one* signed
product is constant. The parties act in alternating order. If Alice can
change a stage while keeping her later stages fixed, equality of the
final products constrains Bob's choices just before that stage.

## The two parties

Put
$$
 k=\left\lfloor\sqrt{(\log T)/4}\right\rfloor,\qquad
 n=4^k,\quad r=k,\quad h=(\log n)^2,\quad M=T/n .
$$
There are $r$ pairs of size-$n$ digits, followed by one padding digit of
size $P=T/n^{2r}$. Thus $h=4k^2\sim\log T$ and $2^h\le T$.
We work with orthogonal matrices, dividing raw sign Hadamards by the
square root of their orders.

There is an absolute $0<\rho\le10^{-6}$ and an alphabet of
$K=\lfloor 2^{\rho n h}\rfloor$ normalized order-$n$ Hadamards such that
for distinct letters $C,D$,
$$
 \sum_j |(C^\top D)_{jj}|\le .01 n,\qquad
 \sum_j |(CD^\top)_{jj}|\le .01 n.                         \tag{1}
$$
Indeed draw independent normalized trees as in
[the linear statistic bound (2)](rank-tail.md#a-tree-with-a-linear-statistic-bound).
Conditional on $D$, the first sum is the maximum of
$\langle C,DS\rangle_F$ over diagonal signs $S$, and the second uses
$SD$. All targets have operator norm one. With threshold $.01 n$, the
tail for each is at most $2^{-cnh}$ for some absolute $c>0$. Taking
$\rho\le c/4$, a union bound over $2^{n+1}$ targets per pair and all
pairs succeeds for large $k$. Repeated letters would violate (1).

In pair $i$, Bob acts on the first digit by $B_i$, then Alice on the
second by $A_i$. A stage uses one independently chosen letter on each
of the $M$ lines obtained by fixing every other digit. The last step
is a public normalized Walsh transform on the padding digit. Every
choice gives a normalized Hadamard. Each factor is orthogonal, and for
any physical entry there is just one path. The intermediate digits are
the output digits already processed and the input digits still to be
processed. Thus the entry is a product of local signs divided by
$\sqrt T$. We use the uniform product measure on all the letter choices.

## A change by Alice tests many of Bob's lines

Fix a stage $i$. Suppose $A_i'$ differs from $A_i$ on more than $.9M$
lines and put $U=(A_i')^\top A_i$. By (1), the sum of squares of the
off-diagonal entries of $U$ exceeds $.9\cdot .99 T$. Split the values
of Alice's digit into $L,R$ and let $P_L,P_R$ denote the coordinate
projections, zeroing the other side. There is a split with
$$
 C=P_L U P_R,\qquad \|C\|_F^2>.22T.                         \tag{2}
$$
Assign each value independently to either side with equal probability.
Every off-diagonal entry of $U$ changes Alice's digit and survives with
probability $1/4$. Fix a qualifying split for each such ordered pair of
Alice stages.

Each Bob line lies entirely on one side. Call a line $J$ rich if
$\sum_{j\in J}\|C e_j\|_2^2\ge .1n$, where $e_j$ is a coordinate
vector. These lines lie in $R$. Each line contributes at most $n$, so
(2) gives at least $.1 M$ rich lines.

If $B_i'$ differs from $B_i$ on more than $.01 M$ rich lines, then
$$
 \operatorname{rank}\big(C(B_i-B_i')\big)\ \ge\ T/2500.       \tag{3}
$$
To see this, write $X=B_i-B_i'$. The matrix $C^\top C$ acts within
Alice lines and $XX^\top$ within Bob lines. Two different coordinates
cannot lie together on both kinds of line. Consequently
$$
 \|CX\|_F^2
 =\operatorname{tr}(C^\top C XX^\top)
 =\sum_j\|C e_j\|_2^2\,\|X^\top e_j\|_2^2 .
$$
On a changed rich line, $\|X^\top e_j\|_2^2=2-2(B_i(B_i')^\top)_{jj}$.
The weights $\|C e_j\|_2^2$ are at most one. By (1), that line contributes
at least $2(.1-.01)n=.18 n$. Thus $\|CX\|_F^2>.0018 T$ while
$\|CX\|_{\rm op}\le2$. Dividing by four proves (3).

## The tests for a fixed pair of inputs

Write $a=(A_1,\ldots,A_r)$ and $b=(B_1,\ldots,B_r)$. For any starting
vector $v$, put
$$
 w_i=A_{i-1}B_{i-1}\cdots A_1B_1v,\qquad w_1=v .
$$
Call $(a,b)$ **good for $v$** if, for every $i$ and every pair of
alternatives $A_i',B_i'$ satisfying the distance conditions of (2) and
(3), one has
$$
 C(B_i-B_i')w_i\ne0.                                        \tag{4}
$$
For fixed $(a,b)$ these are at most $rK^{2M}$ linear tests on $v$, each
of rank at least $T/2500$ because the prefix taking $v$ to $w_i$ is
invertible. If the coordinates of $v$ are independent with largest atom
at most $\alpha$, the probability of failing any test is at most
$$
 rK^{2M}\alpha^{T/2500}.                                    \tag{5}
$$
Indeed, conditioning on the coordinates outside a set of pivot columns
leaves at most one choice on those columns for the test to vanish.

Draw the coordinates of $x$ independently and uniformly from
$\{1,\ldots,2^h\}$. Apply (5) to $v=\operatorname{diag}(s)x$ and take a
union bound over all signs. For every fixed pair $(a,b)$ the probability
of failing for even one signing is at most
$$
 2^T r\,2^{2\rho Th-Th/2500}=o(1).
$$
Averaging over the private inputs gives a **single** $x$ for which at
least half the pairs are good for every signing. This choice precedes
the probe algorithm.

## Counting inside a rectangle

Consider any Cartesian product $\mathcal A\times\mathcal B$ of private
input sets on which the final transform of a fixed vector $v$ is
constant. We claim that the unconditional product measure of pairs in
this rectangle good for $v$ is at most
$$
 2^{-\Omega(r M\log K)}.                                   \tag{6}
$$
The estimate is uniform in $v$.

Read a tuple in $\mathcal A$ backwards. At the suffix $a_{>i}$ call
stage $i$ large if the number of possible next values $A_i$ is greater
than $2^M K^{.9M}$. Otherwise there are at most that many choices.
The proportion among all $K^{rM}$ Alice tuples belonging to
$\mathcal A$ with fewer than $r/2$ large stages is at most
$$
 2^r(2^M K^{-.1M})^{r/2}.
$$
Indeed specify the set of large positions, then count backwards using
at most $K^M$ options at each large position. This already has the
bound in (6).

Fix any remaining Alice tuple $a$. For every large stage there is
$a'\in\mathcal A$ agreeing with $a$ after $i$ and differing on more
than $.9M$ lines at $i$, since the Hamming ball of radius $.9M$ has
size at most $2^M K^{.9M}$. Fix one such witness per large stage.
Earlier Alice stages may change arbitrarily.

Now read Bob's tuples forwards, counting only $b\in\mathcal B$ good
with $a$ for $v$. At a large stage fix the prefix $b_{<i}$ and the
letters of $B_i$ on lines in $L$. Let $w_i'$ be the vector obtained
using $a'$ in the prefix instead of $a$. Both $w_i$ and $w_i'$ are
fixed. The two choices $(a,b),(a',b)$ have the same output and all
stages after $i$ agree. Cancel that common invertible suffix to get
$$
 A_iB_iw_i=A_i'B_iw_i',\qquad U B_iw_i=B_iw_i'.
$$
Projecting to $L$ gives
$$
 C B_i w_i=P_L B_i w_i'-P_L U P_L B_iw_i.                  \tag{7}
$$
The right side is fixed since Bob's lines preserve the split. Every
other extension with the same prefix and $L$ letters satisfies (7)
too, even if its later Bob stages are different. Subtracting the two
equations and applying (4) to the first extension shows that the
letters on the rich lines can differ on at most $.01M$ of them.

Thus, for each choice on $L$ that has a good extension, choose one
such extension as center. If there are $m_*\ge .1M$ rich lines, the
options there number at most $2^{m_*}K^{.01M}$. Allow all letters on
all other lines, including the choices on $L$. The total number of
possible $B_i$ at this prefix is at most
$$
 K^{M-m_*}2^{m_*}K^{.01M}\le K^M\,2^M K^{-.09 M}.
$$
The fraction of all Bob tuples counted for this $a$ is therefore at
most $(2^M K^{-.09 M})^{r/2}$. Combining the two bounds proves (6).
The opposite reading orders let us charge a restriction at many stages
without assuming independence after conditioning on a transcript.

For a small example of (7), take two digits of size two and the letters
$F=W_2/\sqrt2$ and $JF$, where $J$ rotates a plane by $90$ degrees
counterclockwise. Let Alice use $F$ on both lines, with alternative
$JF$ on both. Then $(JF)^\top F=J$. Take the first value of Alice's
digit as $L$ and the second as $R$. Writing $B_L,B_R$ for the two Bob
letters, (7) reads $-B_R w_R=B_L w_L'$. If $w_R=(1,2)^\top$, the two
possible values of $B_R w_R$ are $(3,-1)^\top/\sqrt2$ and
$(1,3)^\top/\sqrt2$. Fixing the right side leaves at most one letter
on $R$. If $w_R=0$ the two choices agree, illustrating why we need
the nonvanishing tests. This example only illustrates the projection.

## Charging probes and passing to mask selection

The parties simulate each adaptive entry probe by sending one bit each,
the product of their local signs along the unique path. The public
factor is known. A fixed transcript gives a rectangle since each
message depends only on the speaker's input and the preceding bits.
At a leaf both $s$ and the product are fixed. Apply (6) with
$v=\operatorname{diag}(s)x$. At least half the total input measure is
good for every signing, so a tree using $q$ probes satisfies
$$
 2^{2q}\,2^{-\Omega(rM\log K)}\ge1/2.
$$
This gives $q=\Omega(rTh)=\Omega(T(\log T)^{3/2})$.

For the mask-only claim take $T=2^{\lfloor(\log d)/8\rfloor}$ and
$B=d/T$. Use the raw outer grid
$$
 H_{\rm out}[(a,y),(b,j)]=W_B[a,b]H_b[y,j]
$$
with $B$ independent inner sign Hadamards and repeat $x$ in each
block. Let $q_x$ be the optimal worst-case probe depth for the signed
task above. Use the [remaining-depth adversary](amplification.md#the-direct-sum)
in each block. A block with fewer than $q_x$ probes has positive
remaining depth, so for its returned signs the compatible products
vary in some row. In raw signs the range there is at least two by
integrality and fixed parity.

With $\lambda=\sqrt{2\ln(4d)}$, the sum of the block ranges at any
inner row is at most $2\lambda\sqrt B\,\|x\|_2$, since the compatible
blocks vary independently and outer row zero sums their answers.
Summing over $T$ rows, at most $T\lambda\sqrt B\,\|x\|_2$ blocks have
positive depth. This is at most $B/2$ for large $d$, since
$\|x\|_2^2\le T^3$ and $4\lambda^2 T^5\le B$. Hence the mask alone
costs at least $Bq_x/2=\Omega(d(\log d)^{3/2})$ probes.

The choice of magnitudes matters. The normalized tree letters all fix
the constant vector, so on the unpadded family with a flat input the
all-positive signing has a known exact product. With a general supplied
Hadamard and full flat support one can instead copy a single row.
Neither shortcut gives the required signed product for the fixed
integer input constructed here.
