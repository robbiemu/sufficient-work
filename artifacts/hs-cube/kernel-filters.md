# When every coordinate needs a long polynomial

The [slack request](slack.md#the-weaker-request) can avoid the
[Boolean obstruction](kernel-search.md) near saturation. There is
still a spectral obstacle. We construct real sign Hadamards where
**every** coordinate fails the
[polynomial approximation test](slack.md#constructing-one-direction-without-a-basis)
at polylogarithmic degree. Short iterations from either side can fail
even if they need just **one** direction and the two wide boxes are
removed. On the same tables, a change of basis gives a deterministic
solution in charged near-linear time from scalar entries.

## Separation

Take sufficiently large dyadic $t$, put
$$
 r=t^2,\qquad m=t/4,\qquad L=t^{12},\qquad n=2rL^2=2t^{26}.
$$
There are normalized sign Hadamards $H$ of order $2n$ with allowed
input half $J$, narrow output half $-$ and wide output half $+$.
Use $A_\pm=H_{\pm,J}$ and write
$$
              T=A_-^\top A_-,\qquad P=\operatorname{proj}_{\ker A_-}.
$$
These meet the slack promise with $D=I$, $l=n$, $b=1$, $s=n/4$.
In fact $\operatorname{rank}P=(r-2)L^2$ and every nonzero singular
value of $A_-$ is at least $1/t$. The two row norm bounds on
$P,A_+P$ follow by contraction.

* For every $i$ and real polynomial $p$ of degree less than $m$
  with $p(0)=1$,
  $$
             \|e_i^\top(p(T)-P)\|\ \ge\ 1/t^2 .                     \tag{1}
  $$
  The polynomial may depend on $i$ and the entire signed table.
* Start with up to $t$ coordinate vectors on either side. Use fewer
  than $2m$ products by $H,H^\top$, any projections onto the two
  halves on the current side, and arbitrary scalar linear combinations
  on each side. Every resulting input $z$ supported on $J$ satisfies
  $$
                    \|z\|^2\le25t^5\|A_-z\|^2 .                   \tag{2}
  $$
  Choices may depend on the whole table and the work between products
  is unrestricted. Products here may use real data. With
  $h=n^{-1}$ even $\|A_-z\|_\infty\le2h$ forces squared length at most
  $100t^5/n=o(1)$.
* More generally, after seeing the construction up to a final row
  and column signing, specify a dictionary of at most
  $\exp(t/1000)$ real vectors on the two sides. Some final signing
  gives (2) simultaneously for **every** choice of at most $t$
  starts from this dictionary. Which vectors to use may be decided
  after the signing. The coordinate version holds for every final
  signing.

In (2) it is the resulting span that is restricted. New masks within
the halves, moving a vector to the other side without a product, or
constructing arbitrary new starts from readings would be different
operations. The [earlier fixed-space obstruction](../hs-structure/spans.md)
uses peaks at both ends and survives unbounded iteration. Here the
narrow image alone forces short length at low degree. The conclusion
also constrains high-rank filters with sparse or low-rank corrections,
as quantified below.

## A block with two intermediate eigenvalues

All Walsh matrices $W$ in this note are normalized. Start with
$W_2\otimes W_2\otimes W_r$ of order $4r$, using column labels
$(x,y,i)$ and row labels $(u,v,k)$. For $1\le j\le m$ set
$$
           d_j=(2j-1)^2,\qquad \lambda_j=d_j/r,\qquad
           \rho_j=\lambda_j(1-\lambda_j).
$$
In a block of type $j$ keep columns with $y=0,i\ne0$ or $y=1,i=0$,
for both $x$. On the narrow side keep both $v$ and the first $d_j$
indices $k$ at $u=0$, the first $r-d_j$ at $u=1$.
These are halves. Move the selected rows and columns to the first
halves and allow signed permutations within each of the four halves.
Call such a block $F$.

The Gram matrix $T_F$ of the selected square has eigenvalues
$$
 0,\quad 1,\quad \lambda_j,\quad 1-\lambda_j
 \qquad\text{with multiplicities}\quad r-2,\quad r-2,\quad 2,\quad 2 .
                                                                    \tag{3}
$$
Indeed undo the permutations, change basis in $x$ and undo the mixing
in $v$. For a slice with $k$-set $E$ of size $d$, one part is
$W_r[E,i\ne0]$ with row Gram $I-\mathbf1\mathbf1^\top/r$ and the
other is the single column $W_r[E,0]$. The intermediate squared
singular values are $1-d/r$ and $d/r$. Use both slice sizes.

Moreover $T_F(I-T_F)$ has **strictly positive diagonal**.
In the first part a right vector for $1-d/r$ is proportional to
$W_r[E,i\ne0]^\top\mathbf1$. All entries are nonzero since $d$ is odd.
The singleton part already has positive intermediate eigenvalue.
The $x$ basis change combines orthogonal slices with equal squared
coefficients. Signs and permutations preserve positivity.

## Spreading the intermediate modes over the coordinates

Use the [three-stage layout](equations.md#one-raw-sign-hadamard-with-selected-equations)
with $L^2$ blocks $F_{ab}$. Before the final signing the entries are
$$
 H_0[(a,\ell,p),(b,k,q)]
             =W_L[\ell,b]\, F_{ab}[p,q]\, W_L[a,k].                \tag{4}
$$
Keep the inner halves just described, independently of the other
indices, ordering the physical table accordingly. Both outer Walsh
operations preserve the respective halves. Thus this is a normalized
sign Hadamard, and the restricted Gram matrix is orthogonally
equivalent to the direct sum of all $T_{F_{ab}}$. This proves the
rank and singular value claims. The type and inner permutations will
vary between blocks.

For each $\lambda_j$ consider its orthonormal input eigenvectors $e$
on $J$, taking the two vectors per block of this type. Pair them
with unit vectors on the other three halves by
$$
 f_-=\frac{P_-H_0 e}{\sqrt{\lambda_j}},\qquad
 f_+=\frac{P_+H_0 e}{\sqrt{1-\lambda_j}},\qquad
 g=H_0^\top(\sqrt{1-\lambda_j}\,f_- -\sqrt{\lambda_j}\,f_+).
$$
Here the $P_\pm$ are ordinary masks and we extend by zeros. The
Gram identity gives $g$ supported on $J^c$. The four lists are
orthonormal on their respective halves. In the corresponding two
input and two output coordinates $H_0$ acts as
$$
             \begin{pmatrix}
                \sqrt{\lambda_j}&\sqrt{1-\lambda_j}\\
                \sqrt{1-\lambda_j}&-\sqrt{\lambda_j}
             \end{pmatrix}.                                       \tag{5}
$$

Let $\Phi_j$ act on the direct sum of the four physical halves.
It takes the coordinates on each of the lists $e,g,f_-,f_+$
and **adds** these four vectors using the pairing. Put
$$
              \omega=\frac1{rm},\qquad \theta=t^{-2}.
$$
The blocks can be chosen so that simultaneously
$$
           \|\omega^{-1}\Phi_j^\top\Phi_j-I\|_{\max}\le\theta
                     \qquad(1\le j\le m).                         \tag{6}
$$
Here the norm is maximum absolute entry.

To prove this, draw the types independently uniformly, and within
each block independently permute and sign each of its four halves.
Use the paired lists transported by these signed permutations.
On the input side, columns supported at different $b$ have zero
inner product under $\Phi_j$. At equal $b$ each entry of the Gram
is $1/L$ times a sum over $a$ of independent values of magnitude at
most one. Indeed the two outer Walsh factors contribute a sign
times $1/L$, and the inner products are entries of a rank-two
projection or a paired partial isometry, zero on the wrong types.
For equal inner coordinate on the same half the inner expectation
is $2/(2rm)=\omega$ by uniformity. All other inner expectations
vanish by the random signs. Summing over $a$ uses Walsh orthogonality
in $k$. This gives expectation $\omega I$ across both input halves.
The output calculation interchanges $a,b$. An input and an output
coordinate share just one block, so their Gram entry has magnitude
at most $1/L$ deterministically.

For a same-side entry the tail above $\omega\theta$ in absolute
deviation is at most $2\exp(-L\omega^2\theta^2/2)$. For example the
log moment generating function of a centered variable originally
in $[-1,1]$ has second derivative at most one by the tilted variance.
This proves the estimate by multiplying moments. Since
$L\omega^2\theta^2=16t^2$ and $1/L\le\omega\theta$, a union bound
over $m(4n)^2$ entries gives (6). Fix such a table.

## Interpolation at zero

For the $m$ nodes $\lambda_j$ the Lagrange weights $w_j$ at zero
satisfy
$$
       |w_j|=\prod_{i\ne j}\frac{(2i-1)^2}{|(2i-1)^2-(2j-1)^2|}
           \le \prod_{i\ne j}\frac{i^2}{|i^2-j^2|}
           =\frac{2(m!)^2}{(m-j)!(m+j)!}\le2 .                    \tag{7}
$$
For each pair the smaller to larger ratio decreases on replacing
the indices by indices minus $1/2$. Each factor increases with that
ratio. The factorial formula follows by factoring the differences
of squares.

On the input half $J$, the corresponding diagonal block of
$\Phi_j^\top\Phi_j$ is the spectral projection at $\lambda_j$.
Each diagonal entry is at least $\omega/2$, unchanged by final
signs. Therefore the squared error in (1) is at least
$(\omega/2)\sum_j |p(\lambda_j)|^2\ge\omega/(8m)$ by (7)
and Cauchy–Schwarz. This is $2/t^4$, proving (1).

## Allowing choices from a dictionary

Let $\Sigma$ denote the diagonal signs on the direct sum of the
input and output sides. Apply these to the columns and rows of
$H_0$, giving $H$. The new paired coordinate maps are $\Phi_j\Sigma$.
For a choice of starts, let $V$ be the direct sum of their spans
after restriction to each of the four halves. We claim that for
some signing, simultaneously over all allowed choices,
$$
          \|\Phi_j\Sigma v\|^2\ge(\omega/2)\|v\|^2
               \qquad(v\in V,\ 1\le j\le m).                     \tag{8}
$$
For coordinate starts alone (6) suffices for every signing by
$\|v\|_1^2\le t\|v\|^2$.

For general starts take independent uniform signs. For a fixed unit
$v$, the diagonal error after normalizing by $\omega$ is at most
$\theta$. Write the off-diagonal error as
$X=\sum_{i\ne k} c_{ik}\sigma_i\sigma_k$, where
$|c_{ik}|\le\theta |v_i v_k|$. For even $q\ge2$,
$$
                      \|X\|_{L_q}\le4q\theta .
$$
Indeed keep terms with $i$ in a random subset and $k$ outside, with
independent fair memberships. Four times the mean over the subset
recovers $X$. At a fixed cut use the sign moment inequality
$\|\sum a_i\sigma_i\|_{L_q}\le\sqrt q\,\|a\|_2$ on one side and
then the other, using the triangle inequality in $L_{q/2}$ on
the intervening sum of squares. This bounds the cut sum by
$q\|c\|_F\le q\theta$. The sign inequality follows by expanding
the even moment and counting pairings.

Take $q$ the largest even integer at most $t^2/64$. The chance of
$|X|>1/4$ is at most $4^{-q}$. Each $V$ has dimension at most
$2t$ and a $1/8$-net of its unit sphere of size at most $17^{2t}$
by disjoint balls. There are at most $(1+\exp(t/1000))^t$ choices
of starts. The union bound over these nets and the $m$ indices
tends to zero. On each span the normalized Gram error in operator
norm is at most $(1/4+\theta)/(1-2/8)<1/2$, by approximating a
maximizing unit vector. This proves (8).

## Why a short product sequence fails

Fix the actual scalar coefficients and expand a resulting vector
into paths of products with half projections between them, inserting
the sum of the two projections for an unmasked step. Let $\Pi_j$
denote the spectral projection of $T$ at $\lambda_j$. In the paired
coordinates, $\Pi_j z$ is the image under $\Phi_j\Sigma$ of
$$
 \big(v_J(\lambda),\
       \sqrt{\lambda(1-\lambda)}\,v_{J^c}(\lambda),\
       \sqrt\lambda\,v_-(\lambda),\
       \sqrt{1-\lambda}\,v_+(\lambda)\big)
                 \quad\text{at }\lambda=\lambda_j,                 \tag{9}
$$
where $v_B$ is a vector polynomial on the corresponding starting
span of degree less than $m$. In (5) each edge contributes a signed
square root. Edges with factor $\sqrt\lambda$ cross the partition
$\{J,+\},\{J^c,-\}$ and the other edges cross
$\{J,-\},\{J^c,+\}$. Their parities are determined by the starting
half since the path ends at $J$. Removing the displayed factors
leaves at most half the path length in degree. This argument allows
all scalar decisions to depend on the full table.

At zero only paths between $J$ and $+$ contribute, giving
$$
                 Pz=P\big(v_J(0)+H^\top v_+(0)\big).
$$
Indeed $H$ takes an input kernel vector entirely into $+$, and
the reverse product brings it back unchanged. Read the path
backwards from such a vector.

Set $V_0(\lambda)=(v_J(\lambda),v_+(\lambda))$ and let
$\Delta=\|A_-z\|$. By (8), (9) and $1-\lambda_j\ge3/4$,
$$
    \sum_j\lambda_j\|V_0(\lambda_j)\|^2
       \le\frac{3}{\omega}\sum_j\lambda_j\|\Pi_j z\|^2
       \le\frac{3\Delta^2}{\omega}.
$$
By (7), $\sum_j |w_j|^2/\lambda_j\le8r$. Interpolation and
Cauchy–Schwarz now give $\|Pz\|^2\le2\|V_0(0)\|^2\le48r\Delta^2/\omega$.
By (3) the other component has squared length at most $r\Delta^2$.
This gives (2).

### Sparse coefficients and a low-rank correction

Let a matrix $Y$ have columns obtained in the model of (2), each
from at most $u$ dictionary vectors, possibly different by column.
Allow a completely arbitrary additive correction $E$ of rank $k$
and put $Z=Y+E$. If $u(k+1)\le t$ then
$$
           \|Z\|_F^2\le25t^5\|A_-Z\|_F^2+k\|Z\|_{\rm op}^2 .         \tag{10}
$$
For instance $Y=\sum_{j<m}T^j B_j$ is covered when for each column
index the union of the supports of that column across the $B_j$ has
size at most $u$. These sparse coefficients can be chosen after
seeing every sign.

To see (10), take an orthonormal row basis $U$ of the row space of
$E$. For each set of $k+1$ columns take the vector $c$ of alternating
$k$-minors of their restriction in $U$, zero elsewhere. Each $c$
lies in $\ker E$ by expansion of a determinant with repeated rows.
Their outer products sum to the projection onto $\ker E$, by
Cauchy–Binet on the matrix obtained by appending a test row to $U$.
Its Gram determinant is the squared distance of that row from the
row span. Thus summing (2) on $Zc=Yc$ bounds the squared Frobenius
norm on $\ker E$. Here the polynomial description (9) is closed
under sums with the same degree bound, so only the union of the
starts matters. The remaining $k$ directions give the last term.

## Solving the same family from scalar entries

Use the public coordinate layout of (4), including the inner halves.
The types, signed permutations and final signs are unknown. The
following algorithm works for **all** such choices. Only the proof of
the obstruction needed (6). We use the charged
[exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement)
including the cost of large-register arithmetic.

First absorb the final signs at $\ell=0$ and $k=0$ into the blocks.
The relative output signs as $\ell$ varies can be read from one full
column at $b=0$ by comparison with $\ell=0$. Similarly one row at
$a=0$ gives the relative input signs as $k$ varies. On the slice
$\ell=k=0$, each block is a signed permuted Walsh table available
at one raw probe per entry.

Learn each such table of order $4r$ by the
[binary pivots](../kh-sprint-2026-12-19/h1/probes.md#adaptive-recovery-at-rank-at-most-one-above-walsh).
Removing signs with a reference row and column gives a bit matrix
of rank $\log_2(4r)$ with distinct rows, by translation of the
two Walsh label sets. Until this many pivot columns have been
read, two row restrictions agree. Read those rows and choose a
column distinguishing them. It is independent of the columns so
far. Reading a dual row basis then gives the coordinates of all
columns by binary elimination, hence a Walsh circuit. All $L^2$
blocks together cost $\widetilde O(n)$ probes and work. The outer
Walsh transforms and signs complete a circuit of size
$O(n\log(2n))$ in either direction.

For each block form the circuit of $Q_F=T_F(I-T_F)$. From (3)
$Q_F^2=\rho_j Q_F$. Recover its scalar by one column,
$$
             \rho_j=\frac{\|Q_F e_1\|^2}{e_1^\top Q_F e_1},
$$
using the positive diagonal proved above. Take a power of two $c_F$
such that $1/2<c_F\rho_j\le1$. This costs $O(\log r)$ comparisons
since $\rho_j\ge3/(4r)$. Use the local operator
$$
              Y_F=c_F(I-T_F)(\rho_j I-Q_F).
$$
It equals $c_F\rho_j$ times the exact kernel projector of the block.
Combine these operators by the physical signed input Walsh change of
basis in (4), giving $Y$. Thus $A_-Y=0$, $\|Y\|_{\rm op}\le1$,
and $\|Y\|_F^2\ge n/16$. This uses many different scalar coefficients
in the transformed basis. In physical coordinates the operation
mixes positions inside $J$.

Apply the [capped direction construction](../h-circulant/balance.md#the-direction-operation)
to the rows of $Y,A_+Y$ with weights $-1$ on the former and zero on
the latter. The row norms are at most one. The circuit size is
$\widetilde O(n)$ and the realized entries have a common denominator
with $O(\log n)$ bits. Indeed $L,4r$ are squares of powers of two,
$\rho_j=d_j(r-d_j)/r^2$, and the circuit composes only constantly
many normalized transforms and dyadic coefficients. The construction
uses exact registers inside the learned circuits. It gives signs $v$
with $\|Yv\|^2\ge\|Y\|_F^2$ and both peaks at most
$F_*=16\cdot10^4\lceil\ln(256n)\rceil^5$. Return $Yv/F_*$.
It has squared length at least $n/(16F_*^2)$, both wide boxes at one
and zero narrow output. This meets the slack request for every fixed
$c_0\ge12$ there at sufficiently large $n$.

The distinction is visible for $t=8$. The two interpolation nodes
are $1/64$ and $9/64$, with weights $9/8,-1/8$. A single affine
polynomial normalized at zero cannot kill both. Inside a known block,
the factor $\rho_j I-Q_F$ kills both intermediate eigenvalues at once
and $I-T_F$ kills the eigenvalue one. The public indexing permits us
to separate these blocks. The result leaves open how to find useful
changes of basis for a general half pair or for the particular
equation tables in [the slack reduction](slack.md#spending-the-products).
It gives no general product lower bound and leaves
[unrestricted HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
open.

## Exact controls

Run the Python 3 block below. It checks the interpolation weights up
to $m=32$ and both inner types at $t=8$. The integer matrices called
$T,Q,Y$ clear the denominators of $T_F,Q_F,Y_F/c_F$ respectively.
The output is <code>1 4 62</code> and <code>9 4 62</code>. This
checks neither the probabilistic existence of (6) nor the full
sign selection.

```python
from fractions import Fraction
from math import prod

for m in (1, 2, 4, 8, 16, 32):
    x = [(2*j-1)**2 for j in range(1, m+1)]
    weights = [prod(Fraction(v, v-u) for v in x if v != u) for u in x]
    assert max(map(abs, weights)) <= 2
    for k in range(m):
        assert sum(w*u**k for w, u in zip(weights, x)) == (k == 0)

def mul(A, B):
    cols = list(zip(*B))
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in A]

def sub(c, A):
    return [[c*(i == j)-x for j, x in enumerate(row)] for i, row in enumerate(A)]

def trace(A):
    return sum(row[i] for i, row in enumerate(A))

r, d = 64, 256
J = [i for i in range(d) if (i//r % 2 == 1) == (i % r == 0)]
for k in (1, 9):
    R = [i for i in range(d) if i % r < (k if i < 2*r else r-k)]
    gram = [sum((-1)**((i & j).bit_count() % 2) for i in R) for j in range(d)]
    T = [[gram[i ^ j] for i in J] for j in J]
    Q = mul(T, sub(d,T))
    h = 16*k*(r-k)
    assert all(row[i] > 0 for i, row in enumerate(Q))
    assert mul(Q,Q) == [[h*x for x in row] for row in Q]
    Y = mul(sub(d,T),sub(h,Q))
    assert not any(any(row) for row in mul(T,Y))
    assert trace(Q) == 4*h and trace(Y) == d*h*(r-2)
    print(k, trace(Q)//h, trace(Y)//(d*h))
```
