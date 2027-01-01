# Actual completions near a partial spread

A typical partial spread has a simple neighborhood among **all** sign
Hadamards. Up to signed permutations, the only sufficiently close
changes are switches on a collection of parallel affine lines. The
neighborhood has polynomially growing radius in units of minimum trade
size. It includes centers at which [two separate tests](packed.md)
accept exponentially many proposals for the row sums.

This gives a local answer to the [fixed-center certificate
question](../hs-structure/certificates.md). A list of $O(d\log d)$
addresses hits every nonempty change in this neighborhood. We also give
an adaptive algorithm with the same probe bound and near-linear setup
that recovers the input from this promise, even without the line signs
or axis signs. The **field coordinates** are public for the algorithm.
A separate counting argument handles **all distances** when the
competitor is another partial spread, even with arbitrary axis
permutations, signs and a subset of parallel switches. It uses a
projective construction to describe the competing direction signs.
Larger trades to general sign Hadamards and [unrestricted
HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) remain open.

## Statement

Write $q=2^b$, $d=q^2$, $G=\mathbb F_q^2$. A direction $U$ is a
one-dimensional $\mathbb F_q$-subspace, and a line $L$ is a coset of
a direction. Choose signs $a_U$ uniformly subject to $\sum_U a_U=1$.
Use the [partial spread](../kh-sprint-2026-12-19/h1/spread.md)
$$
 f(0)=1,\qquad f(z)=a_U\quad(0\ne z\in U),\qquad F_{xy}=f(x+y).
$$
In characteristic two $f=\sum_U a_U1_U$. Its additive Fourier sums
are $q$ at zero and $q a_U$ on a nontrivial character trivial on $U$.
Indeed precisely one direction is in the kernel of such a character,
as seen by summing its character sums over all directions. Thus
$F=F^\top$ and $F^2=dI$. On a line of direction $U$ we have
$$
                    F1_L=q a_U1_L+(1-a_U)\mathbf1 .                 \tag{1}
$$
For directions other than $U$, each corresponding translate through
an output point meets $L$ once.

With probability $1-o(1)$ in the line signs, the following hold
simultaneously for all $1\le K\le d^{1/400}$ at sufficiently large $d$.

* **Structure.** Every raw sign Hadamard $B$ within $Kd$ changed
  entries of $F$ has the form
  $$
      B_{xy}=\epsilon_x\eta_y B^*_{\pi(x),\theta(y)},\qquad
      B^*=F-2\sum_{L\in\mathcal L}1_L1_L^\top .                     \tag{2}
  $$
  The signed permutations on the two axes each act nontrivially on
  at most $3K$ labels. The at most $7K$ lines of $\mathcal L$ are
  distinct and parallel, with common direction of sign $+1$ when
  nonempty. Conversely these switches always give sign Hadamards.
  No structural hypothesis on the competitor is used.
* **Already switched centers.** Allow the center $A$ itself to be
  $F$ with any subset of the $q$ parallel switches in one positive
  direction. After signed assignments of the same size, the difference
  from $A$ is determined by at most $8K$ lines. Up to overall sign
  the aligned table is again a balanced partial spread with parallel
  switches. We give the precise rule below.
* **Local count and hitting.** The log count is $O(K\log d)$.
  A single $O(d\log d)$ list distinguishes the center from every
  competitor throughout the indicated radius. This also works after
  arbitrary common signed permutations of the center and competitors
  by transporting addresses. In particular it forces the row sums
  under this distance promise.
* **Competitors at all distances.** At the same $A$, another
  $O(d\log d)$ list hits all different members of the family (2)
  allowing **any** balanced direction signs, any signed permutations
  and any subset of the $q$ positive parallel lines in one direction.
  Here computation between probes is unrestricted. For identification
  with the field coordinates hidden by arbitrary permutations and
  with typicality promised for the underlying spread, the optimal
  adaptive probe bound in this model is $\Theta(d\log d)$.
* **Recovery and selection.** In public field coordinates allow the
  reference to be $\operatorname{diag}(\tau)A\operatorname{diag}(\sigma)$
  with both sign words arbitrary and unknown, and allow $f$ unknown
  subject to the typical properties below. The initial switches are
  unknown too. Given scalar access to the nearby sign Hadamard,
  deterministic recovery of a fast linear
  circuit costs $O(d\log d)$ probes and $\widetilde O(d)$ work. For
  a bank of $m$ real inputs the shared [HS
  mask](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md),
  transformed bank and peak check then cost $\widetilde O(md)$
  exact-real operations, including this setup.

The exponent is a convenient choice for the estimates. The proof first
confines the changes after relabelling to few rows and columns. It then
identifies the sparse vectors whose transforms are sparse, using the
random signs on directions. The recovery algorithm needs neither a
search over completions nor a test of typicality.

Public field coordinates mean that **both** physical axes of the
reference are indexed by the same known copy of $G$, with the same
origin and field operations. A given indexing and its inverse cost
$O(d)$ words per axis to read or build. The nearby input can move
labels as in (2). The charged algorithm has no step that recovers
an arbitrary hidden indexing of the reference. The last section on
hidden coordinates permits unbounded computation between scalar reads.

## Two properties for locating the changes

Use
$$
             \delta=C(\ln d)^2/q,\qquad M=d^{1/128},\qquad q=M^{64}
$$
with $C$ a sufficiently large absolute constant. All estimates will be
uniform over the indicated radii.

First, for any four distinct columns, the absolute sum of their
entrywise product is at most $\delta d$, and likewise for rows.
This is the [four-column estimate](../kh-sprint-2026-12-19/h1/spread.md#a-sign-table-with-small-four-column-sums).
Its failure probability before conditioning on balance is at most
$d^{-4}$, whereas balance has probability at least $1/(q+2)$.
In particular, for every real vector $z$,
$$
 \left|d^{-1}\sum_i (Fz)_i^4-3\|z\|_2^4+2\sum_j z_j^4\right|
             \le \delta\|z\|_1^4 .                                  \tag{3}
$$
Only terms with four distinct labels contribute to the error, by
orthogonality.

Second, modulo $m_0=2^{\lfloor(\log_2d)/16\rfloor}$ the matrix $F$ is
a sum of at most $r_0=d^{0.9}$ integer outer products. This follows
from the [residue argument](../hs-structure/geometry.md#choosing-a-spread-with-two-rank-properties)
and holds for every balanced choice. For clarity, a direction indicator
at $x+y$ is a product of $b$ complements of binary linear forms.
Over the integers a parity has multilinear coefficients divisible by
$2^{j-1}$ at degree $j\ge1$, by expanding a product of one minus twice
each bit. Thus modulo $m_0$ only total degrees at most
$b+\log_2 m_0$ are needed. Every monomial has degree at most half that
on one side. Grouping by its monomial on that side gives at most
$2\sum_{i\le (9/32)\log_2 d}\binom{\log_2d}i$ outer products, which
suffices since the binary entropy at $9/32$ is less than $0.9$.

These same two estimates hold for the switched center
$A=F-2\sum_{L\in\mathcal S}1_L1_L^\top$. Here $\mathcal S$ is any
subset of a parallel class of positive direction $U_0'$, possibly
empty. Indeed each column changes in at most $q$ places so the
four-column sum changes by at most $8q$, absorbed by increasing $C$.
The extra $q$ outer products fit under the same $d^{0.9}$ bound for
large $d$. Equation (1) shows that a switch on $L$ left multiplies
$F$ by $I-2\,1_L1_L^\top/q$. These reflections commute on disjoint
lines, proving the converse in (2).

## Aligning the axes and separating small and large changes

Work with the symmetric center $A$, which includes $A=F$.
For a raw sign Hadamard $B$ put $D=(A-B)/2$. We will use
$$
          DA^\top=-BD^\top,\qquad A^\top D=-D^\top B,\qquad
          2DD^\top=AD^\top+DA^\top .                                \tag{4}
$$
They follow by expansion. Each nonzero entry of $D$ is the sign of
$A$ there. Initially $\|D\|_F^2\le Kd$. For every row $B_i$, its
coefficient vector in the $A$ basis has Euclidean norm one and
absolute sum at most $1+2K$, by the first identity in (4). The
fourth moment of the row is one, so (3) gives a coefficient of squared
magnitude at least $1-\delta(1+2K)^4/2$. Thus the row agrees with a
signed row of $A$ except in $O(\delta K^4 d)=o(d)$ entries.
Orthogonality makes these row labels distinct. Any nontrivial signed
assignment costs at least $d/2-o(d)$ changes on that row of the original
table, so there are at most $3K$ such assignments. Repeat on columns.

Undo both assignments to get $B^*$ as in the first equation of (2).
Correcting the other axis can affect at most $3K$ entries of each
aligned row or column. Henceforth set $B=B^*$ in (4), and use
$D=(A-B^*)/2$. Put $k=7K$. The total number of changes is at most
$kd$ by the triangle inequality, and every row or column has load
(number of changes) at most $U_0=O(\delta k^4 d)$.

For a row $z^\top$ of $D$ of load $w>0$, (4) gives
$d^{-1}\|Az\|_1\le k$. Its normalized second moment is $w$.
Interpolating the first and fourth moments by Hölder and using (3)
gives
$$
                    w^3\le k^2(3w^2+\delta w^4).
$$
Consequently every load on either axis is at most $s=6k^2$ or at
least $(2\delta k^2)^{-1}$. Denote the rows and columns above $s$
by $I,J$. Then
$$
           |I|,|J|\le h=2\delta k^3d\le M q .                       \tag{5}
$$

## No small positive loads survive

Two different arguments handle the small loads. One uses divisibility
of a Gram determinant. The other uses all fourth moments of a matrix of
coefficients at once.

**The block $I^c\times J^c$.** Take $t$ independent rows of
$D_{I^c,:}$ and let $G_0$ be their Gram matrix. By (4), $2G_0$
equals an integer matrix of rank at most $2r_0$ plus an integer
multiple of $m_0$ entrywise, using the outer products above.
Expanding by columns, its determinant is divisible by
$m_0^{\max(0,t-2\lfloor r_0\rfloor)}$. On the other hand
$$
                      0<\det(2G_0)\le(2s)^t
$$
by independence and the Gram determinant bound. Since $2s<\sqrt{m_0}$
for large orders, $t\le4r_0$. Basis rows therefore touch at most
$4r_0s$ columns, and every other row of $D_{I^c,:}$ vanishes outside
those columns. In $J^c$ each such column has load at most $s$, giving
at most $4r_0s^2=o(d)$ changes in the block.

**The block $I^c\times J$.** Write $A_J=A_{:,J}$ and form
$$
          R=A_J^\top D_{:,J}/d,\qquad \beta=d^{-1/8}.
$$
Project on the right of $R$ onto its right singular directions with
singular values at most $\beta$, using projection $P$. Put $N=RP$.
Since $\|R\|_F^2\le k$, we discard at most $k/\beta^2$ directions.
Each column $n_j$ of $N$ has squared norm at most $U_0/d$ because
the same truncation acts by a projection on the left of $R$.

We claim
$$
 \frac1d\|D_{I^c,J}-A_{I^c,J}N\|_F^2
       \le \frac{2s U_0 k}{d\beta^2}+\frac{2h s^2}{d}=o(1).           \tag{6}
$$
For the discarded term, $\|D_{I^c,J}\|_{\rm op}^2\le s U_0$ by
the row and column absolute sums. For the retained term, project
$D_{:,J}$ onto the columns of $A_J$. The squared error divided by
$d$ is $\|A_{:,J^c}^\top D_{:,J}/d\|_F^2\le hs^2/d$, since each
entry inside this norm is bounded by $s/d$ by (4). Restriction to
$I^c$ and right multiplication by $P$ can only decrease this error.
This proves (6) by the squared triangle inequality.

In the fourth moment expansion on the columns $J$, the tensor of
four-distinct-index errors has Frobenius norm at most $\delta h^2$.
Instead of bounding the error for each $n_j$ separately, take its inner
product with $\sum_j n_j^{\otimes 4}$. We have
$$
 \left\|\sum_j n_j^{\otimes4}\right\|_F^2
  =\sum_{j,l}\langle n_j,n_l\rangle^4
  \le (U_0/d)^2\|N^\top N\|_F^2\le (U_0/d)^2\beta^2 k .
$$
Thus
$$
        d^{-1}\sum_{i,j}(A_JN)_{ij}^4
           \le 3k U_0/d+\delta h^2(U_0/d)\beta\sqrt k=o(1).           \tag{7}
$$
Indeed the last term is $O((\ln d)^8 k^{21/2}d^{-1/8})$, and the
two bounds in (6) are $O((\ln d)^2 k^7 d^{-1/4})$ and
$O((\ln d)^2 k^7 d^{-1/2})$. At any changed entry of this block the
approximation or the error has magnitude at least $1/2$. Equations
(6) and (7) give $o(d)$ changes.

So only $o(d)$ rows outside $I$ can be active. Since $|I|=o(d)$,
altogether $o(d)$ rows are active. But any nonzero row of $D$ of load
$w\le s$ has transform supported on at least $d/4$ positions. Indeed
its second moment is $w$ and its fourth at most $4w^2$ by (3), since
$\delta s^2=o(1)$. This contradicts (4), which confines that transform
to active rows. Transposing gives the column assertion too. We have proved
$$
                \operatorname{supp}D\subseteq I\times J.             \tag{8}
$$
In particular, each column of $D$ and its transform by $A$ have support
sizes at most $M q$ by (4), (5) and symmetry of $A$.

## Integer vectors with two small supports

We now prove an additional typical property of the partial spread.
For **every** nonzero $v\in\{0,1,-1\}^d$ with both $v$ and $Av$
supported on at most $M q$ positions, $v$ is an integer combination
of $O(M)$ distinct affine line indicators.

### Sampling pairs with a unique direction

Put $t=\lceil M^{11}\rceil$. Take any two ordered samples
$x_1,\ldots,x_t$ and $y_1,\ldots,y_t$ in $G$, repetitions allowed.
Keep a pair $(i,j)$ if $x_i+y_j\ne0$ and **no other** sample pair
has sum in its direction $U$. In particular a zero sum at another
pair prevents retention, since $0\in U$. We may impose uniformly for
all samples and all real weights $|u_i|,|v_j|\le1$ that
$$
          \left|\sum_{\rm kept}u_i v_j f(x_i+y_j)\right|
                       \le t^2 M^{-5}.                               \tag{9}
$$
Indeed for fixed samples the retained pairs use distinct independent
signs before conditioning on balance. For sign weights Hoeffding
bounds the exceptional probability by $2\exp(-t^2M^{-10}/2)$.
There are at most $(2d)^{2t}$ choices of samples and sign weights,
and $t M^{-10}\gg\ln d$. The failure probability is $o(1/(q+2))$.
Convexity in each coordinate extends the bound to the stated weights.
Replacing $f(x_i+y_j)$ by $A_{x_i,y_j}$ adds at most two to the
bound because at most one retained pair has the switch direction.

### Extracting lines from the discarded pairs

Write $T=\operatorname{supp}v$, $S=\operatorname{supp}(Av)$,
$n=|T|$, $p=|S|$ and $u=Av/n$. Since $\|Av\|_\infty\le n$ and
$\|Av\|_2^2=dn$, we have $pn\ge d$. Thus $q/M\le p,n\le Mq$.
The weights $u,v$ have magnitude at most one and satisfy
$$
                  \|u\|_2\|v\|_2=q,\qquad u^\top Av=d.               \tag{10}
$$
Draw the two samples independently, each with replacement, uniformly
from $S$ and $T$ respectively, and use the weights at those points.
Conditional on a specified sample pair taking distinct values
$x\in S,y\in T$, its discard probability $c_L$ depends only on the
line $L$ through $x,y$. Indeed another pair sharing its first index
causes a discard if its second point lies on $L$. For a shared second
index the test is the same on the first point. The remaining pairs
are tested just by the direction $U$ of $L$. In particular
$$
 c_L\le t\,|S\cap L|/p+t\,|T\cap L|/n+t^2 p_U,\qquad
 p_U=\Pr_{x\in S,y\in T}(x+y\in U),
$$
where the two points in $p_U$ are independent and uniform. Also
$\sum_U p_U=1+q |S\cap T|/(pn)\le1+M$ since a zero sum belongs to
all directions. Set
$$
             b_L=\sum_{x\in S\cap L,\ y\in T\cap L,\ x\ne y}u_xv_y .
$$
Taking the expectation of (9) for $A$ and multiplying by $pn/t^2$, the
contribution with weights $1-c_L$ has magnitude at most
$(M^{-5}+2/t^2)pn=O(M^{-3}d)$. The diagonal contributes at most $M q$.
Write $a_L$ for the off-diagonal sign of $A$ on $L\times L$. It is
the sign of its direction, reversed exactly when $L\in\mathcal S$.
We obtain
$$
                      \sum_L c_L a_L b_L=d+O(M^{-3}d).               \tag{11}
$$

Take $\lambda=M^{-27}$. Retain in $\mathcal R$ those lines with
at least $\lambda q$ points of $S$ **or** at least $\lambda q$ points
of $T$. The other lines contribute $O(M^{-3}d)$ in total absolute
value in (11). To see this, the first two terms of the discard bound
give at most $2t M\lambda pn$, since every pair of distinct points
belongs to one line. For the third term, at each fixed direction the
other lines form a disjoint collection, so
$$
    \sum_{L\notin\mathcal R,\ L\parallel U}|b_L|
      \le \lambda q\sum_{L\parallel U}\|u_L\|_2\|v_L\|_2
      \le \lambda d ,
$$
using subscripts for restrictions. This costs at most
$t^2(1+M)\lambda d=O(M^{-4}d)$ in all.

We will also need $r=|\mathcal R|=O(M^{28})$. For the $r_S$ lines
with at least $\lambda q$ points of $S$, let $I_0$ count their
incidences with $S$. Cauchy–Schwarz on point multiplicities and
the fact that distinct lines meet at most once give
$$
 I_0^2\le Mq(I_0+r_S^2),\qquad I_0\ge r_S\lambda q .
$$
Since $M/(\lambda^2 q)=o(1)$ this gives $I_0\le2Mq$ and
$r_S\le 2M/\lambda$. Repeat for $T$ to get the claim.
We may put the diagonal back into each $b_L$ for these lines at total
cost at most $rq$. Normalize $u,v$ to unit vectors $\bar u,\bar v$
and put $e_L=1_L/\sqrt q$. Equation (11) becomes
$$
    \sum_{L\in\mathcal R} c_L a_L
        \langle\bar u,e_L\rangle\langle\bar v,e_L\rangle
              \ge 1-O(M^{-3}).
$$
The Gram matrix of the $e_L$ differs from the identity in operator
norm by at most $r/q$, as distinct lines meet at most once.
By Cauchy–Schwarz and $0\le c_L\le1$, the left side is bounded
above by $(1+r/q)\|\operatorname{proj}_{\operatorname{span}\{e_L\}}
\bar v\|_2$. Thus the projection $v_0=\sum_{L\in\mathcal R}\alpha_L1_L$
of $v$ has
$$
                    \|v-v_0\|_2^2=O(M^{-3}n)=O(M^{-2}q).            \tag{12}
$$

### Rounding without leaving any errors

Round each $\alpha_L$ to a nearest integer $z_L$. Each line has at
least $q-r$ points belonging to no other retained line. There $v$ is
integer and $v_0$ is exactly $\alpha_L$, hence
$(q-r)\sum_L(z_L-\alpha_L)^2\le\|v-v_0\|_2^2$. The Gram bound and
(12) show that
$$
            w=v-\sum_L z_L1_L,\qquad \|w\|_2^2=O(M^{-2}q).
$$
The lower Gram bound gives $(q-r)\sum_L z_L^2\le\|v-w\|_2^2=O(Mq)$,
so only $O(M)$ lines remain. The integer vector $w$ has support size
$l=O(M^{-2}q)$. Write $V$ for the union of $\mathcal S$ and $Z$ for
the union of $S$ and the remaining $O(M)$ lines, so $|Z|=O(Mq)$.
For every line $L$,
$$
 A1_L=
 \begin{cases}
   q a_L1_L & L\parallel U_0',\\
   q a_L1_L+(1-a_L)\mathbf1-2\,1_V & L\not\parallel U_0'.
 \end{cases}
$$
This follows from (1) by intersections with the switches.
Consequently $Aw$ is constant off $Z$ separately on each part
$C\in\{V,V^c\}$. Enlarge $Z$ to include any part more than half
covered by the original $Z$, keeping $|Z|=O(Mq)$.

For $y=Aw/q$ the bound
$\|y_Z\|_2\le\sqrt{l|Z|/d}\,\|w\|_2=o(\|w\|_2)$ holds for nonzero
$w$ by flatness. Each nonempty part has size at least $q$ and
its indicator is an eigenvector of $A/q$ of eigenvalue $1$ or $-1$,
by summing the parallel line identities. For a part with $C\setminus Z$
nonempty, constancy there gives
$$
       \frac{\|y_{C\setminus Z}\|_2}{\sqrt2}
            \le |\langle y,1_C/\sqrt{|C|}\rangle|+\|y_Z\|_2
            \le \sqrt{l/q}\,\|w\|_2+\|y_Z\|_2 .
$$
This contradicts $\|y\|_2=\|w\|_2$ unless $w=0$, as required.

## Why the signs force parallel switches

Apply the two-support conclusion to each nonzero column $D_{:,j}$
from (8). Every line occurring with nonzero coefficient has $q-O(M)$
points private to it in this column's representation. At these points
the coefficient is a sign and equals $A_{ij}$. If the line missed
$j$, the directions of $i+j$ as $i$ runs along the line would be
distinct. At most $q/2+1$ of them could have any one original sign
and at most one could change by a switch. This is impossible.
Thus every such line passes through $j$, and off $j$ its coefficient
must be $a_L$. The same holds for rows.

If column $j$ uses line $L$, every row $i\in L$ other than $j$
uses that line, determined by $i,j$. Hence every column on $L$
uses it as well by taking a third point. The diagonal coefficients
are already determined by these same lines. Thus
$$
                    D=\sum_{L\in\mathcal T} a_L1_L1_L^\top .
$$
Each selected line uses $q(q-1)$ distinct off-diagonal changes, so
$|\mathcal T|\le7Kd/(q(q-1))\le8K$.

**Which sets of lines can occur?** If $|\mathcal S|>q/2$, negate
both aligned tables. The new center is again a balanced partial
spread with initial switches. Keep sign $+1$ in direction $U_0'$,
reverse every other direction sign and take the complementary subset
of parallel switches. The new signs still sum to one. The same
selected lines describe $-D$ using the new off-diagonal signs.
Hence assume $|V|\le d/2$.

At a point outside $J$, $V$ and the lines used in column $j$, the
transformed column vanishes by (4). The formula for $A1_L$ makes
its value there $-2$ times the number of selected negative lines
through $j$ **not** parallel to $U_0'$. None can occur. All selected
lines of other directions are therefore positive.

At any $j\notin V$ at most one selected line can occur, since
$D_{jj}$ must be zero or one. At $j\in V$ there is at most one
selected negative line, the initial switch through $j$. Since
$D_{jj}$ is zero or minus one, at most one positive line can occur
there and its presence forces that initial switch to be selected.
Thus all selected lines of directions other than $U_0'$ are pairwise
disjoint and hence parallel. If any occur, they meet every line
parallel to $U_0'$, forcing exactly the initial switches to be selected
in that class. This undoes the initial switches and applies the new
parallel ones. Otherwise all selections simply toggle switches in
the initial class. At $A=F$ this proves (2), including $|\mathcal L|
\le7K$ since each disjoint switched rectangle has area $d$.

There are at most $d^{O(K)}$ choices for the supported signed
permutations and the lines, proving the local count. For example this
already gives an existential list of $O(d\log d)$ addresses by
uniform sampling. At distances in $[ud,2ud)$ the log count is
$O(u\log d)$ and each draw hits with probability at least $u/d$.
Sum the miss bounds over dyadic $u\ge1$, truncating the last shell
at the proved radius. Distances below $d$ are impossible by (4),
since $D=-B D^\top A/d$ bounds each nonzero entry by
$|\operatorname{supp}D|/d$. We next give a list and decoder with
charged setup.

## Recovering the circuit from entries

Stripping arbitrary axis signs preserves the distance hypothesis.
Absorb them and any overall reversal into $\epsilon,\eta$ in (2).
Thus the unknown input has the form (2) with unrestricted axis signs,
at most $3K$ moved labels on each axis, and possibly many parallel
switches. Write $G_0$ for the underlying unswitched table of this
representation. Its direction signs $b_U$ are either the original
$a_U$ or the rebased signs from negating the center. The decoder
knows only the public field coordinates.

### One panel that separates all labels

Use the parabola $P=\{(z,z^2):z\in\mathbb F_q\}$. Every line meets
it in at most two points by the quadratic root bound. Partition $P$
in a fixed public order into blocks of $a=\lceil 2^{15}\ln d\rceil$
points, discarding a final short block for this partition only.
We can require simultaneously that on every full block and for every
pair of distinct labels $x,y$, the signatures of rows $F_x,F_y$ have
distance at least $a/4$ even up to sign.

Indeed the sum of the $a$ entrywise products on this block has mean
of magnitude at most two before conditioning on balance. Outside the
line through $x,y$, the two factors use independent signs. At most
$2a$ independent signs enter, each affecting at most four products
since lines through $x$ or $y$ meet the parabola in at most two
points. Thus the bounded-differences tail for absolute sum above $a/2$
is at most $2\exp(-2(a/2-2)^2/(128a))$. Summing over fewer than
$d^2q$ tests still gives $o(1/(q+2))$. This justifies imposing this
property together with the fourth moment and (9). On the entire
panel $P$ distinct labels then have signed distance at least $q/5$
for large $d$.

### Estimating the unknown direction signs

For a direction $U$ take distinct nonzero $u,v\in U$. At a point $x$
take the product of the four entries on rows $x,x+u$ and columns
$x,x+v$. In $G_0$ this gives $b_U$ since the three nonzero arguments
$u,v,u+v$ are in $U$. Axis signs cancel.

Write $U_*$ for the switch direction in the recovered form, choosing
any positive direction if there are no switches. For each $U$ read
these products $p_U(x)$ over $x\in P$. The moved row and column
labels corrupt at most $12K$ tests per direction. Otherwise, with
$h_x$ the diagonal entry of the switched table before decoration,
$$
               p_U(x)=b_U h_x\quad(U\ne U_*),\qquad p_{U_*}(x)=1 .
$$
Indeed the off-diagonal entries in the rectangle are unaffected for
other directions. In the switch direction all four flip or none do.

Take three distinct reference directions $R$. For each, estimate a
sign at every $U$ by the majority of $p_R(x)p_U(x)$ on $P$, breaking
ties deterministically. For $R\ne U_*$ this is exactly $b_R b_U$
at every $U\ne U_*$ since $24K<q/2$. Hence two of the three lists
agree up to sign with at most one error. Choose either member of any
such pair. Since one member has $R\ne U_*$, the chosen list agrees
with the $b_U$ up to global sign with at most two errors. Use it
as the directions of a template $\widehat F$, setting its diagonal
to one. This costs $O(d)$ reads and work up to logarithms.

### Recovering the positions, signs and switches

Up to one global sign, each row of the undecorated switched table
differs from its row of $\widehat F$ on $P$ at most seven times.
Each of two wrong directions and the switch direction can affect at
most two positions, plus one possible diagonal mismatch. The same
applies to columns. Moreover $\widehat F$ differs on the panel from
the typical $F$ up to overall sign in at most seven positions per
row or column, since rebasing changes just one direction relative
to global negation. Thus the template signatures on the full panel
have signed distance at least $q/5-14$ and on each full block at
least $a/4-14$.

Read $P\times P$ in full. Absorb the overall template sign into the
row signs. On this panel form $C_{ij}=B_{ij}\widehat F_{ij}$. Each
unmoved row of $C$ is within $3K+7$ entries of the restriction of
$\epsilon_i\eta$ to the panel, allowing for the moved columns.
On a moved row, the additional factor
$\widehat F_{\pi(i),j}\widehat F_{ij}$ gives distance at least
$q/5-14-(3K+7)$ from
both signs of $\eta$ on the panel. The analogous statements hold
on columns.

Identify unmoved rows as those having more than half the panel rows
within distance $q/10$ up to sign. The estimates prove this test
since $K=o(q)$, and the same test identifies the unmoved columns.
To avoid a cubic panel cost, scan the panel rows while
maintaining one candidate row and a count. With zero count, install
the next row with count one. Otherwise increase the count if the
next row is within $q/10$ up to sign, decreasing it by one if not.
At the end the candidate is unmoved. To see this, each decrease
cancels the current row with a previously retained row from the
candidate's group. No decrease can cancel two unmoved rows, and
increases group together only rows of the same moved or unmoved
status as the candidate. The strict majority of unmoved rows
therefore survives. One more pass comparing to this candidate
identifies the full unmoved set. Repeat on columns. This costs
$O(q^2)$ operations.

On unmoved panel rows recover relative row signs by majority
comparison to one such row over unmoved panel columns. At most fourteen
positions in each comparison can be spoiled by template errors, so this is
exact. Choose either orientation for the reference. Majority over the
unmoved rows with these signs removed now recovers the column signs
on unmoved panel columns, up to the same common reversal.

Choose a full block $V\subset P$ of unmoved positions on **both**
axes, possible since $q/a\gg K$. Read all columns in $V$ and all
rows in $V$. After removing the known signs on these columns, each
physical row has a signed $\widehat F$ signature on $V$ with at most seven
errors. Stored signatures of the $2d$ signed labels have distances
at least $a/4-14>14$, so this recovers every row label and its sign.
Decode columns likewise using the known row signs on $V$. Both
decoders retain the same possible common reversal, which cancels
in (2). Use a binary trie and try all words within distance seven of
each observed signature. This takes $O(da^8)$ work.

Undo both permutations and signs in addressing future probes. This
leaves the switched table up to one overall sign. Read the diagonal
and, for one nonzero $u$ in each direction, the entry at $x,x+u$
for one fixed $x$. If the diagonal is constant, the resulting table
is a convolution, with these reads giving the entire kernel. Otherwise
take two points with opposite diagonal entries and compare the entries
at these same displacements from both points. Only the switch direction
differs. On this direction the whole line rectangle is constant with
the common diagonal value there. Use a convolution with kernel one at
zero and on the switch direction, and with the read values elsewhere.
Correct each switch-direction rectangle of diagonal value minus one
by subtracting twice its all-ones block. This recovers the table
exactly, including any overall sign.

All these reads together cost $O(d\log d)$ scalar probes. Public
coordinates can use a supplied binary basis and irreducible polynomial
of degree $b$, with field operations in $\mathrm{polylog}(d)$ bit
work. Generating a field if needed is also within budget by trying
monic degree-$b$ polynomials and testing divisors up to degree $b/2$.
The order of the panel, directions and test vectors can all be fixed
by integer order on the labels.

For a certificate at the given center, take the addresses requested
on the center path. A competitor agreeing on all of them must
reproduce the entire adaptive path and decoded table. This gives the
announced fixed list. On this path the field tests and panel are
fixed in advance and the first full panel block is unmoved. The
last probes use the ordinary diagonal and the directed displacements
above. Hidden permutations of the center can be handled for hitting
by transporting addresses when the center's presentation is known.

### From the recovered table to HS

Convolution by the recovered kernel on the additive group of $G$ uses Walsh transforms
of length $d$ and pointwise multiplication, with the inverse scaled
by $1/d$. Compute the kernel transform in setup. Each switched line
subtracts twice a line sum at its own positions, costing $O(d)$
altogether by disjointness. Both signed permutations cost linear
work. This gives a circuit of size $O(d\log d)$ in
$\widetilde O(d)$ total preparation work, including probes.
The [linear circuit selector](../kh-sprint-2026-12-19/h1/circuit.md#statement)
([review](../../records/5169b3a3-7b64-49a0-a9c8-331b40646996.md))
now gives the claimed deterministic shared signs with the sharp
$\sqrt{2\ln(4md)/d}$ factor, and direct application verifies the
peak on the whole bank. This last step uses the repository's
exact-real operation model with large registers. No near-linear bit
bound for the selector is implied.

## Hidden coordinates and all distances within the spread family

Let $\mathcal C$ be the family (2) with **any** balanced direction
signs, arbitrary signed permutations and an arbitrary subset of the
parallel switches in one positive direction. No typicality is required
of the competitors in this section. Use the typical $F$ above. For
the center $A$ allow $F$ itself or $F$ with any of the same permitted
switches. Common signed permutations merely transport the problem.
We prove
$$
  \ln|\{B\in\mathcal C:\operatorname{dist}_{\rm Ham}(A,B)\le rd\}|
               = O(\log^2 d+r\log d)\qquad(1\le r\le d).             \tag{13}
$$
The unrestricted local count already proved at every $A$ removes the
$\log^2 d$ term for $r<\log d$, and otherwise $r\log d$ absorbs it.
This proves the claimed $O(d\log d)$ hitting bound by the same shell
sampling as above.

The main point in (13) is to describe the competitor's direction signs
in only $O(\log^2 d)$ bits when $r\le q$. We will infer them on most
directions from the center, without having to send either permutation.

### A rectangle with few errors

Suppose $X,Y$ have size $q$ each and $F$ on $X\times Y$ agrees with
a product of two sign words except at $e\le 10^{-3}q^2$ positions.
Then there is an affine line $R$ with
$$
                 |X\setminus R|+|Y\setminus R|=O(e/q).
$$
Each sign word is constant apart from $O(1+e/q)$ exceptions.

To see this, take $u,v$ to be these sign words on $S=X,T=Y$ extended
by zero. Now $u^\top Fv=d-2e$ and $\|u\|_2\|v\|_2=q$. The sampling
argument from (9) through (11) used only bounded weights and the
support sizes, with the inner product supplying the main term. Thus
with $x_L=|X\cap L|/q$ and $y_L=|Y\cap L|/q$,
$$
              \sum_{L\in\mathcal R} x_L y_L
                 \ge 1-2e/d-O(M^{-3}) .
$$
Each of $\sum x_L,\sum y_L$ on these lines is at most
$1+\binom{|\mathcal R|}2/q=1+o(1)$ by pair intersections and
$|\mathcal R|=O(M^{28})$. Hence a line $R$ maximizing $x_L$ has
$x_R>0.99$ and $y_R>0.98$ for large orders.

On $(X\cap R)\times(Y\cap R)$ the table is constant except possibly
on the diagonal. The product of signs therefore disagrees with that
constant in at most $e+q$ positions. For either word its minority count
on this line times the length of the other restriction is at most
$e+q$. For $x\in X\setminus R$ the signs $F_{x,y}$ along the whole
line $R$ have at most $q/2+1$ of either sign, by distinct directions.
Thus on $Y\cap R$ they incur at least $q/3$ errors against either
orientation of the second word for large orders. The same argument
applies to $Y\setminus R$, proving both estimates.

### Most incidences are preserved

Take $r\le q$, so the competitor $B$ differs from $F$ in at most
$2qd$ entries, including the possible switches of the center. Write
$a'_U$ for its underlying direction signs, and $P,Q$ for its maps
from field labels to physical rows and columns. Thus
$B_{P(u),Q(v)}$ is the switched entry at $u,v$ times $\alpha_u\gamma_v$
for two sign words. On any affine $L$, the switched entry at distinct
$u,v\in L$ is a constant $s_L$. This is $a'_U$ for its direction $U$,
reversed if the particular line was switched. Switches of a different
direction never affect two distinct points on $L$ together.

Let $e_L$ count disagreements between $F_{P(u),Q(v)}$ and
$s_L\alpha_u\gamma_v$ on $L\times L$. Every ordered pair of distinct
points belongs to just one such rectangle. Charging all diagonals,
$$
                     \sum_L e_L\le 2qd+(d+q)q=O(q^3).
$$
Only $O(q)$ lines fail $e_L\le10^{-3}q^2$. Assign to each passing
line its physical line $R(L)$ from the rectangle argument. Distinct
passing lines get distinct physical lines, since $P$ is injective
and more than $0.98q$ points of each have their images on the
assigned line. A uniform incident point and line thus have probability
$O(1/q)$ of a failing line or an image by $Q$ outside $R(L)$.
Indeed at most $O(q^2)$ of the $q(d+q)$ incidences are lost, by
summing the rectangle bounds and charging all incidences of failed
lines. The same applies to $P$.

Each of $\alpha,\gamma$ agrees with a global sign off $O(q)$ points.
On each passing line the minority count is $O(1+e_L/q)$ by the
rectangle argument. Hence a uniform pair of distinct points, sampled
by first taking their uniform line, has differing signs with probability
$O(1/q)$, giving the assertion. Denote the global signs by
$\alpha_*,\gamma_*$.

### Describing the direction signs with a projective frame

Extend the affine plane by its line at infinity. In homogeneous
coordinates let
$$
 Z=[0:0:1],\quad O=[0:1:1],\quad E=[1:0:0],\quad H=[0:1:0],
 \qquad T_x=[x:0:1]\quad(x\in\mathbb F_q).
$$
From $Z,O,E,H$ and the $T_x$ for a binary basis of $\mathbb F_q$,
each $T_z$ can be constructed by $O(\log q)$ intersections of pairs
of lines through previously available points. Specifically, to add
$x,y$ use the four intersections
$$
 \begin{aligned}
   W&=(T_x H)\cap(OE)=[x:1:1],\\
   D&=(ZW)\cap(EH)=[x:1:0],\\
   W'&=(T_yD)\cap(OE)=[x+y:1:1],\\
   T_{x+y}&=(W'H)\cap(ZE).
 \end{aligned}
$$
Each defining pair of points and each pair of lines are distinct.

Choose a uniform invertible three-by-three matrix over $\mathbb F_q$
and let $\phi$ be its action on projective points. Send the matrix,
the $Q$-images of the transformed seeds, the $P$-image of $\phi(O)$
and the two global signs. Allow a dummy value for points at infinity.
This costs $O(\log^2 d)$ bits. For each $z$ simulate its construction
on the sent $Q$-images, taking the same line intersections in the
physical plane. Use any fixed default when a step is undefined.

For a fixed $z$ the result is $Q(\phi(T_z))$ except with probability
$O((\log q)/q)$, including the possibility of points at infinity.
Indeed each named point is uniform, and each required incidence
becomes uniform among projective incidences. These facts follow by
extending bases of the nested vector spaces for a point and line.
A point at infinity costs probability $O(1/q)$. Conditional on an
affine point, its incidence is uniform among affine incidences.
Thus with the stated probability of failure, all the required points
are affine and all their incidences respect the assigned physical
lines. In that case each step reconstructs the true image of its
intersection by induction, since the two assigned lines are distinct.

Use the direction of the line through $\phi(O)$ and $\phi(T_z)$
whenever both are affine. Predict its sign by
$$
             \alpha_* \gamma_* F_{P(\phi(O)),\,\widehat Q(\phi(T_z))},
$$
where the second label uses the reconstruction. The transformed pair
is uniform among ordered distinct projective points, again by basis
extension. Conditional on both being affine it is a uniform ordered
distinct affine pair. Apart from reconstruction, the prediction can
fail if a sign differs from its majority, the corresponding physical
cell disagrees with $F$, or the pair has the switch direction. Their
total probability is $O(1/q)$ by the preceding bounds. There is no
independence requirement between the steps.

These $q$ projective lines through $\phi(O)$ are distinct since
$O$ was outside the transversal containing all $T_z$. When $\phi(O)$
is affine the usable directions are therefore distinct. Count a
failure for each unusable or incorrectly predicted pair. The expected
count is $O(\log q)$, so some matrix has this few failures, necessarily
with $\phi(O)$ affine. At most one further direction needs to be sent.
The corrections by direction index and sign cost $O(\log^2 d)$ bits.
This completes the description of the competitor's entire $a'$.

### Counting placements and using the count

For $r>q$ send all $q+1$ direction signs directly. With them known,
use a modification of the [single-orbit signature bound](../hs-transcripts/templates.md#a-sharper-count-inside-one-orbit).
Take $t=\lceil256\ln(2d)\rceil$ independent uniform physical rows of
$B$ with replacement. Some sample has all signed column signatures
separated by at least $t/4$ and at most $4tr$ sampled disagreements
against $A$, counting repetitions. This follows by orthogonality
and the independent lower tail for each pair, then Markov on the
disagreements whose expectation is at most $tr$.

Send the switch direction, the sampled indices, their signed source
labels and one bit per sample specifying whether its line was switched.
These data determine the dictionary of signed column signatures.
Send the signed labels and indices for the at most $32r$ columns
with at least $t/8$ sample errors. On every other column the nearest
signature to the sampled $A$ column gives its label. With all columns
known, compare rows against the unswitched table using these signed
columns. A switch affects at most $q$ entries per row, so any row
within $d/8$ of its row in $A$ is uniquely decoded by nearest signed
label for large $d$. Send indices and labels on the at most $8r$
remaining rows. Finally the candidate switches now occupy known
disjoint rectangles of area $d$. Predict each orientation by least
disagreement with $A$ there. Every incorrect prediction costs at least
$d/2$ changes, so at most $2r$ indices correct the list.

This proves (13). For identification restrict to members with a
typical underlying spread. At every center in this family the log
count at fractional radius $p=r/d$ is now $O(pd\log d)$, using
minimum distance for $r<1$. The [local-count
tree](../kh-sprint-2026-12-19/h1/local_tree.md) with $d^2$ positions
([review](../../records/f109c268-b325-4666-9a3f-39aa25cdb00d.md))
therefore gives $O(d\log d)$ deterministic adaptive probes. Even
permuting the rows of a single $F$ yields $d!$ distinct members,
requiring $\Omega(d\log d)$ bits for identification. This lower
bound concerns identification only. The tree allows extensive
computation. The public-coordinate algorithm above accounts for
computation separately.

## Controls and the remaining distance

At $q=4$ choose positive slopes $0,1,\infty$ and make the other two
negative. Switching the horizontal line through zero changes precisely
$16=d$ signs. Equation (1) proves orthogonality and the row sums on
the line go from $4$ to $-4$. Trying to flip both this rectangle and
the vertical one independently at the original center fails. Take a
row on each line away from the origin. Their original product sums to
zero on each line by (1), and equals one at the common point. Thus
its sum over the symmetric difference is $-2$, and the new inner
product would be $4$.

Balance alone is insufficient even for large orders. When $q$ is a
square take the subplane $T=\mathbb F_{\sqrt q}^2$ of size $q$.
Choose all $\sqrt q+1$ subfield directions positive and fill the
other signs to balance. Now $F$ is all positive on $T\times T$,
so $(F1_T)_T=q\mathbf1_T$. This already uses all the squared norm,
giving $F1_T=q1_T$ and a legal minimum switch. The set $T$ is not
an affine $\mathbb F_q$-line. For large orders the resulting table
is within $q$ changes per row and column, so the nearest signed
labels are unchanged. This tests the need for more than the field
construction itself in the classification.

The further [binary rank requirement](../hs-structure/geometry.md#choosing-a-spread-with-two-rank-properties)
for the [packed false outputs](packed.md) holds with probability
$1-o(1)$ under the same balanced law, by the flag tail bound there.
Hence the same centers can have both conclusions. In particular,
at these centers one may take the local list above and still be far
below the observation budget of the two relaxations. Every genuine
competitor surviving this list must be farther than $d^{1+1/400}$
entries from the center. The [sparse](packed.md#keeping-only-one-block)
and [packed](packed.md#what-a-genuine-realization-would-have-to-change)
proposals already have stronger distance requirements for their
particular outputs. The local list controls **every** different table
within its radius, independently of the output. Can the remaining
genuine changes be hit cheaply even when the two transformed supports
are too large for the line argument?

## A finite replay of the decoder

Run this block with Python 3.15.2 and its standard library. At order
$4096$ it uses both unknown axis signs, one transposition on each
panel axis and two parallel switched lines. The printed values are
`12 62 62 60 8192 1`. These give the minimum panel distance up
to sign, the unmoved panel sizes, the size of their intersection,
the number of signed labels checked and the one detected switch
direction. At this small order choose the orientation of the template
with more positive directions and check that the template matches
the true kernel exactly. Thus two errors suffice per signature.
Use the whole unmoved intersection for $V$ and verify its separation
by deleting four positions from the distance bound. This tests
the votes, panel and signature decoder on an instance of (2).
The asymptotic constants,
classification of unpromised changes and HS selector are outside
this finite check.

~~~sh
python3 -B - <<'PY'
from itertools import combinations
from random import Random
q = 64
d = q*q
def mul(x, y):
    z = 0
    while y:
        if y & 1:
            z ^= x
        x = (x << 1) ^ (67 if x & 32 else 0)
        y >>= 1
    return z

P = [q*i + mul(i, i) for i in range(q)]
U = [[q*i + mul(i, b) for i in range(q)] for b in range(q)] + [list(range(q))]
directions = {z:b for b,t in enumerate(U) for z in t[1:]}
assert len(directions) == d-1
rng = Random(35)
a = [1]*33 + [-1]*32
rng.shuffle(a)
f = [1] + [a[directions[i]] for i in range(1,d)]
words = [sum((f[i^j]<0)<<k for k,j in enumerate(P)) for i in range(d)]
gap = min(min(n,q-n) for x,y in combinations(words,2) for n in [(x^y).bit_count()])
L = set(U[a.index(1)])
v = next(i for i in range(d) if i not in L)
S = L | {x^v for x in L}
pi, th = list(range(d)), list(range(d))
pi[P[1]], pi[P[8]] = P[8], P[1]
th[P[0]], th[P[21]] = P[21], P[0]
r,c = ([rng.randrange(2) for _ in range(d)] for _ in range(2))
def B(i,j):
    x,y = pi[i],th[j]
    return (f[x^y]<0) ^ r[i] ^ c[j] ^ ((x in S) and ((x^y) in L))

def rect(x,u,v):
    return B(x,x) ^ B(x^u,x) ^ B(x,x^v) ^ B(x^u,x^v)

p = [[rect(x,F[1],F[2]) for x in P] for F in U]
est = [[int(sum(x^y for x,y in zip(p[t],r)) > q//2)
        for r in p] for t in range(3)]
def close(e,g):
    w = sum(x^y for x,y in zip(e,g))
    return min(w,len(e)-w) <= 1

chosen = next(e for e,g in combinations(est,2) if close(e,g))
if 2*sum(chosen)>len(chosen):
    chosen = [1-x for x in chosen]
g = [1]+[1-2*chosen[directions[i]] for i in range(1,d)]
assert g==f
C = [[B(i,j)^(f[i^j]<0) for j in P] for i in P]
def same(l,h):
    w = sum(x^y for x,y in zip(l,h))
    return min(w,q-w) <= q/10

def unmoved(C):
    count = 0
    for row in C:
        if not count:
            old,count = row,1
        else:
            count += 1 if same(row,old) else -1
    return [i for i,row in enumerate(C) if same(row,old)]

I,J = unmoved(C),unmoved(list(zip(*C)))
assert I == [i for i,x in enumerate(P) if pi[x]==x]
assert J == [j for j,y in enumerate(P) if th[y]==y]
majority = lambda b: int(sum(b)*2>len(b))
R = {i:majority([C[i][j]^C[I[0]][j] for j in J]) for i in I}
H = {j:majority([C[i][j]^R[i] for i in I]) for j in J}
V = sorted(set(I)&set(J))
assert gap - (q-len(V)) > 4
W = sum(1<<i for i in V)
lookup = {m&W:(i,s) for i,x in enumerate(words) for m,s in [(x,0),(~x,1)]}
errors = [0]+[1<<i for i in V]+[(1<<i)|(1<<j) for i,j in combinations(V,2)]
def decode(x):
    return next(lookup[x^e] for e in errors if x^e in lookup)

left,right = {},{}
for i in range(d):
    row = sum((B(i,P[j])^H[j])<<j for j in V)
    col = sum((B(P[j],i)^R[j])<<j for j in V)
    x,s = decode(row)
    y,t = decode(col)
    assert (x,s) == (pi[i],r[i]^r[P[I[0]]])
    assert (y,t) == (th[i],c[i]^r[P[I[0]]])
    left[x],right[y] = (i,s),(i,t)

def aligned(x,y):
    i,s = left[x]
    j,t = right[y]
    return B(i,j)^s^t

diag = [aligned(x,x) for x in range(d)]
assert all(diag[x]==(x in S) for x in range(d))
x,y = diag.index(0),diag.index(1)
changed = []
for k,F in enumerate(U):
    b = aligned(x,x^F[1])
    if b!=aligned(y,y^F[1]):
        changed.append(k)
    else:
        assert b==(a[k]<0)
assert changed == [a.index(1)]
print(gap,len(I),len(J),len(V),2*d,len(changed))
PY
~~~
