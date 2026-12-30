# Paying for hidden binary labels at every pivot

Use raw sign access at order $d=2^k$ and the
[exact-real selection model](../kh-sprint-2026-12-19/h1/scan.md#statement).
The following promise allows arbitrary independent hidden row and column
permutations and signs. The algorithm learns all the labels needed for
both transforms. It also gives a deterministic shared mask at the
$\sqrt{2\ln(2md)/d}$ factor for normalized output, for any bank of $m\ge1$
real inputs.

Write $x,y$ for the **unknown** row and column indices on binary $k$-cubes.
Assume the sign table before the hidden decorations is
$$
             (-1)^{x\cdot y+F(x)\cdot G(y)},\qquad
             F,G:\mathbb F_2^k\longrightarrow\mathbb F_2^r.             \tag{1}
$$
No rank or independence condition on the coordinates of $F,G$ is needed.
Let $a$ be the smallest positive mass of a one in any affine binary
function of $(x,F(x))$, for uniform $x$. Define $b$ similarly on columns.
We include constants and omit functions identically zero on the given
set. Take a bound $M\ge1$, with $2^r,M$ polynomial in $k+2$.

**Coset approximation theorem.** On some row subspace $V$ and
column subspace $W$ of dimensions adding to $k$, suppose $F$ and $G$
agree with maps constant on the respective cosets except on fractions
$\delta_F,\delta_G$ of their cubes, with
$$
 \delta_F\le a/(100\cdot4^r),\qquad
 \delta_G\le b/(100\cdot4^r),\qquad
 \max(\delta_F,\delta_G)\le M a b .                                  \tag{2}
$$
There is a uniform deterministic algorithm with
$d\,\mathrm{poly}(k+2,2^r,M)$ setup including all raw probes,
and $O(m\,2^r d(k+r+1))$ additional work for selection and transforms.
Only bounds for $r,M$ are used. The subspaces need not be perpendicular.
This theorem works for sign tables with distinct dephased rows and
distinct dephased columns. Hadamards have this property.

**Three residual bits.** There is also a sufficient condition on (1)
with $r=3$ that uses no coset approximation assumption. Suppose the
table is Hadamard, both $F,G$ take the value zero with probability at
least $7/8$, and for every nonzero coefficient vector $\ell$ in three bits,
neither $\ell\cdot F$ nor $\ell\cdot G$ has a nonzero period. Then the same algorithm, with a polynomial parameter,
recovers and signs it. The proof uses both Gram equations and all
frequencies together. The [one-frequency obstruction](../kh-sprint-2026-12-19/h1/frequency.md)
allows a shift with three independent differences even when four
parity coefficients do not vanish.

The coset theorem is the more general algorithmic tool below. In
particular it also applies with many scalar periods. We give a family
with exactly $k+r$ dephased binary rank and no nontrivial translation
on either axis. These results leave unrestricted
[HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) and the
full $k+3$ rank promise open.

## One address list for approximate rectangles

At a binary pivot of width $k\le z\le k+r$ use two known label cubes
of dimension $z$. A label need not have a physical representative.
The list depends only on $k,z,r,M$.

### Three simultaneous injections

We use a small variant of the [linear rank disperser proof, Sections 2–3](../../drafts/rank-dispersers-and-hadamard-signing-v2.tex).
For three prescribed $z$-spaces of $\mathbb F_2^{2z}$ there is a map
to $z+C$ bits injective on all three individually, from a list generated
in $\mathrm{poly}(z+1)$ time without those spaces. Here $C=5997$ counts appended rows.
The width constant $10^{10}$ in the cited construction stays unchanged.

Here are the changes to that construction. Retain the same auxiliary
maps, scale $S$, update $A'=A+P^\top Q$, widths, compression parameter
$\epsilon=10^{-6}$ and refresh. For each of the three spaces $U_i$
track in the proof the two defects $\ker(A|_{U_i})$ and
$(AU_i)^\perp$, both of dimension $s_i$. Take $s=\max_i s_i$ and sum
the weighted loss $\Phi$ over the three pairs, keeping $s+\Phi\le S$.
Initially the maps used to observe defects are identities.

For $S\ge2000$ use $t=\lfloor S/1000\rfloor$. Skip the change when
$s\le0.9S$. Otherwise every pair with $s_i>0.8S$ has both observed
dimensions at level zero above $0.6S$, since $\Phi<0.1S$.
The **average** rank in the proof of the choosing-rows lemma is
at least $0.9t$ on each such image. Hence some common row choices for
the two update factors lose at most $0.6t$ rows in total over all
these images on both sides. The update lemma gives
$s_i'\le s_i-0.4t$ for all these pairs. Every smaller pair reaches
at most $0.801S$. Thus $s'\le s-0.0002S$ in the active case.

With the same common random bits for all the refreshes, sum the
individual estimates from the proof to obtain
$$
  \mathbb E(s'+\Phi')\le(1+6\epsilon)s'+(1/4+4\epsilon)\Phi .
$$
Both the skip and the active cases give a bound below $0.9999S$.
The same constant branching and logarithmic number of steps therefore
suffice. Once $S<2000$, append at most $1999$ coordinate rows for
each kernel, padding with zeros. Enumerate all choices. Some choice
is injective on each kernel and the old rows are still present.
This proves the variant, including generation. The extra output bits
avoid any need for simultaneous exact repairs in the last step.

### The probes and their guarantee

Write $L=z+C$. For each listed map $N(x',y')=P x'+Q y'$ retain it
only if both axis restrictions are injective. For every shift $t$
in an $\eta$-biased multiset on $L$ bits, list all solutions of
$$
       N(x',y')=t,\qquad
       \eta=2^{-C-5r-10}/(1+M).                                    \tag{3}
$$
Use the [binary-field construction](../kh-sprint-2026-12-19/h1/rank2.md#1-a-universal-list-of-pairs-with-a-density-guarantee)
with field size the least power of two at least $\max(2,L/\eta)$.
Thus every nonconstant character has average of magnitude at most $\eta$,
including after a surjective linear quotient. There are at most $2^z$
solutions per shift, by axis injectivity. Elimination and enumeration
including the field setup take $d\,\mathrm{poly}(k+2,2^r,M)$ time.

Let $A,B$ be sets of actual labels of sizes at least
$a d/4^r,b d/4^r$. Suppose $A$ differs from a union $A_*$ of cosets of a
subspace $U$ in at most $\delta_F d$ points and $B$ from a union $B_*$
of cosets of $T$ in at most $\delta_G d$ points. Assume (2) and put
$u=\dim U$, $v=\dim T$, with
$$
                       k-4r\le u+v\le k .
$$
Then (3) hits $A\times B$. For the proof choose a map injective on
both full axes and on $U\times T$, extending the latter to a $z$-space
first. This third injection makes each coset pair contribute one point
precisely when $t$ lies in a particular affine space of codimension
$L-u-v$. Character expansion of its indicator gives probability
$2^{u+v-L}\pm\eta$. Put $E_*=2^{-L}|A_*||B_*|$. The expected count on
$A_*\times B_*$ is therefore at least
$(1-2^{L-u-v}\eta)E_*$.

For the row losses fix one coset $X$ in $A_*$ with $m_X$ missing
points. Work modulo $QT$, on $L-v$ bits. The $m_X$ row images under
$P$ are distinct there by the third injection. The $b_*=|B_*|/2^v$
images of the column cosets are distinct by axis injectivity.
Each pair summing to the image of $t$ corresponds to exactly one
solution. Its expected count, summed over these pairs, is at most
$$
               2^{v-L}m_X b_*+\eta\sqrt{m_X b_*}.
$$
Indeed the uniform contribution is the first term. Character
orthogonality, the bias bound and Cauchy–Schwarz on the two Fourier
transforms bound the rest. Sum over $X$ and use Cauchy–Schwarz again.
With $e=\sum_X m_X$, the loss divided by $E_*$ is at most
$$
  \frac{e}{|A_*|}+\eta\,2^{L-(u+v)/2}
                       \sqrt{\frac e{|A_*||B_*|}}.
$$
The first term is at most $1/99$. Since $|A_*|\ge a d/(2\cdot4^r)$
and similarly for $B_*$, the second is at most
$\eta\,2^{C+5r+1}\sqrt M$. The same estimates apply to column losses.
As $L-u-v\le C+5r$, a positive count remains. This argument permits
the missing points to be placed adversarially, even inside both families
of cosets.

## Why the same list works at later pivots

Dephase on an arbitrary row and column by reading both lines. In
binary coordinates the resulting table has entries $X^\top Y$, where
$$
 X=(x+x_0,F(x)+F(x_0)),\qquad Y=(y+y_0,G(y)+G(y_0)).
$$
Use [binary Schur pivots](../kh-sprint-2026-12-19/h1/probes.md#adaptive-recovery-at-rank-at-most-one-above-walsh).
Each new pivot reads both actual lines and increases the rank of the
minor by one. If two labels on one side agree, read both actual lines.
One must disagree with the identical predictions. This always applies
below width $k$. Otherwise store dictionaries of the distinct labels
on both sides.

For the proof let $R,S$ have as rows the $X^\top,Y^\top$ of the pivot
rows and columns respectively. Their minor $RS^\top$ is invertible.
The two observed labels are $SX$ and $RY$, and the remaining binary
error at a cell is
$$
        X^\top\bigl(I-S^\top(RS^\top)^{-1}R\bigr)Y.                  \tag{4}
$$
The middle matrix has rank $h=k+r-z$ by projection onto $\ker R$.
Factor it in the proof so (4) is $\lambda(X)\cdot\mu(Y)$ for linear
maps to $h$ bits. Neither the maps nor the coordinates in (1) have
to be recovered to run the test.

Group rows by $(F(x),\lambda(X))$ and columns by $(G(y),\mu(Y))$.
With any error, one column gives a nonzero affine parity of the row
data. Its support has mass at least $a$. Among at most $4^r$ row
classes some class of mass at least $a/4^r$ participates. Fix a row
of it and repeat on columns. This gives a whole rectangle of errors
with the two required masses.

For a fixed row class replace the condition $F(x)=i$ by that on its
coset approximation, still using the fixed value $i$ in the linear
test on $\lambda$ and in the label $SX$. The resulting domain differs
by at most $\delta_F d$ points. It is a union of cosets of the
intersection of $V$ with the kernel of at most $h$ linear forms on
$x$. On this class the map to $SX$ is affine. Its linear part loses
at most $h$ dimensions, since $S$ has rank $z$. The image of the
approximating domain is thus a union of cosets of dimension at least
$\dim V-2h$ and at most $\dim V$. Taking images under one map cannot
increase the symmetric difference. Distinctness of the **actual**
labels preserves the required class size. The column argument is
identical, giving the dimension sum required for (3).

Probe the listed pairs when both physical labels exist. A discrepancy
supplies the next pivot. Agreement throughout proves the prediction
exact. There are at most $k+r+1$ stages. In particular no step assumes
that the algorithm happened to find the original Walsh coordinates,
or that a moving prediction is Hadamard.

The final minor gives a dot-product representation in $z\le k+r$ bits
after changing labels on one axis. Pad unused inputs by zero and give
unused outputs weight zero in [weighted Walsh selection](../kh-sprint-2026-12-19/h1/compact.md).
Only the $d$ actual outputs count in the potential. Restore scale
$1/\sqrt d$, absorb the known column signs into the mask and restore
the known row signs for the transforms. This proves the peak and time
bounds above. The same representation applies either orientation to
any new vector in $O(2^r d(k+r+1))$ work. For example it pays for the
products in the [growth procedure](growth.md) under (2), with one
shared setup.

## Fourier argument for three bits

Use uniform-expectation Walsh coefficients. Write $d_i(s)$ for the
coefficient of $1_{F=i}$ at $s$ and $c_j(t)$ for that of $1_{G=j}$
at $t$, with $i,j$ in dual three-bit spaces. The vectors are
$d(s),c(t)$. In this section all frequencies in sums below are nonzero
unless otherwise stated. Put $\alpha=\Pr[F\ne0]$, $\beta=\Pr[G\ne0]$.
For an eight-vector $z$ put
$$
       w(z)=\sum_i z_i^2,\qquad D(z)=w(z)-2z_0^2.
$$
The key estimate is
$$
      \sum_{s\cdot t=1} w(d(s))w(c(t))
              \ \le\ 4\cdot10^9\,\alpha^2\beta^2 .                 \tag{5}
$$
We prove it without the $7/8$ condition. Only in applying it will we
need lower bounds for the parity masses.

### The possible extreme vectors

Let $\mathcal D_F(t)$ consist of all $F(x)+F(x+t)$.
It spans the three-bit space at every $t\ne0$ by the scalar-period
hypothesis. Also
$$
       \langle c(t),\chi_u\rangle=0\quad(u\in\mathcal D_F(t)),
       \qquad \chi_u(j)=(-1)^{u\cdot j}.
$$
This is row orthogonality in (1). The vector is also orthogonal to
the constant, since the color indicators sum to one. The analogous
facts for $d(s)$ follow from column orthogonality.

Choose a basis in $\mathcal D_F(t)$ and use its dual coordinates on
the column colors. Within the orthogonal complement of the constant
and the three basis characters the projection of the coordinate
vector at zero has norm $1/\sqrt2$. Its unit direction $e$ has values
$$
           \frac1{\sqrt8}(2,-1,0,1)
             \quad\text{at Hamming weights }0,1,2,3
$$
respectively. Hence for $z=c(t)$ the defect $D(z)$ is the squared
distance to the line through $e$. This holds with either axis as the
starting point. In particular the defects are nonnegative and Parseval
gives, with $p_i=\Pr[F=i]$,
$$
       \sum_s D(d(s))=\alpha^2-\sum_{i\ne0}p_i^2\le\alpha^2,
       \qquad \sum_t D(c(t))\le\beta^2.                             \tag{6}
$$

Call a nonzero vector close when $D(z)\le w(z)/1024$.
After normalization its distance to its projection is at most $1/32$.
For close $c(t)$ this implies two facts.

* In the displayed coordinates each of the four odd-weight labels
  $j$ has $c_j(t)^2\ge w(c(t))/16$.
* Every nonzero difference in $\mathcal D_F(t)$ is one of the three
  basis elements. Indeed the scalar product of $e$ with each character
  of weight two or three is $\sqrt2$. The projected normalized vector
  has length at least $\sqrt{1-1/1024}$ and the remaining term changes
  a scalar product by at most $\sqrt8/32$.

### Charging a close frequency on both axes

Fix $t$ with $c(t)$ close. In the selected basis for row colors let
$u=111$ and let $S$ be the linear space of vectors $z$ with
$z_i=z_{i+u}$ for every $i$. Only the current basis is used here.
Then
$$
       \sum_{s\cdot t=1} w(d(s))
       \ \le\ 10^8\!
        \sum_{\substack{s\cdot t=1\\d(s)\notin S}}D(d(s)).         \tag{7}
$$
To see the constraint on the left, set $v(x)$ equal to the coordinate
unit vector at $F(x)$. The matrix
$$
   \sum_{s\cdot t=1} d(s)d(s)^\top
     =\tfrac14\mathbb E_x
       (v(x)-v(x+t))(v(x)-v(x+t))^\top
$$
is a nonnegative sum of outer products of endpoint differences along
edges of the three-cube. Its diagonal has equal total on even and
odd labels. Entries between labels differing by $111$ vanish, and
the diagonal entry at $111$ is at most the sum at weight two.

For details of the constant, divide the matrix by its trace, omitting
the zero case. Regard it as $\mathbb E zz^\top$ for normalized
$d(s)$ with weights proportional to $w(d(s))$. Let $\tau$ be the
rightmost sum in (7) divided by the original trace. Keep $z'=z$ if
$z\in S$, and otherwise project $z$ to its own extreme line, using
the basis chosen from $\mathcal D_G(s)$ for that vector. We have
$\mathbb E\|z-z'\|^2=\tau$ and $\mathbb E\|z'\|^2=1-\tau$.
For every matrix of operator norm at most one, its quadratic-form
average changes by at most $\rho=2\sqrt\tau$ by Cauchy–Schwarz.

Write $S_i,E_i$ for the total squared mass of $z'$ at Hamming
weight $i$ in the kept and the projected parts, respectively, including
the expectation weights. All weights here refer to the fixed basis
at $t$. Kept vectors have equal mass on even and odd labels. Every
projected vector has half its mass at zero, independent of its own
basis. The even-minus-odd test gives $2E_2\le\rho$.
In the test $\sum_{\mathrm{wt}(i)=1}z_i z_{i+u}$, the original
average is zero and the kept contribution is $S_1$. The projected
contribution has magnitude at most $\sqrt{E_1 E_2}$. Thus
$$
             S_2=S_1\le\rho+\sqrt\rho .
$$
The full kept mass is at most $8S_1$ since each kept vector sums to
zero and has equal paired coordinates. The diagonal comparison at
$111$ gives $E_3\le S_2+E_2+2\rho$. Every extreme line has four
nonzero labels besides zero, each carrying one eighth of its squared
mass. At least one has weight two or three. The projected mass is
therefore at most $8(E_2+E_3)$. Altogether
$$
                1-\tau\le 8(6\rho+2\sqrt\rho),
$$
which is impossible if $\tau<10^{-8}$. This proves (7).

For a fixed $s$, a close $c(t)$ charged in (7) has some odd label
$j$ with $\langle d(s),\chi_j\rangle\ne0$. Indeed vanishing on
all four of these characters is exactly membership in $S$, by
inversion on the three bits. The label can depend on $s,t$.
For each such $j$, no column pair at difference $s$ can have colors
$0,j$, by orthogonality. Consequently
$$
 \sum_{j:\langle d(s),\chi_j\rangle\ne0}
     \ \sum_{t:s\cdot t=1} c_j(t)^2
    \ \le\ \tfrac12\Pr_y[G(y),G(y+s)\text{ are distinct and nonzero}]
    \ =\sum_{t:s\cdot t=1} D(c(t)).
$$
Here a color's sum of squares is one quarter of its indicator's
change probability. Subtracting the zero-color change probability
from the sum for all nonzero colors gives the equality.

Multiply (7) by $w(c(t))$ and sum over close $c(t)$. In the reversed
order use $w(c(t))\le16 c_j(t)^2$ for a witnessing label. The
contribution to (5) is at most $16\cdot10^8$ times
$\sum_{s\cdot t=1} D(d(s)) D(c(t))$. Interchanging axes handles
all close $d(s)$ with the same cost. For pairs with neither vector
close the multiplier $1024^2$ suffices directly. This and (6) prove
(5). The use of simultaneous row and column differences is essential
in this estimate.

### From (5) to probes

We first check $a\ge\alpha/64$ and $b\ge\beta/64$ when both minority
masses are at most $1/8$. An affine form with a nonzero $x$ coefficient
has mass at least $1/2-\alpha$. For a nonzero pure parity of $F$ let
$H$ be its kernel in the color space. At each $s\ne0$, the restrictions
to $H$ of the constant and the three characters forced to vanish
include at least three distinct characters. Inverting on the four
points of $H$, the possible missing coefficient contributes at most
$\|d(s)|_H\|_2/2$ to $|d_0(s)|$. Each of the other three contributes
at most $\|d(s)|_{H^c}\|_2/2$, since its full sum vanishes.
Take the Euclidean norm over frequencies. With $p=\Pr[F\notin H]$,
Parseval gives
$$
         \sqrt{\alpha(1-\alpha)}
           \le \tfrac12\sqrt{2\alpha}+\tfrac32\sqrt p.
$$
Thus $p\ge\alpha/64$. Complementing a pure parity gives mass at least
$1-\alpha$. The same proof applies to $G$.

Orient the proof so $\beta\le\alpha$. If $\beta\ge10^{-26}/(k+1)$,
each nonzero residual (4) has a class rectangle of inverse-polynomial
densities in the two $z$-bit cubes by the preceding mass bounds.
Include the pairs $(x',x'+t)$ for every $x'$ with shifts of bias
$10^{-35}/(k+1)$ in each such cube. The same character estimate as
in (3) hits every such rectangle, since the two densities are each at
least $\beta/(64\cdot 4^3\cdot 2^3)$.

Otherwise let $V$ span those $t\ne0$ with
$$
          \sum_{s\cdot t=1}w(d(s))\le10^{18}\alpha\beta .
$$
Taking a basis from the generators and applying (5) outside the span
gives
$$
 \sum_{s\notin V^\perp}w(d(s))\le k\,10^{18}\alpha\beta,\qquad
 \sum_{t\notin V}w(c(t))\le4\cdot10^{-9}\alpha\beta .
$$
The left sum is the mean total conditional variance of all row color
indicators given the coset of $V$. For a distribution $(p_i)$, the
error of choosing a most likely label is
$1-\max p_i\le1-\sum p_i^2$. Thus the sums bound the fractions of
errors in approximating $F,G$ by the most likely colors on cosets
of $V,V^\perp$ respectively. They meet (2) with
$M=10^{23}(k+1)$ by the bounds for $a,b$ and the upper bound on
$\beta$. If the two axes were reversed, just interchange their roles
in the conclusion. The algorithm includes both types of probes without
knowing the orientation or the masses.

## Examples and limits

### Hidden switches with growing rank and two imperfect axes

Take $r\ge3$ and $h=2^{r+2}$. Use $k=2rh$ bits, with row $(a,z)$ and
column $(b,w)$, each variable comprising $r$ blocks of $h$ bits. Choose
pairwise disjoint sets $S_i\cup\{p_i\}$ of nonzero block values with
$|S_i|=2^{3h/4}$ and $p_i\notin S_i$. This fits since
$r(2^{3h/4}+1)<2^h$. On a block vector $z$ write
$$
    D_i(z)=1[\forall j\ne i,\ z_j\in S_i],\qquad
    R_i(z)=1[\forall j\ne i,\ z_j=p_i].
$$
The $2r$ sets are disjoint. For distinct indices there is a third
index constrained by both. Define
$$
     F_i(a,z)=D_i(z)+R_i(z)1[a_i=0],\qquad
     G_i(b,w)=D_i(b)+R_i(b)1[w_i=0].
$$
Each term $F_iG_i$ is a valid rectangular switch. The row indicator
uses only $z_{-i},a_i$, while the column indicator uses only
$b_{-i},w_i$. Summing a row-pair character over the column support
gives zero if the rows differ in any of $z_{-i},a_i$. Thus rows on
opposite sides of the switch stay orthogonal. The switches combine
because the column supports are disjoint, so a row product changes by
the sum of the individual changes. The table is Hadamard.

The zero and unit axes are untouched and both color images include
all units. Hence the labels on each side span $k+r$ dimensions and
this is the dephased rank. Each unit color has mass
$$
              p=2^{-(r-1)h/4}+2^{-rh}.
$$
Both minimum affine masses in the theorem equal $p$. A linear
coordinate contribution has mass at least $1/2-rp$, and the pure
color parities and their complements have the claimed minimum. The
subspaces changing $a$ and $w$ give $\delta_F=\delta_G=r2^{-rh}$,
so (2) holds with $M=1$. Here $r=O(\log(k+2))$ and $r$ is unbounded.

A period of $F$ must preserve every $R_i$, since these are exactly
the $z$ where $F_i$ varies in $a$. It shifts no $z$ bit, and then
no $a_i$ bit. A constant difference of $F$ must be zero since the
zero label has mass above half. The argument for $G$ is identical.
Consequently neither whole axis admits a nontrivial projective
translation. In fact closure of the dephased rows under multiplication
by a fixed sign word would translate their binary labels by a fixed
vector, by injectivity of the label representation. The graph of
$F$ would then have a constant difference. Overall signs make no
difference after normalizing the anchor column.

These tables are also far from **every** signed permuted Walsh table.
Take three independent uniform row indices $x_1,x_2,x_3$. With
probability at least $p(1-3rp)$ the first has color $e_1$ and the other
two and $x_1+x_2+x_3$ have color zero. Indeed conditional on the
first index each of the last three labels in this test is uniform
on the row cube before applying $F$. The product word then differs
from the row at the sum in $pd$ signs, and no other signed row is
closer by orthogonality. A signed permuted Walsh table has a signed
row for that triple and its index is uniform unconditionally.
If $L_0$ entries differ between the two tables, expected edits on
the four rows sum to $4L_0/d$. Thus
$$
             L_0\ge p^2(1-3rp)d^2/4=\Omega(d^{7/4}).
$$
This uses the [triple test](../kh-sprint-2026-12-19/h1/rank2.md#6-a-genuine-pivot-separation-from-the-area-condition-and-a-limit)
on one fixed color. The example concerns the coset theorem. Its
individual scalar components have many periods.

### Where the spectral estimate uses the period condition

Use three-bit halves at order 64. With subscripts cyclic modulo three
put $Z_i=\{e_{i+1},e_{i+1}+e_i\}$ and set
$$
           F_i(a,z)=a_i 1[z\in Z_i],\qquad
           G_i(b,w)=\prod_{j\ne i} b_j .
$$
This varies the [single-frequency example](../kh-sprint-2026-12-19/h1/frequency.md).
Different $z$ cancel on $w$, and for equal $z$ at most one $F_i$ can
change. A change then cancels on $b_i$. All unit lines are untouched,
and both images contain the units, giving rank nine. At $t=(111,0)$
the row differences are zero and the three units. In numeric color
order $64c(t)=(-16,8,8,0,8,0,0,-8)$, an exact extreme.
Nevertheless the trace in (7) is $1536/64^2$ and every contributing
row vector has defect zero. Column scalar periods invalidate the
projection step for those vectors. This is a failure of (7) without
its hypothesis. It is not a lower bound on probing.

### Finite replay

Run the following from the checkout root with Python 3.11 or newer.
It checks the numerical conditions of the growing family by integer
counts for $3\le r\le 8$, the three-bit extreme directions for every
ordered basis, and the order-64 boundary including its Gram equations,
rank, and covariance sums.

~~~python
from itertools import permutations
from math import prod

def dot(x, y):
    return (x & y).bit_count() % 2

def span(labels):
    space = {0}
    for x in labels:
        space |= {x ^ y for y in space}
    return space

for r in range(3, 9):
    h = 2 ** (r + 2)
    n = 2 ** (r*h)
    q = 2 ** ((3*r+1)*h//4) + 1  # p*n
    assert r * (2 ** (3*h//4) + 1) < 2**h
    assert (2*r + 2) * q <= n and 3*r*q < n
    assert 100 * 4**r * r <= q and r*n <= q*q

bases = 0
for B in permutations(range(1, 8), 3):
    if len(span(B)) != 8:
        continue
    bases += 1
    e = [8*(j == 0) - 1 - sum((-1)**dot(j, i) for i in B)
         for j in range(8)]
    assert sorted(e) == [-2]*3 + [0]*3 + [2, 4]
    assert sum(v*v for v in e) == 2*e[0]**2
    assert all(sum(v*(-1)**dot(j, i) for j, v in enumerate(e))
               == 8 * (i != 0 and i not in B) for i in range(8))
assert bases == 168

Z = [{1 << ((i+1) % 3), (1 << ((i+1) % 3)) | (1 << i)}
     for i in range(3)]
F = [sum((x & (1 << i)) for i in range(3) if x >> 3 in Z[i])
     for x in range(64)]
G = [sum(prod((y >> j) & 1 for j in range(3) if j != i) << i
         for i in range(3)) for y in range(64)]
rows = [sum((dot(x, y) ^ dot(F[x], G[y])) << y for y in range(64))
        for x in range(64)]
assert rows[0] == 0 and all(r % 2 == 0 for r in rows)
assert all((r ^ s).bit_count() == 32 for r, s in permutations(rows, 2))
assert len(span(rows)) == 512

def coeff(colors, t):
    return [sum((-1)**dot(x, t) for x, u in enumerate(colors) if u == i)
            for i in range(8)]

assert {F[x] ^ F[x ^ 7] for x in range(64)} == {0, 1, 2, 4}
assert coeff(G, 7) == [-16, 8, 8, 0, 8, 0, 0, -8]
trace = 0
for s in range(64):
    if dot(s, 7):
        z = coeff(F, s)
        w = sum(v*v for v in z)
        assert w == 2*z[0]**2
        trace += w
assert trace == 1536
print(bases, len(span(rows)), trace)
~~~

Expected output is `168 512 1536`. This replay does not construct the
asymptotic rank-disperser list or benchmark the selector.
