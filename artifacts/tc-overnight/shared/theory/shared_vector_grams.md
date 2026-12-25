# Two shared products with finite vector directions

## Model and rate

Let $C_t=AB_t$ have shape $k\times n_t$, with $A$ invertible and $t=1,2$.
Choose a shared $L\in O(k)$ and private $R_t\in O(n_t)$. A common index selects
an invertible $U$ from a nonempty finite menu. Use $G=A^{-1}L^\top U$.
The exact factors are $LAG=U$ and
$G^{-1}B_tR_t=U^{-1}LC_tR_t$. The shared quantizer preserves $U$.
For this $U$ each private encoder independently minimizes

$$
D_t=\|LC_tR_t-UV_t\|_F^2
$$

over its allowed matrices $V_t$. Equivalently it uses the right-factor metric
$U^\top U$. The target is the least $D_1$ at **each deterministic limit**
$D_2\le b$, with value $+\infty$ if infeasible. There is no time-sharing.
Codewords, $U$ and task menus are fixed in advance. Available private indices
may depend on $U$ but form a Cartesian product conditional on it.

A list of $M_0$ common choices and $M_t$ private matrix choices takes
$\lceil\log_2 M_0\rceil$ bits once and $\lceil\log_2 M_t\rceil$ bits privately
per task under fixed fields, using maxima if the menu lengths depend on $U$.
For independent column choices from $m_t$ vectors, separate fields cost
$n_t\lceil\log_2 m_t\rceil$. We distinguish fixed magnitudes from a finite
direction index with one **free nonnegative real scale** per column, zero
allowed. Real outer axes are free decoder side information throughout.
$G$ is for calibration only. These are index counts conditional on that
information. They give no finite total cost for arbitrary real metadata.
When a different index cap is imposed, use the actual permitted menus.

For **any** candidate choices of $U,L,V_t,R_t$ the specified right encoders
can only decrease each loss. Conversely their outputs belong to the same
menus. Thus the optimum over candidate decodes is exact for the encoders.
Any deterministic minimizing tie rule works. This also covers columnwise
encoding for product menus because the squared loss adds over columns.
Every bound over all decodes is pointwise, though a general nearest-factor
encoder need not attain it.

## Row Grams suffice, including rectangular and singular products

Write $H_t=C_tC_t^\top$, $K_t=UV_tV_t^\top U^\top$ and $P_t=LH_tL^\top$.
At fixed $L,U,V_t$, the least cost over $R_t$ is

$$
d(P_t,K_t)=\operatorname{tr}(P_t+K_t)-
  2\|P_t^{1/2}K_t^{1/2}\|_* . \tag{1}
$$

Indeed the cross term maximizes to $\|(LC_t)^\top UV_t\|_*$ by a singular
value decomposition, with orthogonal extensions at zero singular values.
Thin singular decompositions show that its nonzero singular values are
those of $P_t^{1/2}K_t^{1/2}$. Hence inner gauges, column order and private
right bases disappear, while simultaneous orthogonal conjugacy of the
**pair** of target Grams matters. At zero, (1) requires $P_t=K_t$, recovering
the common-congruence test.

Here is an exact reduction for arbitrary spectra. For fixed column magnitudes
one can retain a single representative per attainable $K_t$. With independent
column menus common to every position, there are at most
$\binom{n_t+m_t-1}{m_t-1}$ count histograms. This reduces the calculation.
It does not change the declared wire format. For integral vectors with
entries bounded by $B$, accumulate the $V_tV_t^\top$ sums one column at a
time. With $p=k(k+1)/2$, at most $(2n_tB^2+1)^p$ states per layer and
$m_t$ transitions per state suffice. This bound is pseudo-polynomial for fixed $k$.

For independent choices from one dictionary available at every column and free scales, put
$y_j=Uz_j$ for its vectors. Every feasible
Gram is a sum $\sum_{j\in J}w_j y_jy_j^\top$ with $w_j\ge0$ and
$|J|\le\min(n_t,p)$. Repetitions combine. Above $p$ active rays a linear
dependence lets us subtract a multiple of the dependence from the weights
until one vanishes, preserving nonnegativity and the sum. Conversely use the
square roots of these weights and pad with zeros. Zero vectors can be dropped
unless the whole alphabet is zero, when only the zero Gram is needed. A common rescaling minimizes
$T+S-2\sqrt{TS}f$ at $S=Tf^2$, where $T=\operatorname{tr}H_t$,
$S=\operatorname{tr}K_t$ and $f$ is the nuclear term of (1) after both Grams
are normalized to trace one. Here $0\le f\le1$ by Cauchy-Schwarz, and the
zero cases are immediate. Thus $S\le T$ suffices. The search is compact.

For each pair of fixed Grams or ray supports, test the two bounds
$(a_1,a_2)=(a,b)$ by the polynomial system

$$
L^\top L=I,\qquad X_tX_t^\top=LH_tL^\top,\qquad
Y_tY_t^\top=K_t,\qquad \|X_t-Y_t\|_F^2\le a_t
$$

using square $k\times k$ matrices $X_t,Y_t$ and, for rays, nonnegative
weights with the trace bounds just proved. By (1) this is equivalent even
when $n_t<k$. Given a feasible point, the original rectangular singular
decompositions give private orthogonals at the same $L,K_t$ and losses
**no larger** than the square-witness losses. Those particular square-witness
losses need not themselves be attainable in rectangular shape. Minimize $a$ over the finite
union. A feasible minimum is attained. On rational inputs, real quantifier
elimination in $O(k^2)$ variables of bounded degree gives a semialgebraic
test in $(a,b)$ and sample witnesses. For each fixed $k$ it takes polynomial
time per support pair in the input bit length by fixed-dimensional real
algebraic decision and sampling. The free-scale support count per task is
at most $\sum_{j\le\min(n_t,p)}\binom{m_t}{j}$. For $n_t\ge p$ one can
instead use the entire convex cone via equations for its span and its relative facets in fixed dimension.
No polynomial dependence on $k$, or on both unrestricted fixed-magnitude
alphabet size and column count, is asserted.

## A sharp support threshold in every width

The support bound $p$ cannot be decreased even with free axes. In the
$k$-dimensional space $E=\mathbf1^\perp\subset\mathbb R^{k+1}$, $k\ge2$,
take $U=I$, $H=I_E$ and all $p$ directions $e_i-e_j$, $i<j$. Work in
an orthonormal basis of $E$, using the identity target padded with zeros.
At $n=p$ equal weights $1/(k+1)$ give $I_E$. At $n=p-1$ the exact error is

$$
1-\sqrt{1-1/k^2}.
$$

An edge is absent, say $12$. In ambient coordinates $K_{12}=0$ and
$K\mathbf1=0$. Let $x=(e_1-e_2)/\sqrt2$ and $y$ be the normalized
projection of $e_1+e_2$ onto $E$. Thus
$x^\top Kx=(k-1)y^\top Ky/(k+1)$. In these two orthogonal rows the target
has unit row norms. The rowwise reverse triangle inequality alone gives
the lower bound

$$
\min_{s\ge0}\big[(1-\sqrt{k-1}\,s)^2+(1-\sqrt{k+1}\,s)^2\big]
=1-\sqrt{1-1/k^2}.
$$

Set $s=(\sqrt{k-1}+\sqrt{k+1})/(2k)$, $a=s^2\le1/k$. On every remaining
edge incident to $1$ or $2$ use weight $a$, and on every other edge use
$(1-2a)/(k-1)$. Summing the outer products gives eigenvalues
$(k-1)a,(k+1)a,1$ on $x,y$ and their orthogonal complement in $E$,
respectively. Formula (1) gives equality. The construction applies to
one task of a shared pair because the isotropic target has no axis preference.

## Closed planar reduction for every column count

For $k=2$ there is a direct construction avoiding real elimination. In the free-scale case each column chooses independently from the same dictionary within a task, conditional on the shared index. Linked choices across columns can invalidate the chord argument. For a
trace-one Gram $P$ put
$h(P)=(P_{11}-P_{22},2P_{12})$ and
$u(P)=(h(P),\sqrt{1-\|h(P)\|^2})$. Its image is the upper unit hemisphere.
For trace-one $P,Q$,

$$
\|P^{1/2}Q^{1/2}\|_*^2
=\operatorname{tr}(PQ)+2\sqrt{\det P\det Q}
=\tfrac12(1+u(P)\cdot u(Q)).
$$

The first equality expands the sum of the two singular values squared.
A common $L$ acts on both horizontal coordinates by the same planar
orthogonal $O$, and every such $O$ occurs by halving its rotation angle
and retaining a reflection if present. Write $u=(O h,u_3)$ for a normalized
target, $T$ for its trace before normalization.

* With a **fixed** nonzero decoder Gram, trace $S$, normalized lift $v$,
  the loss is $T+S-\sqrt{2TS(1+u\cdot v)}$. If either trace vanishes
  the loss is $T+S$. The dot product is affine in a single projection
  $x=\beta\cdot O h$ for a unit vector $\beta$, or constant.
* With **free scales**, every nonzero output direction $y=Uz$ supplies
  the equatorial vertex $h(yy^\top/\|y\|^2)$. The normalized decoder
  horizontal points are exactly convex combinations of at most $n$ such
  vertices. Thus they are vertices for $n=1$, the union of all chords
  for $n=2$, and the convex hull for $n\ge3$. After optimizing total
  scale the loss is $T(1-\max_v u\cdot v)/2$. Recover weights from
  barycentric coefficients $\lambda_j$ by
  $w_j=S\lambda_j/\|y_j\|^2$, with $S=T(1+u\cdot v)/2$. Zero target
  gives zero and an all-zero alphabet gives $T$.

For the polygon, a horizontal target inside gives zero error. Outside,
a maximizer is on an edge. Indeed in the open disk the function of the
horizontal decoder point $q$ is
$(O h)\cdot q+u_3\sqrt{1-\|q\|^2}$. Its only possible interior stationary
point is $q=O h$, and if $u_3=0$ it is nonconstant linear. A point or
segment hull needs only that point or segment.

Write a chord as $q=c\beta+s t\gamma$ with unit perpendicular
$\beta,\gamma$, $0\le c\le1$, $s=\sqrt{1-c^2}$ and $-1\le t\le1$.
Its midpoint is $c\beta$. For a diameter choose either normal and for a
vertex take $c=1$. The lifted last coordinate is $s\sqrt{1-t^2}$.
Cauchy-Schwarz in the last two coordinates gives

$$
\max_{v\text{ over chord}} u\cdot v
= c x+s\sqrt{1-x^2}
=\cos(\arccos x-\arccos c),\qquad x=\beta\cdot O h .
$$

Take $t=(\gamma\cdot O h)/\sqrt{1-x^2}$ when the denominator is positive,
and any $t$ otherwise. This proves the bound and produces a decoder.

For each shared $U$ and reflection choice parameterize $O$ by angle
$\theta$. Every projection is $a\cos\theta+b'\sin\theta$. A task-2
chord passes budget $b$ exactly when
$|\arccos x-\arccos c|\le\arccos(1-2b/T)$ for $0\le b\le T$.
This is a closed interval in $x$. Budgets above $T$ accept all such
chords, and negative budgets are infeasible. A fixed Gram passes precisely
when $u\cdot v\ge(\max(T+S-b,0))^2/(2TS)-1$ for positive traces.
Each test gives at most two circular arcs, possibly points. Handle constant
projections directly. Add polygon-interior angles by intersecting its
edge half-space tests, then take the union over task-2 candidates.

On each feasible arc each task-1 projection fills a closed interval
determined by endpoints and any contained extrema. For a chord clamp $c$
to that interval, and for a fixed Gram maximize the dot product. Check
polygon-interior intersection separately for zero. Recover an angle
giving the chosen projection, then lift $O$ to $L$ and apply (1). Empty
feasible unions give infeasibility. Preserve endpoints, including isolated
tangencies. Ties can use the first minimizing candidate in a fixed order.
The proof applies unchanged to additional constrained tasks by intersecting
their feasible angle unions.

Per $U$ let $N_t$ count the fixed Gram candidates or the required
vertices, chords or polygon edges. Ray counts are at most $m_t$,
$\binom{m_t}2$ for $m_t\ge2$, and $m_t$ respectively after deduplication.
The scan can avoid testing candidate pairs. Store the sorted disjoint
task-2 arcs. Each nonconstant task-1 projection has two extrema and at
most two further crossings of $x=c$ for a chord. Between successive such
angles the loss is monotone. Binary search finds the first and last
feasible point in each closed piece, which suffice. Polygon-interior arcs
can be intersected in one sweep. Thus sorting the interval endpoints,
forming their unions or intersections and querying all candidates costs
$O((N_1+N_2)\log(2+N_1+N_2))$ real arithmetic operations after constructing
the candidate lists. For rays add $O(\sum_t m_t\log(2+m_t))$ to build
and deduplicate the lists' underlying vertex sets. Endpoints
can be represented by intersecting lines with the unit circle, using
square roots and order comparisons. This count excludes bit complexity,
forming the target Grams and recovering private orthogonals.

## Two planar checks

For free column scales take $U=I$ and the same three unit vectors
$e_1,(1/2,\pm\sqrt3/2)^\top$ for both tasks. Let
$C_1=\operatorname{diag}(\sqrt3/2,1/2)$ and $C_2=e_1$. Both traces
are one and both tasks individually admit zero. The lifted horizontal
targets have the same direction and radii $1/2,1$. The decoder vertices
form an equilateral triangle. For $0\le b\le1/4$ task 2 may deviate from
a vertex by at most $\phi=\arccos(1-2b)\le\pi/3$ in the doubled angle.
The best task-1 chord has $c=1/2$ and nearest normal $\pi/3-\phi$ away.
Consequently

$$
x=\tfrac12\cos(\pi/3-\phi),\qquad
D_1^*(b)=\tfrac12(1-x/2-\sqrt3\sqrt{1-x^2}/2).
$$

At $b=0$ the exact cost is $(7-3\sqrt5)/16$, at $b=1/13$ it is
$(81-15\sqrt{29})/208$, and for $b\ge1/4$ it is zero. To see the
first attainment directly, take $L=I$, $R_2=1$ and $R_1$ with columns
$(\cos t,-\sin t)^\top,(\sin t,\cos t)^\top$, where
$0<t<\pi/4$ and $\tan t=\sqrt5-2$. The first transformed column has
angle between $-\pi/6$ and zero, and the second between $\pi/6$ and
$\pi/2$. Projecting onto the nearest rays $e_1$ and
$(1/2,\sqrt3/2)^\top$ gives scales $\sqrt3\cos t/2$ and
$\sqrt3(\sin t+\cos t)/4$. Their squared sum is
$(9+6\cos(2t)+3\sin(2t))/16=(9+3\sqrt5)/16$. This also gives ordinary
Euclidean nearest-factor attainment because $U=I$.

Padding $C_1$ with a third zero column permits weights
$(2/3,1/6,1/6)$ and zero cost already at $b=0$. Alternatively rotating
the original two-column $C_1$ on the left by $\pi/6$ puts its horizontal
target at an edge midpoint and gives zero at $b=0$ with the same individual
singular values and index budgets.

The right-factor metric matters. Take $C=I_2$, $U=\operatorname{diag}(2,1)$
and rays $z_1=(1/2,0)^\top$, $z_2=(3/10,4/5)^\top$. The unit output
directions have dot product $3/5$. The chord formula gives cost $1/5$ at
equal scales $3/\sqrt{10}$. The midpoint and total trace are unique.
Up to column order the polar target has columns
$(3,-1)^\top/\sqrt{10},(1,3)^\top/\sqrt{10}$, uniquely since the decoded
matrix is invertible. Euclidean projection of the second exact input
$U^{-1}(1,3)^\top/\sqrt{10}$ onto $z_2$ uses scale $255/(73\sqrt{10})$.
Thus ordinary Euclidean nearest-factor encoding cannot attain this optimum
even with favorable ties in the prescribed exact-$U$ gauge. Its set of
nearest choices including ties is compact as the axes vary, giving a strict
gap. The example leaves open gauges in which the first factor itself is
rounded away from its exact input.
