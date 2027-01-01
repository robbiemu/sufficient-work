# Bounded products with two private sets of Hadamard factors

Let $A=(A_b)$ and $B=(B_c)$ be two tuples of independent raw sign
Hadamards. Use a public formula $M(A,B)$ of order $D$, affine in each
**tuple** separately, giving a raw sign Hadamard for every choice of
the sources. A cell may contain a constant, linear terms and products
of one entry from each tuple. The positions and signs of the terms
can be arbitrary. Within a tuple there are no products. Take the
source orders and the number of sources polynomially bounded in $D$.

**Product result.** Given scalar access to the individual sources, an
exact product $M(A,B)u$ or $M(A,B)^\top u$ for polynomially bounded
integer $u$ takes

* $O(D\log^2(2D))$ scalar source reads, and
* bounded integer products in either orientation on the sources, with
  **sum of their orders** $O(D\log^2(2D))$.

The new integers are polynomially bounded in $D$. Splitting positive
and negative parts into bit planes costs at most one extra logarithm
if the source routines only take zero-one vectors. Thus near-linear
deterministic scalar depth on the individual products implies the
same for the constructed product. Setup reads count. Computation
between reads is unrestricted throughout.

The [affine result](affine-lift.md) gives this conclusion with a single
private tuple. Applying it with $B$ fixed initially asks for directions
that can themselves depend on unread entries of $B$. We recover the
Gram matrix specifying those directions. The key step gets **all** the
inner products against one test vector of the coefficients of the
formal $A$ entries at near-linear cost in $D$ even when there are
quadratically many such coefficients.

There are [consequences for groups of inputs and physical access](#using-the-products).
The source assumption matters. In particular, this gives no general
way to find a representation from a raw input or to charge near-linear
time for [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

## Which Gram matrices to recover

We can assume source orders at least four. Orders one and two may
instead be handled as explained [below](#small-sources). Transposition
just changes the public formula. For fixed $B$ write
$$
                M(A,B)u=v_0(B)+\sum_b L_b(B)\operatorname{vec} A_b
$$
with vectorization in row order. We use the following facts from
[the affine Gram calculation](affine-lift.md#a-gram-matrix-with-two-repeated-off-diagonal-patterns).
For an affine vector function of independent source tables, constant
squared norm on all choices implies mutually orthogonal ranges of its
coefficient matrices and orthogonality to its constant term. On an
order-$t$ source the Gram matrix of the coefficients has the form
$$
       G=P\otimes I_t+I_t\otimes Q+\operatorname{diag}(g_{ij}),       \tag{1}
$$
where $P,Q$ are symmetric with zero diagonal. Its action on $X$ is
$PX+XQ+g\odot X$. The ranks sum to at most the output dimension.
This applies to $G_b=L_b^\top L_b$ since the squared norm is
$D\|u\|_2^2$. The affine scalar result also shows that for fixed $B$
each physical entry is a constant or a signed source entry.
In particular $L_b(B)$ is integral.

Here is an elementary way to determine every operator (1) from
$p=O(\log(2D))$ simultaneously chosen tests. For $X$ a fixed
order-$t$ Hadamard with independent row and column signs, put
$$
 T_X(P,Q,g)=PX+XQ+g\odot X,\qquad
 \|(P,Q,g)\|_*^2=t\|P\|_F^2+t\|Q\|_F^2+\|g\|_F^2 .
$$
The expected squared output norm is exactly the squared input norm.
All cross terms vanish by the independent signs and the zero
diagonals. Every squared output norm is at most three times the
squared input norm by Cauchy–Schwarz. Write $T_X^*$ for the adjoint
in these metrics. Then $R_X=I-T_X^*T_X/3$ is a positive contraction,
and $\mathbb E\|R_X a\|_*^2\le(2/3)\|a\|_*^2$. For $p$ independent
draws the expected squared Frobenius norm of the product of the
$R_X$ is at most $(2/3)^p$ times the dimension. Choose $p$ large
enough for some list to have product norm at most $1/2$. Telescoping
on any $a$ and using contraction gives
$$
 \tfrac12\|a\|_*\le\sum_{\ell=1}^p\|(I-R_{X^\ell})a\|_*
          \le\sqrt{p/3}\left(\sum_{\ell=1}^p\|T_{X^\ell}a\|_F^2\right)^{1/2}.
                                                                    \tag{2}
$$
Fix such a list separately for each source, using a common $p$.
These tests use no information about the supplied tables.

For test $\ell$ obtain
$$
 z^\ell=\sum_b L_b(B)\operatorname{vec}X_b^\ell
       =\tfrac12\big(M(X^\ell,B)-M(-X^\ell,B)\big)u
$$
by two applications of the affine result to $B$. Each $z^\ell$ is a
known polynomially bounded integer vector. Suppose we can find
$L_b(B)^\top z^\ell$ for every $b$ together at cost $O(pD)$ in the
two resources. These are exactly $G_b\operatorname{vec}X_b^\ell$ by
orthogonality. Equation (2) determines $G_b$ by linear algebra.

Now use [the low-rank completion in the affine proof](affine-lift.md#extracting-the-bounded-product-directions)
on the known $G_b$ to find $G_b\operatorname{vec}A_b$ with at most
$7D$ scalar reads and products of total order at most $6D$. Choose
any public tuple $A^0$ matching those values by enumeration. Since
$\ker G_b=\ker L_b(B)$, substitution preserves the contribution of
**each** $A_b$. Apply the affine result on $B$ to $M(A^0,B)u$.
It remains to prove the promised computation of the transposes
$L_b(B)^\top z$ for one known $z$.

## Varying all entries of the first tuple

Use the formula for $M(A,B)u$ on formal real first inputs. Take
$p+1$ copies indexed by $0,\ldots,p$. In copy zero use only the
linear part in $A$, on arbitrary matrices $x=(x_b)$. In the other
copies use real matrices $Y_b^\ell$ and multiply the constant part
$v_0(B)$ by $1/\sqrt p$. In formulas write $Y^0=x$. Impose, for
each first source of order $t$,
$$
 \sum_{\ell=0}^p Y^\ell(Y^\ell)^\top
 =\sum_{\ell=0}^p (Y^\ell)^\top Y^\ell=tI,\qquad
 \sum_{\ell=0}^p (Y^\ell_{ij})^2=1\quad\text{for every }i,j .        \tag{3}
$$
The stacked vector has constant squared norm $D\|u\|_2^2$ for every
$B$. Indeed the cross terms between different sources and the
constant part vanish. The three terms of (1) use precisely the
three moments in (3). The stacked outputs need only preserve this
norm, and individual copies may use nonsign matrices.

There is a smooth choice of the other $p$ copies on a small open
box of **independent** $x$ entries. We give details because numerical
sizes will matter. Throughout take
$$
 N=10+D+p+\sum_b t_b^2+\sum_c n_c^2+\|u\|_\infty+\|z\|_\infty
$$
with $t_b,n_c$ the respective source orders, enlarged by an absolute
constant if necessary. It is polynomial in $D$.

On the $p$ copies start at $Y_*^\ell=X^\ell/\sqrt p$. Write $F$ for
the quadratic map taking all the off-diagonal row and column Gram
entries divided by $\sqrt t$ and the individual squared entries,
summed across copies, separately for each source. Use Frobenius
metrics and both halves of symmetric arrays. The diagonal Gram
constraints already follow from the entrywise equations. The
symmetric bilinear form of $F$ has norm at most three by
Cauchy–Schwarz. At $Y_*$ the differential has a right inverse $R$
of norm $O(p)$. Indeed, its adjoint takes symmetric zero-diagonal
$P_0,Q_0$ and arbitrary $g$ to the $p$ copies
$$
           \frac2{\sqrt p}\,T_{X^\ell}(P_0/\sqrt t,Q_0/\sqrt t,g).
$$
Use (2) for the lower bound on this adjoint.

For $|x_{bij}|\le N^{-4}$ solve for $Y=Y_*+J$ by iteration from
zero of
$$
                     J=-R\big(F(x)+F(J)\big).                        \tag{4}
$$
Here $F(x)$ uses just copy zero. On the ball $\|J\|_F\le N^{-4}$
the right side maps into itself and has Lipschitz constant at most
$N^{-2}$ for large $N$, since $\|x\|_F\le \sqrt N N^{-4}$.
Expanding (4) proves (3). The fixed point is smooth by invertibility
of the linearization of (4) in $J$. It and its first derivatives
can be approximated uniformly to $N^{-K}$ for any fixed $K$ by
polynomials of degree bounded in terms of $K$ alone. Indeed the
iterates are polynomials of degree at most $2^j$ at step $j$.
Their value errors contract by $N^{-2}$ and their derivatives stay
bounded by one by the differentiated iteration. A derivative error
at the next step is at most $N^{-2}$ times the previous derivative
error plus $O(p)$ times the previous value error. Thus a constant
number of steps depending on $K$ suffices.

Let $b_*$ be the vector consisting of a leading one and all the
entries of the actual second tuple $B$. The stacked output is
$V(x)b_*$ for a public matrix with $(p+1)D$ rows. In its first
output copy the derivative in the variable $x_{bij}$ gives
exactly the $(i,j)$ coefficient of $L_b(B)$. The norms of $V$ and
each derivative $V_i$ are at most $N^6$, where $i$ now ranges over
the individual variables. For instance, the scalar coefficients
of the original formula are bounded by one by averaging against
the corresponding products of signs on independently signed fixed
source tables. The functions $1$ and the individual cells are
orthonormal there for each tuple. Summing against $u$ and using
the preceding bounds on the copies gives the stated loose bound.
The polynomial approximation property holds for $V$ as well.

## Finding a point where small singular values are harmless

The next argument avoids asking for source products on directions
of unbounded bit length. Put $\tau=N^{-60}$ and
$$
 E=\tau^2(VV^\top+\tau^2 I)^{-1}V,\qquad
 S=\tau^2(VV^\top+\tau^2 I)^{-1},\qquad
 T=\tau^2(V^\top V+\tau^2 I)^{-1}.
$$
Then $\|E\|\le \tau/2$ and
$$
                    \partial_i E=S V_i T-\tau^{-2} E V_i^\top E.    \tag{5}
$$
On some open subbox all the derivative norms in (5) are at most
$N^{14}\tau$. To see this, first use a polynomial approximation
to $V$ and its derivatives with error $N^{-500}$. The corresponding
values of (5) differ by $o(\tau)$, by subtracting the products and
using the inverse-difference identity with inverse norms at most
$\tau^{-2}$. For the polynomial version each entry of $E$ on any
one coordinate line is a rational function of degree $O(N^2)$
without real poles, by the determinant formula. Its total variation
on the interval is $O(N^2\tau)$ by splitting at the zeros of its
derivative, also valid for a constant function. Under the uniform
law on the box each absolute scalar derivative therefore has mean
$O(N^6\tau)$. There are at most $N^4$ such derivatives. Sum their
means and use continuity to get the asserted open set.

At any point there, let $P_s,Q_s$ project onto left and right singular
spaces with singular values below $\kappa=\tau N^{-25}$, including
the respective kernels. On these spaces the filters $S,T$ are at
least $I/2$, and $\|P_s E\|,\|E Q_s\|\le\kappa$. Hence (5) gives
$$
          \|P_s V_i Q_s\|
              \le4\left(N^{14}\tau+N^6(\kappa/\tau)^2\right)
              \le N^{-40}.                                         \tag{6}
$$

## Low-dimensional directions for all the derivatives

Write $G=V^\top V$. By (3) the affine Gram calculation on $B$ gives
a separate constant block and blocks (1) of orders $n=n_c$. At
each point the sum of their ranks is at most $(p+1)D$. We will
choose the point more precisely inside the last open set.

In one block of rank $r$ the diagonal array $g_{ij}$ is of the
form $\alpha_i+\beta_j$ off at most $7r$ cells by the
[affine low-rank completion](affine-lift.md#extracting-the-bounded-product-directions).
Thus at most $28r n^2$ ordered quadruples have
$$
                     g_{ij}-g_{il}-g_{kj}+g_{kl}\ne0 .
$$
Choose a point maximizing the total number of nonzero expressions
over the blocks. In a neighborhood this set is constant, since each
nonzero expression stays nonzero. In each block choose an anchor
$(k,l)$ for which at most $28r$ entries $(i,j)$ give a nonzero
expression, by averaging. Write $F_c$ for these exceptional entries.
On this neighborhood each block is
$$
          G_c=H_c+E_c,\qquad H_c=P_c\otimes I+I\otimes Q_c,            \tag{7}
$$
where $E_c$ is diagonal supported on $F_c$. Here add $g_{il}$ and
$g_{kj}-g_{kl}$ respectively to the old diagonals of $P,Q$. All
entries and first derivatives have polynomial bounds, say $N^{16}$
in operator norm for the factors. Pick a point of this neighborhood
maximizing the sum of the ranks $h_c$ of the $H_c$. Again the ranks
are locally constant, now by the nonzero minors. We have
$$
                 \sum_c (h_c+|F_c|)=O(pD).
$$
The entire choice uses only public data.

For a block with $h=h_c\ge n^2/4$ read the whole second source. In
each remaining block, $P_c$ has an eigenvalue $a$ and $Q_c$ has
eigenvalue $-a$, each of multiplicity at least $n-h/n$. Indeed at
most $h$ pairs of eigenvalues have nonzero sum. Averaging in each
direction gives the two large multiplicities and they must match
since otherwise more than $h$ pairs have nonzero sum. Write $U,W$
for orthonormal bases of the complements of these two eigenspaces,
respectively, with at most $h/n$ columns each. Thus $P_c-aI$ and
$Q_c+aI$ are supported on these spaces.

For each $i$, the compression of $\partial_i H_c$ to $\ker H_c$ is
zero. Indeed in a basis splitting range and kernel at the point, the
upper square block stays invertible nearby and the Schur complement
is zero by constant rank. At the point the off-diagonal blocks vanish,
so the lower square block has zero derivative. This also covers
rank zero by local constancy. In particular the derivative compression
vanishes on $U^\perp\otimes W^\perp$. Applying (7), the compressions
of $\partial_iP_c,\partial_iQ_c$ to the respective complements must
be opposite scalar identities, by comparing entries in orthonormal
bases. Subtract and add the scalar to obtain $D_i,J_i$ with
$$
 \partial_i H_c=D_i\otimes I+I\otimes J_i,\quad
 (I-UU^\top)D_i(I-UU^\top)=0,\quad
 (I-WW^\top)J_i(I-WW^\top)=0.                                      \tag{8}
$$
Both norms are at most $2N^{16}$. The spaces in (8) are shared by
**all** the derivatives.

## Recovering the coefficient products

Extend $z$ by zeros outside copy zero to $\bar z$. Write
$(I-P_s)\bar z=Vw$ with $\|w\|\le\|\bar z\|/\kappa\le N^{88}$.
Reshape the entries of $w$ at second source $c$ as a matrix $Z_c$.
Read the entries of each such source on $F_c$. In addition to the
whole blocks already read, for every other second source $B_c$
request its products in the following directions, acting columnwise,
with $Z=Z_c$.
$$
               U^\top B_c,\qquad B_c W,\qquad
               B_c Z^\top U,\qquad (ZW)^\top B_c.                    \tag{9}
$$
Round every direction to denominator $N^{500}$ and ask for the
integer numerators. The norm bounds make these polynomially bounded.
The sum of the orders over requests is $O(\sum_c h_c)=O(pD)$.

To see why these observations suffice, take any matching second
tuple and write $\Delta$ for its vector minus $b_*$, with leading
coordinate zero, and $X$ for its matrix difference in a block.
We have $\|\Delta\|\le 2\sqrt N$. Every expression in (9) on $X$
has Frobenius norm at most $N^{-490}$ by the rounding error. All
exceptional entries of $X$ vanish. First
$$
              \|V\Delta\|^2=\sum_c\langle X,H_c X\rangle_F
                        \le N^{-460},                               \tag{10}
$$
where $H_c$ acts on vectorized $X$. Use $P_c-aI,Q_c+aI$ and the
first two expressions of (9), with whole blocks contributing zero.
Next, for **every** $i$,
$$
                     |w^\top(\partial_i G)\Delta|\le N^{-360}.        \tag{11}
$$
Indeed the diagonal exceptions still vanish because their locations
were fixed on a neighborhood. The remaining terms are inner products
of $X$ with $D_i Z+Z J_i$. Expand
$D_i=UU^\top D_i+(I-UU^\top)D_i UU^\top$ by (8). The first term uses
$U^\top X$, and the second uses $XZ^\top U$ after cycling the trace.
For $J_i$ the transposed expansion uses $XW$ and $(ZW)^\top X$.
Use the bounds on the factors and $\|w\|$ to get (11).

Now
$$
 \bar z^\top V_i\Delta
   =w^\top(\partial_i G)\Delta-(V_i w)^\top V\Delta
       +(P_s\bar z)^\top V_i\Delta .
$$
The first two terms are small by (10) and (11). In the last term
use (6) on $Q_s\Delta$ and
$\|(I-Q_s)\Delta\|\le\|V\Delta\|/\kappa$ on the rest. In total the
absolute value is below $1/2$. But the first output copy varies
freely, so this is the difference of two **integers**, the desired
coordinate of $L_b(B)^\top z$ and its value on the matching tuple.
They agree exactly. Enumeration supplies all coordinates at once.
This proves the promised transpose computation and the product bound.

All choices of real parameters above prove existence of finite query
lists or trees. A deterministic strategy can search directly over
bounded integer requests and scalar reads, checking the required
equalities over the finite source families. In particular no numerical
oracle for deciding a rank, a derivative or a spectral gap is required.

## Small sources

To discard sources of orders one and two, first fix the opposite
tuple. Take a generic input vector outside all kernels of nonzero
coefficient matrices for individual cells of those sources. Each
represented source then has a nonzero range in the product. Those
ranges are orthogonal by independent row and column signs even at
small orders. Thus at most $D$ small sources are represented.

For a small source represented at some choice of the opposite tuple,
one corresponding scalar coefficient is a nonzero affine function
of that tuple. On independent row and column sign changes of any
fixed templates this is a nonzero multilinear polynomial of degree
at most two, by distinctness of the characters. Its probability
of being nonzero is at least $1/4$, by fixing all variables outside
a maximum-degree monomial and using one successful assignment to
the rest. Thus at most $4D$ small sources on each side can ever
occur. Read them all and substitute their values before starting.

## Using the products

**Grouped inputs.** Suppose public groups partition the columns and have size at most
$K$. For a vector $q$ write $q_g$ for the zero-extended restriction
to group $g$. Suppose each private source on either side occurs in
at most $h$ groups, $1\le h\le D$. Then $h$ applications of the bound
up to a constant suffice to obtain **all** $M(A,B)q_g$ for bounded
integer $q$.

Choose $h$ integer combinations of the $q_g$ whose coefficient matrix
has full column rank on every source's active groups. Such a matrix
exists with polynomially bounded entries by the
[minor test](affine-lift.md#loose-masks-with-small-column-groups).
Run the proof for each combination through the computation of the
first sources' Gram actions. Choose one $A^0$ simultaneously matching
these actions for all combinations, possible since the actual tuple
matches. This preserves the contribution from each first source
separately. For fixed actual $B$, invert the combinations on each
source's active groups to see that substitution preserves the
products for every individual group. After substitution use the
affine proof on the second sources to recover those products.
The same argument allows the bound $h$ on the dimension of the
formal maps for each source as groups vary, retaining the opposite
tuple as formal variables when testing the dimension.

In particular on $m$ real inputs, truncating $D x_i/\|x_i\|_2$
toward zero, using zero for a zero input and choosing one sign per
group by exhaustive search as in the affine proof gives
$$
       \|M(s\odot x_i)\|_\infty
          \le \big(\sqrt{2K\ln(4mD)}+1\big)\|x_i\|_2 .
$$
Each row's squared group contributions on a rounded unit input sum
to at most $K$ by Cauchy–Schwarz, and rounding costs at most one in
$\ell_1$. This uses near-linear source probes in $mD$ when $h$ is
polylogarithmic and bounded source products are cheap.

## Physical access for signed products of cells

Suppose every physical entry is a public sign times one entry from
each tuple, allowing a constant $1$ on either side. The layout is
given and, as before, every choice of the independent source tables
must produce a Hadamard. **Only physical scalar probes of $M$ are
needed** if bounded products on the sources are cheap. More precisely
the construction costs $O(D\log^3(2D))$ physical probes including
setup, plus this same bound on the sum of orders of the source
products, whose scalar probes now each cost $O(1)$ physical probes.
This also applies to the grouped conclusion with the same factor
$O(h)$. We prove this first for source orders at least four.

Form a bipartite graph on the represented source entries, with a
constant vertex on each side. Join the constants by a known edge.
Every physical entry is an edge whose endpoints' product is learned
by reading that entry and removing the public sign. Choosing one
root per component and setting it to $+1$ gives **normalized**
entries $\widehat A,\widehat B$, by multiplication along paths.
Use a constant as root of the component containing the constants.
The normalized tables still give $M$. On each component their
entries differ from the actual ones by a common unknown sign.
They need not themselves satisfy the source promises. We will
answer normalized entry requests cheaply and deal separately with
the possible failures of the source promises.

### A small set of vertices near all the others

Here is the needed refinement of the
[anticommutator argument](affine-lift.md#paying-for-sources-with-missing-entries).
Fix the second tuple momentarily. For a first source write
$C_{ij}$ for the order-$D$ coefficient matrix of entry $(i,j)$ and
$$
 S_{ij}=\begin{pmatrix}0&C_{ij}\\ C_{ij}^\top&0\end{pmatrix},\qquad
 \{U,V\}=UV+VU,\qquad [U,V]=UV-VU .
$$
Distinct sources anticommute, as do entries of the same source
in different rows and different columns. For distinct indices,
$$
 R_{ik}=\{S_{ij},S_{kj}\}\ \text{is independent of }j,\qquad
 T_{jl}=\{S_{ij},S_{il}\}\ \text{is independent of }i .
$$
Every $R_{ik}$ commutes with $S_{am}$ for $a\notin\{i,k\}$ by
using any column other than $m$. Similarly for $T_{jl}$. Also
for $k\ne i,j\ne m$,
$$
        [R_{ik},S_{im}]=[S_{kj},T_{jm}]=U_{km},                      \tag{12}
$$
by expansion, independent of $i,j$ since the two sides omit
different indices. The $R$ commute with the $T$ by expressing
the latter using a row outside the former pair. Hence
$$
       [R_{ik},U_{im}]=[U_{kj},T_{jm}]=W_{km}
$$
is likewise independent of $i,j$.

If some $R_{ik}$ is zero, then $U_{km}=0$ for all $m$, so
$W_{am}=0$ for every $a\ne k$ by using $i=k$ in the last identity
with target $a$. Thus for each $b\ne a$
$$
              [R_{ab},[R_{ab},S_{am}]]=W_{am}=0.
$$
Taking the Frobenius product with $S_{am}$ shows
$[R_{ab},S_{am}]=0$ since $R_{ab}$ is symmetric. There is a choice
of $a\notin\{k,b\}$ for each $b$, so (12) gives $U_{bm}=0$ for
every $b,m$. All anticommutators of distinct generators now commute
with every generator. The same conclusion follows if any $T_{jl}=0$
by transposition of the source indices.

Call a first source exceptional if some $R_{ik}$ or $T_{jl}$ is
identically zero over the second tuple. This includes every source
with an unrepresented entry. All exceptional sources together have
at most $D$ represented entries. Indeed fix any second tuple.
The preceding argument lets us use the joint eigenspace proof in
the affine result on these sources. Their squares and distinct
anticommutators commute with all their generators. On each joint
space a linear combination of the generators squares to a scalar,
so is invertible or zero there. Evaluation on one fixed nonzero
input vector is therefore injective on the restricted span, bounding
its dimension by the output dimension there. If the input part
vanishes the restrictions vanish. Sum over spaces and use disjoint
nonzero supports. For the remaining full sources the sum of orders
is at most $D$ by the affine result. These arguments also apply
with the tuples exchanged.

Label each vertex by its connected component. Consider a pair
$i,k$ of rows of a nonexceptional first source. Some scalar entry
of $R_{ik}$ is a nonzero function of the second tuple. For **each**
$j$ it is a sum of signed products of two second vertices, one
neighbor of $(i,j)$ and one of $(k,j)$. If the constant coefficient
is nonzero after averaging over independent source row and column
signs, each $j$ has a common neighbor for its pair. Their labels
then agree and they are at distance at most two.

Otherwise there is a nonzero sign character coefficient. In all
representations, it uses at least one of at most **two fixed pairs**
of second vertices. For a linear term or a product across distinct
sources the character fixes the pair, using the constant vertex for
the linear term. With four signs on a single source there are just
two opposite-corner pairings. With two row signs on one source
the coefficient has the form
$\sum_l d_l B_c[a,l]B_c[b,l]$. The vector of weights is determined
up to a constant vector, since by column permutations the products
run over balanced signs, whose span is the zero-sum space. Pick
two positions with unequal weights. At least one of these two
positions must have nonzero weight in every representation. Two
column signs work in the same way.

Consequently either the entries in two rows have a common neighbor
in each column, or all vertices of those rows are adjacent to a
fixed set of at most four second vertices. In the latter case
**at most two unordered pairs of labels** occur down the paired
positions, counting a pair of equal labels as an unordered pair.
The transposed statement holds for columns.

Take as centers all entries of one row of each nonexceptional source.
For each other row use the dichotomy with this row. Either all its
vertices are already within distance two of the centers or at most
four new centers cover them. Add all exceptional vertices, do this
on both sides, and include the constants. There are $O(D)$ centers.
Assign each vertex to one within distance two. Adjacent vertices'
centers are joined by a path of length at most five. Connect the
centers in each component using a spanning tree of these links and
probe the paths. This costs $O(D)$ and gives the signs at all centers
relative to the chosen center root. Every normalized entry now
costs at most two additional reads.

### How many normalizations to consider

Read all the exceptional normalized entries. On each remaining full
source, if the labels depend only on row or only on column, the
normalized table is a valid Hadamard by row or column negation.
Otherwise there are at most **nine** labels on the whole source.
Indeed each row can be paired with a different label pattern, so
contains at most four labels. Likewise for columns. Take the union
of the labels in one row and one column as the old labels. Each
other row contains at most one new label. Its comparison with the
chosen row already uses an old pair on the chosen column, leaving
only one unordered pair available for any new label. The same
holds in each column. If two different new labels occurred, their
two rows would use three pairs, the old pair on the chosen column
and a different pair at each of the columns with the two new labels.
This proves the assertion.

Thus in each source still in question there are at most $2^9$
patterns of signs taking the normalized table to a possible actual
Hadamard. We can consider them separately **per source**. Simulate
a source product tree on a candidate by multiplying each normalized
reply by the proposed sign. Discard the candidate whenever no valid
source table fits the cumulative local transcript, including all
earlier product trees and splits on its branch. Otherwise every answer
of the tree holds for all such valid extensions, even if the
candidate ultimately proves false. At least the true pattern always
survives. No search over a joint tuple of these patterns will be
charged to probes.

### Computing the contributions in normalized coordinates

We need two operations. Each returns the contribution from **each**
second source separately, with constants given by the public formula.

1. For arbitrary polynomially bounded integer first matrices $X_b$,
   find $M(X,\widehat B)u$, allowing formal substitution even when
   $X_b$ is not a source table.
2. Find all $L_b(\widehat B)^\top z$ for a known polynomially bounded
   integer $z$, with $L_b$ formed using $u$.

For one second source $c$ write $L_{b,c}$ for the part linear in that
source. Only these linear parts need to be computed from hidden
signs. Exceptional second sources can be evaluated directly from
their already known represented entries. For the others, first
consider a proposed **valid** source table as input to the product
trees. We temporarily work in its actual signs.

Operation 2 on that source is exactly the derivative computation
above. In (9) keep only its queries, since a difference $\Delta$
in the proof can be supported on that one source. Thus the cost is
$O(h_c+|F_c|)$, with the notation of (7). Operation 1 for its part
linear in $X$ is even simpler. In copy zero take $x=N^{-10}X$,
enlarging $N$ to bound the entries of $X$. Use the other copies
from (4) so that (3) still holds. Use (7) at this single point
with anchors by the same averaging. The first two products in (9)
and the exceptional reads give (10), more than sufficient to fix
the integer output of copy zero after multiplying by $N^{10}$.
For the constant part in $X$ average the products at one fixed
Hadamard tuple and its simultaneous negative using the affine
calculation. This also gives the term from each source separately.

Importantly, the $u$ and $z$ in these operations can be **different
for each second source** at the same overall cost $O(pD)$, with
common $X$ in operation 1. For the stacked construction write
$V_c(x;u)$ for the columns for source $c$. For any common point $x$,
$$
              \sum_c \max_u\operatorname{rank}V_c(x;u)\le (p+1)D .
                                                                    \tag{13}
$$
Indeed the ranks are maximized simultaneously at a generic real
$u$, by nonzero minors of matrices linear in $u$. The starred
constant coordinate is immaterial. For operation 2 choose a common
point in (5)–(6) for all the required vectors $u_c$. This costs
at most another factor $N$ in the sum of means in that proof,
within its stated slack. Choose the neighborhood and ranks in (7)
just for the blocks indexed by $c$ at their respective $u_c$.
Bound (13) applies at both choices of point. In applying
(10)–(11) for source $c$ use the full $V(x;u_c)$ with a difference
supported on $c$. No other blocks need to be queried. The same
generic maximum argument applies to the affine calculation for
the constant part.

We next translate these operations to normalized coordinates.
In operation 2 each desired coordinate uses a fixed first entry.
All second entries in that coordinate have its component label.
Thus a candidate's reported contribution just needs multiplication
by its proposed sign for that label. In operation 1 separate the
at most nine labels of each uncertain second source. Give all
labels distinct positive integer indices $\lambda$ of polynomial
size. For $k=0,\ldots,8$ multiply every first entry of $X$ by its
label index to the power $k$. Compute the parts linear in $X$ as
above. For each second source, these are combinations of its
label contributions with coefficients $\lambda^k$. The Vandermonde
matrix gives the contributions separately, so we can apply the
candidate's signs. Terms constant in $X$ use only the fixed
constant component. Sources known to be valid in normalized
coordinates need just the original operation. All the tests on
$X$ are common across sources.

When two surviving candidates give different normalized answers
for a source, pick one differing scalar answer. In operation 1
this fixes a physical output row. Split $u$ into its restrictions
to two halves of its positions. Obtain the normalized contributions
for each half by the same procedure. If both candidates survive,
at least one half must still differ, by additivity on their
respective sets of valid completions. Keep such a half and
continue to a singleton. In operation 2 also split $z$ to a
singleton in the same fashion. The resulting term concerns
at most one physical cell. It is zero or a known multiple of a
single normalized second sign. Reading that sign eliminates at
least one candidate. In this procedure a discarded candidate
already counts as progress. Never discard a candidate just
because the true normalization is unknown.

Do the splits in parallel across sources. They can concern
different halves and different output coordinates by (13).
There are at most a constant number of eliminations per source,
with $O(\log(2D))$ steps per elimination. This proves both
operations for $O(pD\log(2D))$ in the two resources.

### Determining the product on the physical table

For each represented first entry, normalization on the second side
multiplies **its entire coefficient** by the sign on its label.
Hence for some diagonal sign matrices $\Sigma_b$ on vectorized
entries we have
$$
 L_b(\widehat B)=L_b(B)\Sigma_b,\qquad
 \widehat G_b=L_b(\widehat B)^\top L_b(\widehat B)
                  =\Sigma_b G_b\Sigma_b .
$$
Cross-source ranges remain orthogonal. For nonexceptional first
sources, operations 1 and 2 together apply all $\widehat G_b$ to
arbitrary public matrices $X_b$ simultaneously. Use the linear
part of operation 1 for $z$ and then operation 2. Take $X_b=0$
on exceptional sources. In particular $z$ is integral by the
signed product formula.

If the label signs amount to row or column signs, $\widehat G_b$
itself has form (1). Otherwise for each of the at most $2^9$
possibilities $\Sigma$ test the operator
$\Sigma\widehat G_b\Sigma$ on the $p$ matrices of (2), using
the sign modifications on the input and output. A possible
operator of form (1) is uniquely determined. Discard any
inconsistent test results. Transform each proposal back to the
normalized coordinates. If two proposals for $\widehat G_b$
differ, apply the actual operator to a coordinate where they
differ and eliminate at least one. These tests again run
simultaneously over first sources with at most $O(p)$ operations.

To compute $\widehat G_b\operatorname{vec}\widehat A_b$ run the
affine product calculation for each remaining candidate using
$\Sigma\widehat G_b\Sigma$ on the candidate signs of the input
table. Transform the answer back by $\Sigma$. This costs $O(D)$
in the two resources since the ranks are unchanged by conjugation
and sum to at most $D$. For a disagreement in position $(i,j)$
read the $i$-th row and $j$-th column of the normalized first
source. That is enough to evaluate the true coordinate directly.
Indeed every proposal uses just these positions by (1), even
after diagonal sign conjugation. Thus each disagreement costs
$O(t_b)$ and eliminates a candidate, with $O(D)$ total reads.
Sources valid in their normalized coordinates again use just
one candidate.

Choose any formal first sign tuple matching the recovered actions
and the already read exceptional entries. The actual normalized
tuple is one such choice. The kernel identity shows that every
choice gives the correct contribution for each first source.
Apply operation 1 at this choice for the final product. Counting
the $O(p)$ pairs of operations proves the physical probe bound.
For grouped products require the same substitution for all $h$
combinations as before. Operation 1 at that substitution gives
the separate contributions on the second side as required.

### Physical inputs with small source orders

Count sources of orders one and two on either side as exceptional
from the start. Their represented vertices cost $O(D)$ by the
[small-source argument](#small-sources). The sign character
comparison on the other side still works. At order two it
allows both opposite-corner pairings. Use the two operations
only for contributions from second sources of order at least
four, since smaller normalized sources have already been read.
Fix arbitrary public Hadamards at all small sources in the formula
when taking coefficients involving one large source on each side.
Those coefficients are independent of the small sources by
separate affinity. This handles all the derivatives needed for
the nonexceptional first sources.

In operation 1 the constant in $X$ is still given by averaging
at two opposite first tuples. To handle the linear terms in the
small first sources for arbitrary $X$, use signed bit planes.
In one plane isolate one location in each small matrix together.
For a nonzero requested sign at $(i,j)$ take a Hadamard $J$
with that sign there and use
$$
       (J-J^{r_i}-J^{c_j}+J^{r_i,c_j})/4 ,
$$
where the superscripts negate the indicated row and column.
This has just the requested entry. For an absent position or
a zero use the same table in all four terms. Keep the other first
sources fixed. By linearity, at most four such lists per plane
recover the desired contributions using the affine calculation
on the second sources. This costs $O(D\log(2D))$ including all
bit planes, within $O(pD)$ by taking $p$ at least $\log(2D)$.
The generic rank argument still allows different $u$ per second
source. This proves the same bound for arbitrary source orders.

**Example and boundary.** For the
[two-stage grid](../h-geometry/blocks.md)
$M[(a,y),(b,j)]=P_y[a,b]Q_b[y,j]$, each $(y,b)$ gives a complete
bipartite component. Its negation changes one column of $P_y$
and one row of $Q_b$. Choosing $P_y[0,b]$ positive reads
$Q_b[y,j]$ from physical row $(0,y)$, then $P_y[a,b]$ from one
more physical entry divided by that recovered sign. This is
also covered by [route recovery](../h-geometry/routes.md) when
the stages are given. In general the graph can have unknown
component signs and the proof never needs to choose a common
valid realization of them.

The graph proof uses a single signed product at each physical
position. For instance $(ab+ab'+a'b-a'b')/2$ is a sign whenever
$a,a',b,b'$ are signs and is separately affine, yet a read of it
does not directly give any fixed pair product. Using that sign
to multiply a public Hadamard is a valid construction in the
source model. Also, with a single unrestricted source $M=A$
the group argument can require $h$ equal to the number of
nonempty groups. The layout in the proof is public. How much
of it can be discovered cheaply on a raw supplied table?
