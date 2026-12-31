# Common moments of every fixed order on an error-free first call

Fix the [flat initial packet call](marginals.md#the-physical-request), including
its public layout and bin. For each fixed positive integer $K$, at every
sufficiently large dyadic order $d$, the following holds simultaneously for
all supplied tables on which this call is promised.

**There are distributions on legal replies, using zero extra errors, with
the same joint moments of all physical bits through degree $K$.** Every
outcome has a single exact boxed witness. In fact we can make the test
rows independent of each other and of the public measurements in moments
with up to $K$ distinct test rows and up to $K$ public bits.

Thus a threshold of a real polynomial of any fixed degree, with a fixed
tie rule, cannot force opposite decisions for two such tables. Its
expectations would agree, whereas one of the two finite reply sets would
lie strictly on its assigned side. Coefficients can depend on a common
transcript of earlier raw reads. The result leaves unrestricted decoding,
later calls and [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
open. The laws can depend on the supplied table and the proof makes no
claim about the cost of finding them.

The [quadratic](quadratic.md) and [cubic](cubic.md) constructions move a
projection to an independent copy. At higher orders there are additional
terms, starting with two tests coupled to two public pairs. We give each
connected term a correction using randomness **inside the legal gray
bands**. Orthogonality makes overlaps between these corrections small in
sum of squares. A second set of gray-band draws then gives an exact
correction by changing probabilities of whole outcomes.

Throughout, $\widetilde O$ hides fixed powers of $\log d$ and constants
that may depend on $K$ and the public parameter exponents. Write
$d^{-\omega(1)}$ for a quantity smaller than every fixed inverse power of
$d$. All asymptotic estimates are uniform in the supplied table.

## Bounded inputs and sparse public functions

Use the [physical registers and scaling](marginals.md#the-physical-request).
Put
$$
 a^2=s_0/(MW_N),\qquad H=A\operatorname{diag}(\sigma)/\sqrt d,\qquad
 v=\sqrt 2\,a X,\qquad Y=HX.
$$
The free vector is zero. Set $D=100(K+1)^2$, $U=\sqrt{D\ln d}$ and
$J=100D(K+1)^2$. The $X_j$ are independent draws from a fixed symmetric
finite law matching the standard normal through degree $2J+1$. For
completeness, use the roots of the monic degree-$(J+1)$ normal orthogonal
polynomial. These are simple and real, since otherwise multiplication
by the product of its real sign-changing factors would contradict
orthogonality to lower degrees. Integrate the Lagrange basis at those
nodes to obtain weights. Division by the polynomial gives exactness
through degree $2J+1$, and integrating squares of Lagrange functions
shows positivity. Symmetry follows by reflection.

Since $\max(1,|f|)a\le5/\sqrt{W_N}$ on every promised bin, the input
and residual fit their boxes on every draw eventually. If
$\|X\|^2\ge d/2$, the packet copies alone give the required $S/W_N$.
This fails with exponentially small probability by boundedness. The
test values are $\sqrt 2\,a\beta\sqrt d\,Y_i$. They fit their boxes on
$\max_i |Y_i|\le 2U$ since $\beta\sqrt d\le1$ and $aU=o(1)$.

Clear the tiny internal registers and use the forced-set threshold
$2\tau$ on every other public bit. Each such bit depends on one input
or on two adjacent inputs of a graph $G$ of polylogarithmic maximum
degree, after identifying repetitions. It is even under simultaneous
negation of those inputs. This includes the scale and edge registers
and all their physical copies and halvings.

Use the product orthonormal basis $\chi_\alpha(X)$ formed from the
one-site orthonormal polynomials of degrees $0,\ldots,J$. They have the
parities of their degrees. Let $\mathcal P_s$ be the span of basis
elements supported on a union of at most $s$ edges or single vertices
of $G$, with even sum of degrees on each connected component of the
chosen union. Include the constant. Products of $s$ public bits lie
in $\mathcal P_s$, and $\mathcal P_s\mathcal P_t\subseteq\mathcal P_{s+t}$
by taking unions and using parity. Write $\Pi_s$ for orthogonal projection
onto this span. Its dimension is $\widetilde O(d^s)$.

We use two elementary moment bounds. For any fixed $r,s$ and
$P\in\mathcal P_s$,
$$
                  \|P\|_{2r}\le O_{r,s}(1)\|P\|_2 .
$$
More generally a multilinear sum of products of at most $s$ bounded
centered one-site functions, at most one per site per product, has
$2r$-norm bounded by $\widetilde O_{r,s}(1)$ times the Euclidean norm
of its coefficients if each site is independent and has at most
polylogarithmically many functions of polylogarithmic peak. Index
coefficients by sets of sites with function labels. Indeed
$\|u+V\|_{2r}^2\le u^2+C_r\|V\|_{2r}^2$ for constant $u$ and centered
$V$, by expanding the even power and bounding all terms from order
two up. Apply this on one site at a time. Bound the norm of its
nonconstant part by Cauchy–Schwarz over the labels, then use the
triangle inequality in $L^r$ on the resulting sum of squares.
Each coefficient incurs the one-site factor only on its occupied
sites. For the first bound the alphabet is fixed and the coefficient
norm equals $\|P\|_2$. We will also apply the second bound conditionally,
then use the first bound on the coefficient functions of $X$.

## Two independent draws in the gray band

At test halving depth $l$ put $t_l=2^l\tau/(\sqrt 2\,a\beta\sqrt d)$.
Keep the depths with $t_l\le U$, and clear all deeper bits. On
$\max_i|Y_i|\le2U$ the latter rule is legal. There are $O(\log d)$
depths and $1/t_0$ is polylogarithmic.

Let $\phi_l(y)$ be zero for $|y|\le t_l$, one for $|y|\ge2t_l$, and
in between the normalized integral of $z^{4J}(1-z)^{4J}$ from zero to
$|y|/t_l-1$. With $Z$ standard normal define
$$
 \begin{aligned}
 w_l&=e^{-t_l^2/2},&
 \mu_l&=\mathbb E\phi_l(Z),&
 f_l(y)&=(\phi_l(y)-\mu_l)/w_l,\\
 \lambda_l&=\mathbb E[\phi_l(Z)(1-\phi_l(Z))]/w_l,&
 h_l(y)&=\phi_l(y)(1-\phi_l(y))/(w_l\lambda_l).
 \end{aligned}
$$
Thus $\mathbb E f_l(Z)=0$ and $\mathbb E h_l(Z)=1$. Both $\lambda_l$
and its reciprocal are polylogarithmically bounded. For $t_l\le1$
integrate on $[1.2t_l,1.4t_l]$ for the lower bound. For $t_l\ge1$
use $[t_l+1/(4t_l),t_l+1/(2t_l)]$, where the density is at least a
constant times $w_l$ and the transition is bounded below by a fixed
inverse power of $t_l$. The upper bound uses the normal tail.

Given $X$, make two independent prefix draws per row, independently
across rows. In draw $b=0,1$, the bit $B^b_{il}$ has mean $\phi_l(Y_i)$.
Only one depth can be genuinely random, since the open gray intervals
are disjoint. Set
$$
 \eta^b_{il}=B^b_{il}-\phi_l(Y_i),\qquad
 \xi^b_{il}=3\eta^b_{il}/\lambda_l .
$$
The $\xi^b$ are centered conditionally on $X$ and have polylogarithmic
peak. In particular
$$
   \mathbb E[\xi^b_{il}\eta^b_{ij}/(3w_j)\mid X]
                         =1_{l=j} h_l(Y_i).                     \tag{1}
$$

We will specify small shifts $C_{il}$ using only $X$, an independent
copy $X'$ of $X$, independent row colors and the first draws $B^0$.
On each row, independently given these data and both draws, choose
one of three rules with equal probabilities. Use $B^0$, use $B^1$,
or use a fresh prefix with set probabilities
$$
       \phi_l(Y_i)+3\phi_l(Y_i)(1-\phi_l(Y_i)) C_{il}/\lambda_l .
$$
If $3|C_{il}|\le\lambda_l$ these are probabilities in $[0,1]$, unchanged
outside the gray band. All copies use the same prefix. For a final
bit $b_{il}$ let $Z_{il}=(b_{il}-\mu_l)/w_l$. Its formal conditional
mean, before checking the bounds, is
$$
 F_{il}= f_l(Y_i)+(\eta^0_{il}+\eta^1_{il})/(3w_l)
                  +h_l(Y_i) C_{il}.                             \tag{2}
$$
We multiply these formal means only on distinct rows.

## The shifts from connected Gaussian terms

A public quadratic label $e=(u,v)$ is an unordered pair at graph
distance at most $2K$, allowing $u=v$. Put
$$
 W_e(X)=
 \begin{cases}X_uX_v&u\ne v,\\ (X_u^2-1)/\sqrt2&u=v,\end{cases}
 \qquad b_e=
 \begin{cases}1&u\ne v,\\1/\sqrt2&u=v.\end{cases}
$$
There are $\widetilde O(d)$ such labels and any vertex occurs in
only polylogarithmically many. For a set $E$ of labels with disjoint
supports write $W_E=\prod_{e\in E}W_e$.

Let $T$ be a set of $b$ distinct rows, each carrying a depth $l_i$,
and let $|E|=b$. Give each label $e$ two distinguishable places, for
$u$ and $v$ respectively, even if they coincide. Assign each place
to a row of $T$, using every row twice. Write $i(e,p)$ for the row
assigned to place $p$ of $e$ and $u(e,p)$ for its vertex. Define
$$
 \mathcal C(T,E)=
 \left(\prod_{i\in T}\mathbb E f_{l_i}''(Z)\right)
 \left(\prod_{e\in E} b_e\right)
 \sum_{\text{connected assignments}}
                   \prod_{e,p} H_{i(e,p),u(e,p)} .                 \tag{3}
$$
Connected means that the resulting bipartite multigraph on rows
and labels is connected. It is a cycle, a double edge for $b=1$.
Every entry is $\widetilde O(d^{-b})$ since the derivatives have
polylogarithmic normal integrals in absolute value. Indeed all
derivatives through order $J$ of $\phi_l$ are polylogarithmically
bounded and vanish below $t_l$, so the normal tail pays for $1/w_l$.

Use the double edges for
$$
      Q_{il}(X)=\sum_e\mathcal C(\{(i,l)\},\{e\}) W_e(X).
$$
Independently color every row a receiver or a donor with equal
probabilities. Write $\mathcal R,\mathcal D$ for the two sets. Take
$$
 \begin{aligned}
 \Gamma_{il}
  &=-\sum_{b=2}^K\frac{2^b}{b}
     \sum_{\substack{T\ni(i,l),\ |T|=b\\ |E|=b}}
     1_{\{i\in\mathcal R,\ T\setminus i\subseteq\mathcal D\}}
     \mathcal C(T,E)\,W_E(X)
                       \prod_{j\in T\setminus i}\xi^0_{j,l_j},\\
 C_{il}&=-Q_{il}(X)+Q_{il}(X')+\Gamma_{il}.
 \end{aligned}                                                   \tag{4}
$$
In sums over $T$ include all depth labels on the other rows. The
summations over $E$ use disjoint supports. The color indicator
concerns only row indices.

For any fixed $r$, $\|C_{il}\|_{2r}=\widetilde O_r(d^{-1/2})$.
For $Q$ this follows by orthonormality and the public moment bound.
For the $b$th sum of $\Gamma$, condition on $X$ and the colors and
apply the one-site bound to the independent donor draws. Take the
remaining norm over $X$ using the triangle inequality on squares and
the public moment bound, or the same bound for products on at most
$2K$ sites. Different pairings in $W_E$ can give the same product
basis element, with multiplicity bounded in terms of $K$ alone.
There are $\widetilde O(d^{b-1+b})$ choices with row $i$ fixed, each
coefficient of size $\widetilde O(d^{-b})$. This gives the claimed
norm. Consequently all shifts obey $3|C_{il}|\le\lambda_l$ except
with probability $d^{-\omega(1)}$, by allowing arbitrarily large
fixed $r$.

## The sum of squared residuals

For a fixed set $V$ of distinct rows with depths, put
$h_V=\prod_{i\in V} h_{l_i}(Y_i)$. For a disjoint set $T$ of $t$
distinct labeled rows write
$$
 M_{V,T}(X)=
      \mathbb E\left[h_V\prod_{i\in T}F_{i,l_i}\ \middle|\ X\right].
$$
We claim, uniformly for $|V|+t\le K$,
$$
 \sum_{\substack{|T|=t\\T\cap V=\varnothing}}
   \left\|\Pi_{2K}\big(M_{V,T}-1_{t=0}\big)\right\|_2^2
                                      =\widetilde O(d^{-1}).       \tag{5}
$$
The sum includes all depths on $T$. We prove this estimate before
using it to make the moments exact.

### A local expansion

Let $L(X)$ be any bounded function of a bounded number of input sites
$S$, with bounds depending only on the fixed parameters. For a product
$g$ of the smooth row functions below, on a list $I$ of distinct rows,
use $|I|\le(K+1)^2$. This allows the tested rows and every donor
place in the expansion of (5). Write $v_j=(H_{ij})_{i\in I}$,
let $Z_I$ be independent standard
normals and let $\mathrm{He}_a$ denote the product of the unnormalized
probabilists' Hermite polynomials. Then
$$
 \mathbb E[L(X)g(Y_I)]
 =\sum_{|a|\le J}
     \frac{\mathbb E[L(X)\mathrm{He}_a(X_S)]}{a!}\,
     \mathbb E\left[\left(\prod_{j\in S}D_{v_j}^{a_j}\right)
                    g(Z_I)\right]+O(d^{-D}).                    \tag{6}
$$
Here $a$ ranges over multi-indices on $S$, $|a|$ is total degree,
and $D_v$ denotes directional differentiation.

To see this, replace the coordinates outside $S$ one at a time by
standard normals. Taylor expansion through degree $J$ cancels the
matched moments. On $S$ use the signed normal density relative to
independent normals given by
$$
       \sum_{|a|\le J}
       \mathbb E[L(X)\mathrm{He}_a(X_S)]\,\mathrm{He}_a(x_S)/a! .
$$
This matches all weighted moments through degree $J$ by orthogonality
and the fact that the Hermites span those polynomials. Expand jointly
in the increments at these sites about their omission. Each Taylor
remainder is bounded by $\widetilde O(d^{-(J+1)/2})$ times a bound
on the partial derivatives of order $J+1$, using bounded moments
also under the absolute signed density. There are at most $d+1$
replacements. Now use Gaussian integration by parts on the Hermites.
The full normal image has independent coordinates by orthogonality
of $H$, proving (6).

For clarity, the row factors in (6) are $f_l,h_l$ and conditional
moments of the coin factors in (2) and (4). Products at a row have
at most one divisor $w_l$ from a queried row or from $V$. Coin
moments are polynomials in the corresponding $\phi_l$, with factors
of $1/\lambda_l$ allowed. Different nonconstant $\eta$ depths on
one row have zero product. Factors with $1/w_l$ are constant terms
of size $\widetilde O(1)$ or are supported on $|y|\ge t_l$ before
division, with polylogarithmic derivative bounds before division.
This follows directly from $\eta=B-\phi$ and $\mu_l\le 2w_l$.
All resulting row functions are even. Their derivatives up through
order $J$ have polylogarithmic integrals in absolute value against
the normal law. Since $w_l\ge d^{-D/2}$, a crude joint derivative
bound $\widetilde O(d^{D(K+1)^2})$ suffices in the remainder above
with the chosen $J$.

Suppose $L$ is a product on disjoint groups of sites, each factor
even under simultaneous negation on its group. If $m$ groups have
mean zero, each requires at least two derivatives in (6). If $n$
row factors have mean zero under a standard normal, each of these
also requires at least two derivatives, by evenness and independence
at $Z_I$. Thus for $\max(m,n)<D$ the bound is
$\widetilde O(d^{-\max(m,n)})$. Here at most $2K$ external
public groups and $K^2$ internal labels can occur, and the number
of rows is also smaller than $D$. For
$m=n$ the term of order $d^{-m}$ uses exactly two derivatives per
such group and row. All other factors contribute just their means.
When the centered groups are individual public basis elements of
positive even total degree, only quadratic ones can contribute at
this order. For $X_uX_v$ the Hermite coefficient in (6) is one,
and for $(X_u^2-1)/\sqrt 2$ it is $1/\sqrt 2$ after dividing by $2!$.
If the centered rows are $f_l$, expanding the directional derivatives
gives exactly the assignments in (3), now allowing disconnected
assignments. Their sum is the sum over partitions into connected
cycles of the products of the corresponding $\mathcal C$.

### Counting the terms that can survive

Fix one coefficient of $\Pi_{2K} M_{V,T}$ at a public basis element
$\chi_\alpha$. Partition its occupied sites into connected components
in the graph joining vertices at $G$-distance at most
$R=100(K+1)^4$. Call these $c$ **external public labels**, with
their polynomial degrees included. Each has even total degree
because the witnessing union for $\mathcal P_{2K}$ has at most
$2K$ edges. If such a label has total degree two, its two odd
sites, if present, have distance at most $2K$ in that union. It
therefore occurs among the $W_e$. There are $\widetilde O(d^c)$
possible external lists for fixed $c$, since each component has
bounded size and the enlarged graph still has polylogarithmic
degree.

Expand (2) and (4) at the $t$ tested rows. The following bookkeeping
retains the size needed after summing squares over all rows and
external labels.

* Choose $p$ factors $\Gamma$, with the sum of their arities $b$
  equal to $B$. They supply $B-p$ donor places. Let $e$ be the
  number of distinct donors in the tested rows and $a$ the number
  of distinct donors outside them. A donor outside the tested
  rows appearing only once averages to zero even given $X$. A
  tested donor cannot be a receiver factor by the colors. Hence
  $\delta_1=B-p-e-2a\ge0$. There are $\widetilde O(d^a)$ choices
  of the free donors. If any belong to $V$, this bound saves
  another factor $d$.
* Among the other $n=t-p-e$ tested rows choose $q$ of the terms
  $\pm Q$. The remaining $n-q$ rows give centered $f_l$ after
  coin averaging. Among the $e$ tested donors let $q'$ use a
  term $\pm Q$ as well. This requires repeated use of that donor
  since one coin factor averages to zero. For the estimate we
  may count all donor row functions after averaging as uncentered.
  Whenever a tested donor occurs just once, (1) gives exactly
  the matching-depth condition and $h_l$ at that row.
* There are $m=B+q+q'$ internal public labels, from $X$ or $X'$.
  Together with the external labels, group them by overlap of
  their supports, separately on the two input copies. No group
  can meet two external labels, since a chain of $m$ internal
  labels spans at most $2Km<R$ in $G$. Let $z$ external labels
  stand alone. Let $r$ groups be free of external labels, and
  let $s$ of these be singletons. Then
  $\delta_2=m-(c-z)-2r+s\ge0$. The free groups have
  $\widetilde O(d^r)$ choices by starting at one site per group
  and following boundedly many overlaps. Groups meeting an
  external label have only polylogarithmically many choices.

All classification patterns here number $\widetilde O(1)$, including
the depth choices. A singleton on $X'$ gives zero. On $X$ at least
$s+z$ isolated public factors are centered. By (6), summing absolute
values for a fixed pattern costs at most
$$
 \widetilde O\left(
 d^{-B-q-q'+a+r-\max(n-q,s+z)}\right).
$$
Indeed each $\Gamma$ costs $d^{-b}$, each $Q$ costs $d^{-1}$ up
to log powers, and the other factors have the row bounds used
in (6). Twice the decay exponent equals
$$
 t+c+\delta_1+\delta_2+q'+|n-q-(s+z)| .
$$
Any positive excess over $t+c$ gives total squared norm
$\widetilde O(d^{-1})$, since there are only $\widetilde O(d^{t+c})$
external choices. This also disposes of collisions of free donors
with $V$.

At equality, tested donors occur once and free donors twice.
Each nonsingleton public group is a pair, whose labels must be
identical by orthonormality to contribute its mean. Each public
singleton must be quadratic for the leading term in (6), which
is a sum of cycles. The higher derivative terms are smaller by
at least $d^{-1/2}$ in the same accounting. The factors $h_l$
at the queried receivers, the tested donors, the $Q$ rows and
the rows of $V$ all give mean one. A free pair of donor places
contributes the normal average of its conditional coin moment,
zero for unequal depths and polylogarithmically bounded otherwise.

### Connected cycles with a summed index

The leading terms can thus be written as products of arrays, with
some indices shared by two arrays and summed. We describe the
indices explicitly to justify the norm estimate.

* A cycle from (6) has its test rows external. Its public places
  are either external or singleton internal labels supplied by a
  $Q$ or $\Gamma$.
* A term $\pm Q$ is a double edge with its row external. Its
  public label is either external, paired with another internal
  label, or a singleton used in (6). On $X'$ it can only be paired
  with another $Q$ on $X'$.
* A $\Gamma$ contributes a cycle with one external receiver row.
  Its other rows are tested donors or free pairs of donor places.
  Its public labels are external, paired with other internal
  labels, or singletons used in (6).

Thus each summed index joins two different arrays. Within one
$\Gamma$ the public supports are disjoint and the donors distinct,
so no index joins an array to itself. Every array retains at least
one external row. We may sum the free indices independently, ignoring
accidental additional coincidences and support overlaps. For fixed
external data this introduces an error smaller by a factor $d$ up
to log powers in the preceding absolute count. Indeed fixing a
free index to a bounded list of rows or to labels meeting one
other support leaves only polylogarithmically many choices in
place of $\widetilde O(d)$. To implement this extension, use
ordered slots divided by the appropriate factorials for unordered
sets, and the products in (3) on all slots. Color probabilities,
coin factors and assignment multiplicities are fixed for each
pattern and choice of depths. Restrictions on the external lists
alone can be applied after the sums.

The array of a cycle of arity $b$ has Frobenius norm
$\widetilde O(1)$ by its entry bound and the $\widetilde O(d^{2b})$
entries. For $b\ge2$, any division of its $2b$ indices into two
nonempty sets makes a matrix of operator norm
$\widetilde O(d^{-1/2})$. To prove this, consider one connected
assignment in (3). Some factor $H_{i,u(e,p)}$ crosses the division.
Fix all indices except the row $i$ and public label $e$ of that
factor. The cycle is simple, so no other factor joins those two
indices. This block is a submatrix of $H$ with at most
polylogarithmically many repeats per column, multiplied by row
and column factors of combined peak $\widetilde O(d^{-(2b-1)/2})$.
Its operator norm has this same bound by orthogonality. There are
$\widetilde O(d^{2b-2})$ blocks. The square root of the sum of
their squared operator norms bounds the full operator norm by
Cauchy–Schwarz, as desired.

Consequently any term with a summed index on a cycle of arity at
least two has Frobenius norm $\widetilde O(d^{-1/2})$ in the
external data. First combine all the other arrays, keeping the
indices going to that cycle open. Their Frobenius norm is at
most the product of their Frobenius norms, by successively
multiplying two arrays and summing all indices they share,
using the matrix product bound at each step. There are no
self-pairings. Now apply the operator bound for the chosen cycle
with its summed indices on one side and its external indices on
the other. Free donor weights can go on either endpoint as
bounded diagonal factors. This proves the required gain even
if several indices connect the same two arrays.

### Cancellation of the remaining terms

Only isolated larger cycles and double edges remain. Their
contributions cancel component by component.

* On one external row and one external public label the double
  edge from (6) cancels $-Q(X)$.
* On two external rows with one summed public label, the pair
  of $-Q(X)$ terms and the pair of $+Q(X')$ terms each give
  the same sum of products of two double-edge coefficients.
  Using one $-Q(X)$ with one double edge from (6) gives the
  negative of that sum in each of two orders. Two double edges
  from (6) cannot share a public singleton.
* On an isolated cycle with $b\ge2$ external rows and $b$
  external quadratic labels, (6) gives $\mathcal C(T_0,E_0)$
  on those indices. The corresponding $\Gamma$ can have any
  of its $b$ rows as receiver. Each choice contributes
  $-\mathcal C(T_0,E_0)/b$ by (1) and the color probability
  $2^{-b}$.

Indeed for any partition of the external rows and labels into
these components the choices just listed are independent in the
expanded sum. The colors involve disjoint rows, and free index
restrictions have already been removed. In particular no estimate
on the operator norm of a double edge is needed. If $t>0$ some
component occurs, so the surviving sum vanishes. For $t=0$ only
the constant at the empty public label survives, since $h_V$
has leading mean one. This proves (5).

## Exact correction by the second draws

Index two vectors by $\chi_\alpha\in\mathcal P_K$ in the product
basis and by all labeled sets $T$ of up to $K$ distinct rows,
including the empty set. Use the observables and density functions
$$
 O_{\alpha,T}=\chi_\alpha(X)\prod_{i\in T} Z_{i,l_i},\qquad
 L_{\alpha,T}=\chi_\alpha(X)\prod_{i\in T}\xi^1_{i,l_i}.
$$
Write $e_0$ for the unit vector at the constant position. Our
target is $\mathbb E O=e_0$. Let $\widehat O$ denote the formal
conditional means, replacing $Z_{il}$ by $F_{il}$. We first show
$$
         \left\|\mathbb E[\widehat O L^\top]-I\right\|_{\rm op}
                                  =\widetilde O(d^{-1/2}).        \tag{7}
$$

Fix the set $V$ of rows in a column of this matrix. Its second
draws are conditionally centered and occur in (2) only at their
own rows. Thus the output set must contain $V$ with the same
depths, by (1). For an input polynomial $P\in\mathcal P_K$ on
this column block, the output on $V\cup T$, subtracting the
identity, is the coefficient vector of
$$
             \Pi_K\big(P(M_{V,T}-1_{T=\varnothing})\big).
$$
Indeed at each row of $V$ the only contributing term of (2)
is the second draw and it averages against $\xi^1$ to $h_l$.
For any function $M$ on the inputs,
$$
       \|\Pi_K(PM)\|_2\le O_K(1)\|P\|_2\|\Pi_{2K}M\|_2 .
$$
Test against an arbitrary unit $P'\in\mathcal P_K$ and use
$PP'\in\mathcal P_{2K}$ and the fourth moment bound on both.
Now (5) bounds the squared output norm summed over $T$ for this
$V$. Each output block receives contributions from at most $2^K$
possible $V$, giving (7) by Cauchy–Schwarz.

### Restricting to actual witnesses

Let $\mathcal G$ be the event that the length bound, the shift
bounds and $\max_i|Y_i|\le2U$ all hold. On $\mathcal G$ the
conditional law in (2) is genuine and every outcome is legal.
Form the unnormalized matrix
$$
        A_{\mathcal G}
         =\mathbb E[1_{\mathcal G} O L^\top]
         =\mathbb E[1_{\mathcal G}\widehat O L^\top].
$$
The loss of the length and shift failures is $d^{-\omega(1)}$
entrywise, since all formal factors are polynomially bounded
everywhere. We detail the test cutoff because $1/w_l$ can be
large.

For any bounded number of distinct rows and levels $0\le x_i\le2U$,
$$
 \Pr(|Y_i|\ge x_i\text{ for all listed }i)
              \le O_K(1)\exp(-\tfrac12\textstyle\sum_i x_i^2).
$$
For each choice of signs use the exponential moment with row
coefficients $\pm x_i$. The input coefficients have peak
$O_K(U/\sqrt d)$ and squared norm $\sum_i x_i^2$ by orthogonality.
Since $\log\mathbb E e^{tX_j}=t^2/2+O_K(t^4)$ near zero, the
summed remainder is $o(1)$. Sum over the finitely many orientations.

From (4), $\max |C_{il}|\le\widetilde O(d^K)$ even on failures
by counting all summands. Thus an entry of $\widehat O L^\top$
is bounded by
$$
      \widetilde O(d^{K^2})
         \prod_{i\in T}\left(1+
                 1_{\{|Y_i|\ge t_{l_i}\}}/w_{l_i}\right).
$$
Expand the product and include a violating row $|Y_j|>2U$.
The probability bound pays for every $1/w_{l_i}$ at a different
row, and leaves at worst $d^{D/2}$ on row $j$ itself against
$e^{-2U^2}=d^{-2D}$. After summing over $j$ the entrywise loss
is $\widetilde O(d^{K^2+1-3D/2})$. The vector dimension is
$\widetilde O(d^{2K})$, so (7) still holds with $A_{\mathcal G}$
in place of the formal matrix.

### A bounded density with the exact target

The set of moment vectors $\mathbb E[1_{\mathcal G} O(1+g)]$
for functions $|g|\le1/2$ on the finite experiment is compact
and convex. To see that it contains $e_0$, fix any unit vector
$u$ in the same Euclidean space and take
$$
       b=A_{\mathcal G}^{-1}
                \big(e_0-A_{\mathcal G}e_0+d^{-1/4}u\big).
$$
By (7) and the cutoff bound, $\|b\|_2=O(d^{-1/4})$. With
$g=b^\top L$ the resulting vector would be $e_0+d^{-1/4}u$,
since the constant column has $L_0=1$. For every fixed $r$,
$$
               \|b^\top L\|_{2r}\le \widetilde O_r(1)\|b\|_2
$$
by the conditional one-site estimate for the second draws and
then the public moment bound on $X$. Clip $b^\top L$ to
$[-1/2,1/2]$. This affects the vector in Euclidean norm by
$d^{-\omega(1)}$, uniformly in $u$, by taking arbitrarily high
fixed moments and using the polynomial dimension and polynomial
peak of $O$ on $\mathcal G$. The resulting vector is still
strictly beyond $e_0$ in direction $u$. Separation proves
membership. At $e_0$ the constant entry guarantees mass one,
so this is a probability law entirely on legal outcomes.

Undoing the centering and scaling gives the stated common moments.
The public expectations are those of the common input law. On
each test row a product of thresholds reduces to the deepest
one by nesting, or is zero if that depth was omitted. For distinct
rows their means multiply, also when tested against any public
product of up to $K$ bits.

## The first new term and a boundary

For two distinct rows $i,j$ and two disjoint ordinary pairs
$\{u,v\},\{s,t\}$, the connected part in (3), apart from the
two derivative factors, is
$$
 (H_{iu}H_{jv}+H_{iv}H_{ju})
 (H_{is}H_{jt}+H_{it}H_{js}) .
$$
For instance on order-eight Walsh, rows $0,1$ and pairs
$\{0,2\},\{4,6\}$ give $4/8^2$. Each pair sends one place to
each row. Subtracting a projection separately on each row
would only treat assignments sending both places to the same
row. In (4), either choice of receiver contributes minus half
the connected term after averaging the donor draw.

For a single double edge on the labels $(u,u)$, the matrix of
Hadamard factors is instead $(H_{iu}^2)_{iu}=\mathbf1\mathbf1^\top/d$,
of operator norm one. This explains why the independent copy and
the exact cancellation of double edges are necessary for this
argument. The proof uses bounded-degree public neighborhoods,
flat orthogonal tests and fixed $K$ throughout. It gives no
common complete reply, and no bound here on how rapidly the
matched order can grow with $d$.
