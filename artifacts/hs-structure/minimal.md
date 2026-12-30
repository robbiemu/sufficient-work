# What inclusion-minimal Hadamard trades can encode

Fix a raw order-$d$ sign Hadamard $A$. Write $E(A,B)$ for the addresses
where another such table $B$ differs. A **trade** is a nonempty such
set. A trade is minimal if no proper subset is a trade. We also
consider minimality among just the trades with $A\mathbf1\ne B\mathbf1$.
Hitting the latter minimal sets certifies the row sums at $A$, as in
§2 of the supplied assessment *A structural decision for unrestricted
HS*. The [permutation bound](certificates.md) concerns this certificate.

Two facts limit what one can gain just by retaining minimal sets.

* A uniform linear bound up to logarithms on their local log counts
  is equivalent to the [full local counting question](../kh-sprint-2026-12-19/h1/local_tree.md).
  The same holds for local VC dimension.
* **At one center** of each order $d=4n$, $n=2^k$, and simultaneously
  for every $r=2^m$ with $4\le r\le n$, there is a family of
  product-changing trades of size exactly $rd$, minimal even among
  *all* trades. Each encodes a full labelled Hadamard of order $r$,
  subject only to a parity and a sign choice costing two bits.
  Even a subfamily with **one common address** shatters
  $\Omega(r\log^2 r)$ addresses as $r$ grows. This means all patterns
  on those addresses occur as intersections with the trades.
  Allowing all placements in the construction gives an exact
  hitting problem on binary affine flats. Its fractional optimum is
  $n/r$ and its integral gap is at least
  $\Omega(\min\{r,\log n\})$ for $r\le n/2$.

In the second fact the gap concerns the displayed subfamily.
The entire construction across all scales is hit by $n$ addresses.
For the full product problem the fractional optimum is $d$, by
the [minimum size $d$](masks.md#from-short-descriptions-to-paths)
and the $d$ disjoint column negations. We have no super-near-linear
lower bound or general near-linear upper bound for its integral optimum.

## Passing between minimal and arbitrary changes

Take a bound $O(u\log^c(2d))$ on the log count, floored at count one,
of product-changing minimal sets of sizes in $[ud,2ud)$, uniformly
over sign Hadamard centers and dyadic $u\ge1$. Consider instead all
minimal trades at one $A$ in that shell. For any one endpoint $B$,
apply the same independent fair column signs to $A,B$. The support
and its unrestricted minimality survive, since this operation bijects
all completions. The row sums differ with probability at least $1/2$.
In a changed row, fixing all but one changed column sign allows at
most one choice giving equality. Thus some signing makes at least
half the minimal trades in that shell count toward the hypothesized
bound. This argument needs uniformity over centers.

Now travel from any $A$ to $B$ by picking at the current table an
inclusion-minimal nonempty trade inside the remaining difference
from $B$. One always exists since that remaining difference is
itself legal. The steps are disjoint, with total size exactly
$|E(A,B)|$. As in the [path count](masks.md#from-short-descriptions-to-paths),
record the ceiling of each step size divided by $d$. Inside the
radius-$ud$ ball the sum of these positive integers is at most $2u$.
There are $\exp(O(u))$ compositions, and a step charged $a$ has
$\exp(O(a\log^c(2d)))$ choices by summing the shell bounds at the
current table. Multiplication proves the unrestricted bound for
the ball. The converse follows by containment. An arbitrary sign
center for a nonempty ball costs at most a factor two in the radius
by choosing a member as center.

At any center the support determines the table. A family of supports
of VC dimension $v$ has size at most
$\sum_{j=0}^v\binom{d^2}j$ by the Sauer–Shelah lemma, and size
at least $2^v$. Hence changing between VC dimension and log counts
costs at most one logarithm for this question. This equivalence
alone makes no claim about the shortest integral certificate.

## A fixed center and an arbitrary inner table

Use $G=\mathbb F_2^k$, with $\chi_i(t)=(-1)^{i\cdot t}$. Fix a
single cycle $P$ on all $n$ points. Index the $4n$ rows by
$(t,b,s)\in G\times\{0,1\}\times\{1,-1\}$. Take the following
four groups of columns, one column per $i\in G$ in each group.
$$
 X_i=\chi_i(t),\qquad Y_i=s\chi_i(P^b t),\qquad
 X'_i=(-1)^b X_i,\qquad Y'_i=(-1)^b Y_i .
$$
Summing first in $s$ gives orthogonality between the two types.
Within a type Walsh orthogonality at each $b$, then summation over
$b$, proves that $A$ is Hadamard. Its negative-entry indicator
has binary rank at most $2k+2$ by the row features $t,P^b t,b$
and the bit of $s$.

Choose an affine flat $S=i_0+L\mathbb F_2^m$ where
$L:\mathbb F_2^m\to G$ is linear injective. Fix one parametrization
per flat. For $i=i_0+L\alpha$ put
$$
 C_i(t)=\chi_{i_0}(t)\,U[L^\top t,\alpha].
$$
Here $U$ is **any** labelled order-$r$ sign Hadamard with an odd
number of minuses in each column and $U[0,0]=-1$. Exactly a quarter
of the tables qualify. Column parities coincide since pair distances
are $r/2$, even. Flipping one row interchanges the parity classes,
and global negation preserves parity and switches the specified sign.

On the columns indexed by $S$ replace
$$
                 (X_i,Y_i)\ \longmapsto\ (Y_i,C_i).
$$
Keep all other columns, including all primed columns. The $C_i$
are an orthogonal basis of the span of $(X_j)_{j\in S}$ with the
same norms, since $L^\top t$ is uniform and the order-$r$ Walsh
characters span all functions of it. In fact
$$
       \langle X_{i_0+L\beta}, C_{i_0+L\alpha}\rangle
               =\frac dr\sum_z\chi_\beta(z) U[z,\alpha]\ne0 .       \tag{1}
$$
The Walsh column has an even number of minuses, so the sum is
$2\bmod4$. The new table $B$ is Hadamard. Each of the $2r$ affected
columns changes in exactly half the rows by summing over $s$.
At $t=0$ the row sum changes by $\sum_\alpha U[0,\alpha]-r<0$.
The new columns in the $Y$ positions recover all of $U$.

## Why there is no smaller trade inside this one

Let $D$ be *any* sign Hadamard agreeing with $A$ off $E(A,B)$.
Its columns at unprimed positions lie in the span of all $X,Y$
by orthogonality to the fixed primed columns. A vector there is
of the form
$$
                       f(t)+s\,g(P^b t).
$$
At a position $X_i$ in the change, write the column of $D$ minus
$X_i$ in this form. It vanishes wherever $X_i=Y_i$. Substitution
at the agreeing value $s=\chi_i(t)\chi_i(P^b t)$ gives
$$
        \chi_i(t) f(t)=-\chi_i(P^b t) g(P^b t)\qquad (b=0,1).
$$
Hence $\chi_i g$ is invariant under the single cycle $P$, so it
is constant. The difference is a multiple of $Y_i-X_i$.
Since the column has sign entries, it is exactly $X_i$ or $Y_i$.

If it is $Y_i$, the column at position $Y_i$ must be perpendicular
to the old $Y_i$. This requires $d/2$ changes there, forcing the
entire replacement by $C_i$. By (1) none of the $X_j$, $j\in S$,
can now stay fixed. Applying the same argument at each of them
gives $D=B$.

If every $X_j$ stays fixed, each column at a $Y_i$ position is in
the span of the $Y$ columns, so it is odd in $s$. At each $(t,b)$
one of the two $s$ values forces the old entry by agreement between
$Y_i$ and $C_i$. Oddness forces the other, giving $D=A$.

Consequently the two endpoints are the only completions off the
support. This proves unrestricted minimality.

## The hitting number ignores the inner table

Project an address in an unprimed column to that column's index
$i\in G$. Every hit on a displayed trade projects into $S$.
Conversely the address at row $(0,0,-1)$ in column $X_i$ hits
every displayed trade whose $S$ contains $i$. Hence the hitting
number is exactly the minimum size of a subset of $G$ meeting
every affine $m$-flat. Fixing $S$ gives one common hit, independently
of the number of inner tables. Fractionally, weight $1/r$ on each
of these $n$ addresses suffices. A partition into parallel flats
gives $n/r$ disjoint trades, proving optimality.

For a lower bound on the integral size $a$, let $m<k$. In each
coset of any fixed $(m+1)$-dimensional space the hits must affinely
span the coset, since otherwise a parallel translate of a containing
hyperplane is missed. Thus $a\ge(n/(2r))(m+2)$. At $m=k-1$ this
is sharp, attained by zero and a basis.

Also, a random affine map from $\mathbb F_2^m$ to $G$ misses the
hits with probability at least $(1-a/n)^r$ by the
[affine cube estimate](../kh-sprint-2026-12-19/h1/nested.md#concentration-away-from-the-observed-strips).
Indeed, condition on the final direction and apply induction to
the intersection of the complement and its translate. Its expected
density is $(1-a/n)^2$, so convexity gives the estimate.
Missing all hits requires failure of injectivity, with probability
at most $(r-1)/n$ by testing the nonzero kernel vectors. Therefore
$$
                 \frac a{n/r}\ \ge\
                 r\left(1-\left(\frac{r-1}{n}\right)^{1/r}\right)
                 \ \gtrsim\ \min\{r,\ln(n/r)\}.
$$
Together the bounds imply the stated gap. The cheapest test for
this construction remains the projection to $G$. Even taking all
scales, $n$ addresses suffice.

## Shattering inside a single placement

Here is a quantitative distinction between the complexity of
the supports and that of hitting them. The
[paired doubling family](../kh-sprint-2026-12-19/h1/hidden-tree.md)
of order $r$ already has log count $O(r\log^2 r)$. We show that
its VC dimension attains this order. Then use the displayed
replacement at one fixed $S$.

Put $a=\lfloor m/4\rfloor$, $h=2^a$, for $m\ge4$. Start with
Walsh leaves of order $h^2$. At each doubling of width $p$ to
$2p$ use two independent children $V,W$ and a row permutation $Q$,
forming
$$
                      \begin{pmatrix} V&W\\ QV&-QW\end{pmatrix}.
$$
Whatever the choices, the first $h^2$ columns restricted to each
row give a Walsh row of order $h^2$, with every label repeated
$p/h^2$ times at width $p$. This follows from the two copies of
the left child. In particular no knowledge of the order of these
labels is needed in the probe design.

Keep both children's shattered addresses in the upper half. In
the lower left block request $a$ signs in each of $p/2$ rows,
partitioned into $h$ groups of $p/(2h)$ rows. Regard the $h^2$
possible labels as pairs $(x,y)$ in the field of $h$ elements.
In group $c$ request the bits of $x+cy$ in any fixed binary
basis. Each bit is a binary linear form, hence one Walsh column
among the first $h^2$.

For any requested pattern, each lower row permits $p/h$ child
row indices. Two rows from distinct groups have exactly $p/h^2$
common choices, since the two forms together give a bijection
on pairs of field elements. For any collection meeting $j$ groups,
one representative per group already gives a union of size at least
$$
               j p/h-\binom j2 p/h^2\ \ge\ j p/(2h).
$$
This covers the size of the collection. Hall's theorem therefore
gives distinct choices, extendible to $Q$. This works after fixing
the two children to realize their own requested patterns.

Each level adds $ra/4$ addresses across the whole tree. There
are $m-2a$ levels, giving $ra(m-2a)/4=\Omega(r\log^2 r)$
shattered addresses. The first two rows are never used, since
all additions take place in lower halves above the leaves.
Use the first row sign to ensure $U[0,0]=-1$ and the second to
set the common column parity odd. These changes preserve every
requested sign.

In the trade, a particular bit $U[z,\alpha]$ is visible as the
change indicator at column $Y_{i_0+L\alpha}$ and a fixed row
$(t,0,1)$ with $L^\top t=z$, up to a known complementation.
All the shattered addresses thus transfer. The $r\log^2 r$
scale is already attainable with one common hit. To use this
approach for a larger lower bound, can one force the projections
of many such placements to require more than a near-linear
number of hits?

## A small example and the role of the cycle

Let $n=r=4$, $S=G$, $L=I$, $i_0=0$, and $U$ be Walsh with
its first row negated. Take $P:t\mapsto t+1\bmod4$ on integer
labels. The change has 64 addresses at order 16. The new row
sums differ by $-8$ at $t=0$. Each $X_i$ has just two possible
columns among subchanges once the primed columns are fixed.
With $P$ instead the identity, the part of the change at $t=0$
alone is legal and changes the product. At each $t$ the primary
columns now use the two Walsh row patterns $(X,X),(X,-X)$ in
the two $s$ positions, repeated across $b$. The restriction to
$t=0$ replaces these patterns by the second and the negated first,
preserving the primary Gram matrix. Orthogonality to the primed
columns follows by summing over $b$.

This small check uses only Python's standard library. It prints
the cycle flag, full distance, the four counts of possible $X$
columns, the corresponding $Y$ counts with all $X$ fixed, and
the distance after restricting to $t=0$.

~~~sh
python3 -B - <<'PY'
from itertools import product
rows = list(product(range(4), (0,1), (1,-1)))
def matrix(cycle):
    A,B = [],[]
    for t,b,s in rows:
        chi = lambda j,x: (-1)**bin(j & x).count('1')
        X = [chi(j,t) for j in range(4)]
        Y = [s*chi(j,(t+b*cycle)%4) for j in range(4)]
        U = [(-1 if t==0 else 1)*x for x in X]
        rest = [(-1)**b*x for x in X+Y]
        A.append(X+Y+rest)
        B.append(Y+U+rest)
    return A,B
dot = lambda u,v: sum(x*y for x,y in zip(u,v))
def check(M):
    assert all(dot(x,y)==16*(i==j)
               for i,x in enumerate(M) for j,y in enumerate(M))
def dist(M,N):
    return sum(x!=y for u,v in zip(M,N) for x,y in zip(u,v))
for cycle in (1,0):
    A,B = matrix(cycle)
    check(A)
    check(B)
    F = list(zip(*A))
    T = list(zip(*B))
    def allowed(i,against):
        return sum(all(dot(z,F[j])==0 for j in against)
                   for z in product(*(set(ab) for ab in zip(F[i],T[i]))))
    xs = [allowed(i,range(8,16)) for i in range(4)]
    ys = [allowed(i,(*range(4),*range(8,16))) for i in range(4,8)]
    C = [v if r[0]==0 else u for r,u,v in zip(rows,A,B)]
    if not cycle:
        check(C)
        assert list(map(sum,C))!=list(map(sum,A))
    print(cycle,dist(A,B),xs,ys,dist(A,C))
PY
~~~

Expected lines are `1 64 [2, 2, 2, 2] [1, 1, 1, 1] 16` and
`0 64 [16, 16, 16, 16] [1, 1, 1, 1] 16`.
