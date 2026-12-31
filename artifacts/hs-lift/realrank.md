# Real quadratic comparisons with low rank between blocks

Use the [hidden column signs, flat input and fixed partition](threshold.md)
with $b$ the least power of two at least $128\ln(4d)$ and $n=d/b$.
For each query suppose block $j$ is mapped by an arbitrary local
function to a point $z_j\in\mathbb R^r$, $r\ge1$. The answer is the
sign of $F(z_1,\ldots,z_b)$, where $F$ is **separately affine** in
each argument. Every map, the function $F$ and the choice of a bit
at zero can depend on the transcript. No precision bound is needed.

Any successful deterministic tree has worst-case depth
$$
          \Omega\left(\frac{d}{b^2r^2\log_2(r+1)}\right).          \tag{1}
$$
In particular polylogarithmic $r$ still needs
$d/\operatorname{polylog}(d)$ observations. The proof counts
comparisons only. The construction inside the lower bound can use
arbitrarily much computation.

## Applications

* Consider a real quadratic comparison with arbitrary local terms
  and cross terms $\sum_{i<j}\sigma_i^\top B_{ij}\sigma_j$.
  Set $B_{ji}=B_{ij}^\top$. Suppose for each block $i$ the columns
  of **all** incident $B_{ij}$, $j\ne i$, together span dimension at
  most $r-1$. Use a basis matrix $U_i$ for this span. Each
  $B_{ij}=U_i C_{ij} U_j^\top$ for some $C_{ij}$, by the column
  and row space conditions. Embed $\sigma_i$ by $U_i^\top\sigma_i$
  and its local score, padding as needed. The comparison is separately
  affine. This applies in particular to an arbitrary quadratic of
  $r-1$ real linear measurements. The basis matrices may change
  after every answer.
* More generally a degree-$k$ polynomial in $p$ real linear
  measurements fits with $r=\binom{p+k}k-1$ for $p,k\ge1$. Use every
  nonconstant monomial through degree $k$ in each block's local
  contributions to those measurements. Expanding the polynomial of
  the sums produces at most one such coordinate per block in each
  term.

For instance a disk test $u^2+v^2\le 1$ on arbitrary linear scores
uses $r=3$ by the quadratic construction. On the other hand a
cross term $\langle\sigma_i,\sigma_j\rangle$ between two whole
blocks can have rank $n$. Bound (1) then gives no growing lower
bound. Unrestricted quadratic thresholds remain open here.

## Covering one block by simplices

We give the geometric argument, including the accounting in dimension
$r$. Let $X$ be a finite nonempty multiset in $\mathbb R^r$. Give a
finite distribution on affine forms $f$ that are nonzero at every
point of $X$. Given $0<\epsilon\le1/2$, put
$$
    h=r(r+1),\qquad M=\left\lceil (16h/\epsilon)^2\right\rceil,
    \qquad H=(2M+2r)^h .
$$
There is a cover of $X$ by at most $H$ closed full-dimensional
simplices with the following properties.

1. On each simplex the probability that a random $f$ vanishes
   anywhere is at most $\epsilon$.
2. At every vertex all forms in the support are nonzero.

Take a cube with $X$ in its interior. Fix $\eta>0$ smaller than
the least $|f(x)|$ on the finite support and $X$. Draw $M$ forms
independently and cut the cube by the planes $f=\pm\eta$ of each
nonconstant sample. Every $x\in X$ lies inside a full-dimensional
cell. On its closure every sample has constant strict sign, since
at $x$ it lies beyond one of the two shifted levels.

The closure is a bounded polytope. Each vertex is determined by
$r$ independent bounding planes, since otherwise a short line
through it would stay in the polytope. The vertices span the
polytope by convex combinations. Indeed, for a nonvertex, extend
a segment through it in the smallest face containing it to reach
faces of lower dimension and recurse. Every point is therefore
in a simplex of $r+1$ vertices. To see this, eliminate affine
dependencies from a convex combination by moving the coefficients
until one becomes zero, then extend the remaining independent
vertices to a full affine basis if needed.

There are at most $H$ specifications of such simplices by bounding
planes, counting the sample indices, the choices of shifted levels
and the cube facets. A fixed specification uses at most $h$ sample
indices. Reveal these draws first and discard invalid specifications.
If the specified simplex has probability greater than $\epsilon$
of meeting the zero set of a random form, the chance that all
remaining draws avoid it is at most
$\exp(-\epsilon(M-h))$. Since
$$
 \ln H\le h\ln(4M)\le4h\sqrt M
          <\epsilon(M-h),
$$
some sample has no such bad simplex avoiding all the sample zero
sets. Take the simplices inside the closures used to cover $X$.
They have property 1.

Finally enlarge each selected simplex slightly about its centroid.
Every point previously in it becomes interior. Every form that
avoided the original simplex still avoids the enlarged one for a
sufficiently small enlargement, by finiteness and compactness.
Move its vertices by even smaller amounts off the finitely many
zero hyperplanes, preserving coverage of the original points and
all these avoidances. This gives property 2 without losing property 1.

## Keeping all combinations on the same side

Suppose the current transcript preserves a product of nonempty
local word sets. Let $X_j$ be the multiset of images of those
words under this query, one point per word. Perturb the constant
term of $F$ toward the chosen tie answer by less than the least
nonzero absolute value on the finite product. If all answers tie,
any perturbation of that sign works. Thus $F$ is nonzero on the
product and encodes exactly the same bits.

Use the cover above with
$$
           \epsilon=\frac{1}{4b(r+1)^{b-1}} .
$$
Draw independent uniform words, revealing their images $x_j$ in
order. We will choose a simplex $S_j$ containing $x_j$ at each
step, with vertex set $V_j$. The following choices of distributions
and covers are made **before** revealing $x_j$.

Given the earlier simplices, use the distribution of affine forms
$$
   z\longmapsto F(v_1,\ldots,v_{j-1},z,x_{j+1},\ldots,x_b)
$$
in which each $v_i$ is a uniform vertex of $S_i$ and future words
are independent and uniform. All choices in this distribution are
independent. These forms are nonzero on $X_j$ by induction.
Initially this holds by the perturbation, and property 2 ensures
it for the next step for every possible future word. Cover $X_j$
accordingly. Assign each word to one covering simplex containing
its image, breaking overlaps deterministically. Reveal $x_j$ and
take its assigned simplex $S_j$, using the same rule for repeated
images.

Two types of failure have small probability.

* At most $H$ classes occur, so the chance of choosing one with
  fewer than a $1/(4bH)$ fraction of the current words is at most
  $1/(4b)$.
* After selecting $S_j$ the future words still have their original
  independent laws. For each previous vertex tuple consider the
  chance over these words that its affine form vanishes somewhere
  on $S_j$. The **average** of these probabilities is at most
  $\epsilon$ by property 1. Their sum is at most
  $(r+1)^{j-1}\epsilon\le1/(4b)$. This bounds the probability
  of any such vanishing for the actual future words.

Summing over all $b$ steps costs at most $1/2$, so there is a run
with neither failure. In that run start with the actual tuple
$(x_1,\ldots,x_b)$ and replace its entries from left to right by
arbitrary selected vertices. At each step the second test above
ensures strict sign preservation for **every** previous vertex
choice. Thus $F$ has one strict sign on every vertex tuple. Separate
affinity expresses its value on the product of simplices as a convex
combination of vertex values, so all combinations of assigned words
give the same answer.

Keep these classes and continue with the corresponding child.
The loss per block per query is at most
$$
        \log_2(4bH)=O(b r^2\log_2(r+1)).
$$
After $q$ queries the [width argument](threshold.md#one-row-defeats-the-output)
forces failure if $q\log_2(4bH)\le n/4096$. This proves (1). All
random choices here establish existence of a single adversarial
path through a deterministic tree.
