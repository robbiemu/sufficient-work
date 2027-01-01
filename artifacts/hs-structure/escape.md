# How many small products can a valid direction avoid?

The [paired differences](half-only.md) turn a half-supported response
into vectors on much smaller sets. Could a different pairing or extra
Walsh copies force some of those vectors to be long using just the
original two-half tests? There is a dimension obstruction even for
a **single fixed completed table**. It uses the spectral vertex
argument of §3 of the supplied structural review and the classical
Borsuk–Ulam theorem. It concerns maps **out of** an arbitrary valid
response. The [fixed-span bound](spans.md) limits a space of proposed
responses instead.

Let $H$ be a normalized order-$d$ sign Hadamard, $J,R$ arbitrary
halves of size $k=d/2$, and $Z=2H_{R,J}^\top H_{R,J}-I$. Work on
$J$ with zero padding. For $0<\nu\le1$ take
$$
 U=\mathbf1_{(-\infty,\nu/2]}(Z)\mathbb R^k,\qquad
 m=\dim U\ge\frac{\nu k}{2+\nu},\qquad
 P=\{v\in U:\|v\|_\infty,\sqrt2\|Hv\|_\infty\le1\}.
$$
The dimension bound uses $Z\succeq-I$ and trace zero.

**Claim.** Let $G$ be a continuous odd map on the relative boundary
of $P$, possibly using the entire table and both $v,Hv$. Suppose its
output is a finite real vector with at most $r<m$ nonzero coordinates
at every point. There is a $v\in P$ with
$$
          G(v)=0,\qquad
          \#\{\text{tight coordinates of }(v,\sqrt2 Hv)\}\ge m-r,
          \qquad \|v\|^2\ge(m-r)/3.                             \tag{1}
$$
The nonzero positions can change with $v$. First project the output
to $\mathbb R^r$ by a matrix whose columns are
$(1,x,\ldots,x^{r-1})^\top$ for distinct real labels $x$. No nonzero
output maps to zero by the Vandermonde determinant. For $r=0$ the
output is already zero.

For a linear map simply take a vertex after intersecting $P$ with
the kernel of the projected map. The intersection has dimension at
least $m-r$. At the vertex at least that many original coordinate
bounds are tight, since otherwise a line through the point could move
a short distance in both directions. The squared norm of the graph
point is $3\|v\|^2$.

## The odd case

There is a continuous odd map from the unit sphere $S^r$ to the union
of faces of $P$ of dimension at most $r$. To see this, identify
$\mathbb R^{r+1}$ isometrically with a subspace of $U$. Send a sphere
point $x$ to $\epsilon x/\|x\|_1$ for small $\epsilon>0$, then project
radially from zero to the boundary of $P$. The initial small surface
is covered by finitely many affine spaces of dimension $r$.

For the radial projection and every subsequent step, the image remains
covered by finitely many affine spaces of dimension at most $r$.
Indeed, projecting part of such a space to a facet from an interior
point puts its image in the affine span with the center, intersected
with the facet hyperplane. The span has dimension at most $r+1$ and
the hyperplane misses the center.

Starting in dimension $m-1$ and descending through $r+1$, in each
face of that dimension choose a relative interior point outside the
current image. The finite covering guarantees one. Choose opposite
points on opposite faces. Within each face project radially from its
chosen point to its relative boundary. These projections agree on
overlaps since they fix the boundary. They preserve continuity and
oddness and give the asserted sphere map. Compose with the projected
$G$. By Borsuk–Ulam a continuous odd map $S^r\to\mathbb R^r$ has
a zero. A point on a face of dimension at most $r$ has at least $m-r$
independent tight bounds in $U$, yielding (1).

## Implication for the two halves

For $r\le\nu k/12$, (1) gives at least $\nu k/4$ tight coordinates.
Even in $(v,Hv)$ each of these has magnitude at least $1/2$.
The score is at most $(\nu/2)\|v\|^2$. For any filter $F$ within
$d^{-10}$ of one on $[-1,\nu/2]$, the residual is at most
$d^{-10}\sqrt k$. This is below $\sqrt{\nu\lfloor k\nu/4\rfloor/32}$
for inverse-polylogarithmic $\nu$ at sufficiently large orders.

For example, extract at most $L$ vectors per private order-$t$ matrix
on $n$ matrices, each vector supported on at most $s$ coordinates.
Concatenate them as $G$. Whenever $nLs\le\nu k/12$ and $G$ is
continuous and odd, a response meeting all the preceding tests can
erase them all. With $n=O(d/t)$, polylogarithmic $L$ and
$s\le t^{1-\delta}$ for fixed $\delta>0$ at orders polynomial in $t$,
the inequality holds eventually. Extra Walsh rows cannot resolve
this by themselves if the final dimensions still obey this bound.
This argument does not require a zero eigenvalue of $Z$.

At order four take binary Walsh with both halves first, so $Z=0$.
For $G(v)=v_0^3+v_1$ take $(a,-a^3)$ with $a+a^3=\sqrt2$ and
$0<a<1$. Both odd-indexed outputs are tight in the scaled box.
Oddness matters, since $G(v)=\|v\|^2$ never vanishes on the boundary.

The point in (1) can depend on the completed table. No claim is made
that a cheap algorithm finds it or that one response survives every
completion. Discontinuous extraction, a stronger length or score
requirement, and the use of information from the probes themselves
remain outside this obstruction. It does not settle
[HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).
