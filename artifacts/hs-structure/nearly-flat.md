# Adaptive products near a known Walsh matrix

Fix $0<\rho<1/8$. Let $n$ run through sufficiently large powers of two,
$d=2n$, $W$ be normalized Walsh of order $n$ and
$$
             H=\frac1{\sqrt2}\begin{pmatrix}W&W\\ W&-W\end{pmatrix}.
$$
Give a deterministic algorithm the public matrix $H$ and access to an
unknown real orthogonal $Q$ only by exact products with $Q$ or $Q^\top$.
Allow arbitrary adaptive real vectors, unlimited computation and any
output rule. Put $t=\lfloor n^{1/4-2\rho}\rfloor$.

**Result.** For every algorithm using fewer than $t$ products, some $Q$
with
$$
           \sqrt d\,\|Q-H\|_{\max}=O(n^{-\rho})
$$
forces its proposed $x\in\mathbb R^n$ to satisfy
$$
  \|x\|_\infty,\ \|Q(x,0)\|_\infty\le1
       \quad\Longrightarrow\quad \|x\|_2^2=O(n^{1-\rho}).             \tag{1}
$$
Here $\|\cdot\|_{\max}$ is the largest absolute entry. All constants are
independent of the algorithm. Thus even with the signs of every entry
known, obtaining squared length $n/\mathrm{polylog}(n)$ in the two cubes
can require a power of $n$ products. Every fixed $Q$ admits squared length
at least $n/2$. At a vertex of this bounded full-dimensional polytope at
least $n$ scalar coordinates of $(x,Q(x,0))$ have magnitude one, and their
total squared norm is $2\|x\|_2^2$.

This removes the restriction on how the algorithm forms candidates in
the [fixed-span obstruction](spans.md), while changing the matrix class.
The [two-half test](halves.md) asks for the stronger output cap
$1/\sqrt2$ and also a score. We use neither strengthening. The
[earlier product obstruction](../hs-transcripts/bootstrap.md) sends
whole directions to reserved outputs, which can make a single column
too large here. We send a small fraction of each of a carefully selected
set of directions. The main issue is keeping that set diffuse even
after arbitrary spike queries.

## Choosing directions online

Use Euclidean norms unless indicated. Write $P_E$ for orthogonal
projection onto a subspace $E$. Set
$$
       \beta=n^{-1/4},\qquad \epsilon=n^{-3},\qquad
       \nu=1/(2\sqrt t).
$$
Given up to $t$ successive vectors $q_i\in\mathbb R^n$, we will append
an orthonormal batch at each step. Its span $U_i$ is orthogonal to all
earlier batches and all earlier $q_j$. For $U=\bigoplus_i U_i$ we obtain
$$
  \dim U\le t(t+1)/2,\qquad
  \max_j\|P_U e_j\|\le C t\beta,                                    \tag{2}
$$
with an absolute $C$. Every $x$ in the span of the requests so far with
$\|x\|_\infty\le1$ satisfies
$$
           \|x\|^2=O\big(\|P_U x\|^2+t^2\beta^{-2}\ln n\big).         \tag{3}
$$
All assertions hold at every prefix.

Keep a subspace $L$ of frozen directions and a subspace $A\subset L^\perp$
of active directions, initially both zero. The space $L\oplus A$ will
only grow and will contain all requests and all appended batches.
Write $B$ for an isometry from a coordinate space onto $L^\perp$,
initially the identity. Every unit vector of $B^\top A$ will have
maximum coordinate at most $\beta$. The isometry stays within
$2t\epsilon$ in operator norm of the inclusion of a subset of the
original coordinates. Thus every unit vector of $A$ has maximum
coordinate at most $2\beta$.

### Removing large coordinates

On receiving $q$, start in the current free coordinates with
$C_0=B^\top(A+\operatorname{span}\{q\})$, of dimension at most the
number of requests so far. The following procedure shrinks the free
space. Its final isometry is $B'$, with
$$
 L'=(\operatorname{im} B')^\perp\supseteq L,\qquad
 A'=P_{(L')^\perp}(A+\operatorname{span}\{q\}).
$$
In particular $L'\oplus A'$ contains $L\oplus A$ and $q$.

In one pass let $D$ have orthonormal columns spanning the current
subspace in free coordinates, of rank $r\le t$. Tentatively delete
coordinates one at a time. With $D_F$ the rows still present and
$G=D_F^\top D_F$, delete a row $a^\top$ with
$a^\top G^{-1}a>\beta^2$ if one exists. This number is the squared
maximum at that coordinate over unit vectors in the restricted
subspace, by orthonormalizing with $G^{-1/2}$. Stop the pass if the
rank drops, if no such row exists, or after
$$
                    M=\lceil 2t\ln(1/\epsilon)/\beta^2\rceil
$$
deletions. Rank zero needs no deletions.

If the rank is preserved and the desired coordinate bound holds,
restrict the free space to $F$ and finish this request. Otherwise
there is a unit vector $v$ in the starting space of the pass with
$\|v_F\|\le\epsilon$. This is immediate on rank loss. At the deletion
limit, each update $G\mapsto G-aa^\top$ has multiplied the determinant
by $1-a^\top G^{-1}a$. Hence $\det G\le e^{-M\beta^2}\le\epsilon^{2t}$,
so the smallest eigenvalue is at most $\epsilon^2$.

Let $J_F$ be the inclusion of the surviving coordinates in the current
space. Rotate the normalized part of $v$ on $F^c$ to $v$ by a plane
rotation $O$ with $\|O-I\|_{\rm op}\le2\epsilon$, taking the identity
if $v_F=0$. Use $OJ_F$ as the new inclusion. Its image is perpendicular
to $v$. Compose the current isometry with this inclusion, apply the
transpose of the inclusion to the current subspace, and start another
pass. The rank has decreased by at least one. The final restriction
without rotation uses the same composition rule with $O=I$.

Each new request increases the rank by at most one, so over the entire
run there are at most $t$ rank-decreasing passes and at most $t$ final
passes. This proves the asserted $2t\epsilon$ bound by telescoping
products of isometries. At most $2tM=O(t^2\beta^{-2}\ln n)=o(n)$
coordinates are removed in all. The projection onto $L$ is within
$4t\epsilon$ in operator norm of the projection onto those removed
coordinates, by expanding $BB^\top$ around the corresponding inclusion.
Consequently at every stage
$$
       \|P_L x\|\le\sqrt{2tM}+4t\epsilon\sqrt n
                            \qquad(\|x\|_\infty\le1).                 \tag{4}
$$
The small rotations matter for exact queries. A vector with
geometrically decreasing coordinates could otherwise keep exposing a
new large coordinate whenever its tail is normalized.

### Preserving what earlier directions measured

Let $F_0=L'\cap L^\perp$ be the newly frozen space. Choose an
orthonormal basis $a_j$ of the old $A$ diagonalizing the compression
of $P_{F_0}$ to $A$. Write
$$
                    a_j=h_j H_j+b_j T_j,\qquad h_j^2+b_j^2=1,
$$
where $h_j,b_j\ge0$, the nonzero head terms use orthonormal $H_j$ in
$F_0$, and the nonzero tail terms use orthonormal $T_j$ in $A'$.
These are the normalized projections onto $F_0$ and $(L')^\perp$.
For each $h_j\ge\nu$ with $b_j>0$, append
$$
                u_j=b_j H_j-h_j T_j=(b_j a_j-T_j)/h_j .
$$
Also append an orthonormal basis of the part of $A'$ perpendicular to
all the $T_j$, of dimension at most one. These vectors are mutually
orthonormal, lie in $L'\oplus A'$ and are perpendicular to $L\oplus A$.
Use them as the current batch, then replace $L,A$ by $L',A'$.

For instance, if $a=(3H_1+4T_1)/5$, appending
$u=(4H_1-3T_1)/5$ gives $T_1=(4a-3u)/5$. Even when a later query
singles out the entire head, the old and new readings together still
control the tail. When the head is very small, dividing by $h_j$ could
produce a concentrated vector. That is the case we skip.

The batch at step $i$ has at most $i$ vectors. For any coordinate,
the Euclidean norm of its entries across the $u_j$ is at most
$(2\beta+2\beta)/\nu$ by the formula using $a_j,T_j$ and the bounds
on unit vectors of $A,A'$. The extra vector costs at most $2\beta$.
Sum the squared bounds over $t$ batches to get (2).

For a paired index, $|\langle T_j,x\rangle|^2$ is bounded by the sum
of the squared readings against $a_j,u_j$. For $h_j<\nu$, use
$T_j=(a_j-h_jH_j)/b_j$ and
$(r-s)^2\le(1+1/t)r^2+(1+t)s^2$ to obtain
$$
 |\langle T_j,x\rangle|^2\le
 (1+2/t)|\langle a_j,x\rangle|^2+|\langle H_j,x\rangle|^2 ,
$$
omitting the head term if $h_j=0$. A zero tail contributes nothing.
Summing gives
$$
 \|P_{A'}x\|^2\le(1+2/t)\|P_Ax\|^2+\|P_{U_i}x\|^2+\|P_{F_0}x\|^2 .
$$
The successive $F_0$ are mutually orthogonal, and so are the successive
batches. Iteration bounds the active squared norm by
$e^2(\|P_U x\|^2+\|P_L x\|^2)$. For $x\in L\oplus A$, (4) now gives
(3). In particular (3) applies to an answer appended as a last request.

## Turning the directions into a single oracle

Reserve $k=\lceil\sqrt n\rceil$ coordinates in $\mathbb R^n$, with
coordinate space $K$. Let $s=n^{-1/4+\rho/2}$, $c=\sqrt{1-s^2}$.
For every appended vector $u$ choose a corresponding orthonormal
vector $v$ in $K$ as specified below, and write $w=W^\top v$. Denote
the matrices of their columns by $U,V,Z$ respectively, using $U$ also
for its earlier span. Put $Q=HR$ with
$$
   R=\begin{pmatrix}
      I+(c-1)UU^\top & -sUZ^\top\\
      sZU^\top       & I+(c-1)ZZ^\top
   \end{pmatrix}.
$$
This is a collection of rotations on mutually orthogonal planes and
the identity on their complement.

For a forward query use $(q,p)$ equal to the input. For a transpose
query use $(q,p)$ equal to $H^\top$ applied to the input. Process $q$
by the rule above. Choose every new $v$ perpendicular to the earlier
$v$'s and to $Wp_{\rm old}$ for each earlier query. Then answer using
the current $Q$ in the requested orientation. Each new plane is
perpendicular to every earlier $(q,p)$ and to all earlier planes.
Thus neither $R$ nor $R^\top$ changes on earlier inputs to these
rotations. The available space for $v$ has dimension at least
$k-t(t+1)/2-t\ge k/2$ for sufficiently large $n$.

### Keeping each entry close

We can ensure at every prefix
$$
 \|VU^\top\|_{\max}=O(t\beta\sqrt{\ln n/k}),\qquad
 \|WU Z^\top\|_{\max}=O(\sqrt{\ln n/n}).                             \tag{5}
$$
Here is a deterministic existence argument using the
[exponential potential](../hs-transcripts/bootstrap.md#keeping-products-and-selector-answers-consistent).
At the current choice, take an orthonormal basis of the available
space of dimension $m\ge k/2$ and consider the sum of its vectors with
independent fair signs divided by $\sqrt m$. The resulting $v$ is unit,
and for any $z,\lambda$,
$$
       \mathbb E e^{\lambda v^\top z}
            \le \exp(\lambda^2\|P_Kz\|^2/k)
$$
by $\cosh(a)\le e^{a^2/2}$. In an entry of the first matrix the
increment is $v_i u_j$, and in the second it is
$(Wu)_i v^\top W e_j$. Their exponential bounds have the form
$\exp(\lambda^2 a)$ with $a=u_j^2/k$ and $a=(Wu)_i^2/n$ respectively,
since $\|P_K W e_j\|^2=k/n$. For either matrix, the sum $D$ of these
$a$'s for any fixed entry is bounded by $D_*$, taken as
$C^2t^2\beta^2/k$ and $1/n$ respectively, using (2) and orthonormality.

Take $\lambda=\sqrt{\ln(4n^2)/D_*}$ separately for each matrix.
Sum $\exp(\pm\lambda y-\lambda^2 D)$ over all entries $y$ of both
running matrices and both signs. Some choice of the current signs
does not increase this sum, initially $4n^2$. Use that choice before
continuing the transcript. Each $|y|\le2\sqrt{D_*\ln(4n^2)}$, proving
(5) even for adaptive requests.

The two diagonal corrections in $HR-H$ use
$$
 \|WUU^\top\|_{\max}\le Ct\beta,\qquad
 \|WZZ^\top\|_{\max}=\|VV^\top W\|_{\max}\le\sqrt{k/n}.
$$
These follow from (2) and the support of $V$. Since $1-c\le s^2$,
the four corrections together satisfy
$$
 \sqrt d\,\|Q-H\|_{\max}
 =O\left(s^2(t\beta\sqrt n+\sqrt k)
       +s\sqrt{\ln n}\,(t\beta\sqrt{n/k}+1)\right)
 =O(n^{-\rho}).
$$
Indeed $t\beta\le n^{-2\rho}$, and the four terms have orders at most
$n^{-\rho}, n^{-1/4+\rho}, n^{-3\rho/2}\sqrt{\ln n}$ and
$n^{-1/4+\rho/2}\sqrt{\ln n}$.

## The last request and the sign boundary

Append the proposed $(x,0)$ as a final forward request. There is room
for it within the $t$ steps. The final $Q$ realizes the entire preceding
transcript, hence the same proposal. Subtract the second half of
$Q(x,0)$ from its first half to get $\sqrt2\,sVU^\top x$, supported
on the reserved coordinates. The output cube implies
$$
                 \|P_U x\|^2\le 2k/s^2 .
$$
Together with (3) this gives
$\|x\|^2=O(n^{1-\rho}+n^{1-4\rho}\ln n)$, as claimed.

For a normalized sign Hadamard, an unrestricted exact product on
$(1,2,4,\ldots,2^{d-1})$ reveals every sign by binary decoding after
rescaling and shifting. Moreover, the only such matrix in the displayed
neighborhood for large $n$ is $H$ itself. The rotations use continuous
freedom within a fixed sign pattern. A corresponding obstruction for
[HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
would need a different access restriction and a way of maintaining
actual sign completions. Can bounded integer products and changes of
the sign pattern realize a comparable adaptive obstruction?
