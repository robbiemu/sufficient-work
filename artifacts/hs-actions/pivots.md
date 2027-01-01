# A quadratic kernel projector and the cost of coordinate starts

For the [flat kernel problem](dense.md#a-sufficient-problem), an exact
projector of degree two can still leave a choice of starting vector.
Here is a family on which we can measure that choice. The input box
alone is enough for the bounds. The other half of the output is free.

Let $h\ge2$, $d=4^h$ and $n=4d$. We give a normalized sign Hadamard
$H$ of order $2n$ and a specified half-by-half submatrix $C$. Its
kernel has dimension $n/4$, every squared leverage is $1/4$ and
the positive singular values are $1/\sqrt2$ and one. Thus one can
use $s=n$ with the entire kernel as witness. A sign vector actually
attains squared length $n$ with zero residual.

## The operations and bounds

Keep vectors in blocks of length $d$. Start at zero and allow $q$
distinct inner indices at which the algorithm can introduce a unit
coordinate, on either side, at any time. Their choice is adaptive.
An index can be reused in every block. Allow unlimited products by
$H,H^\top$ and arbitrary real linear combinations of blocks, including
copies between sides. In particular one can pad and extract whole blocks, apply
individual blocks, use $C,C^\top$, and apply polynomials of any
degree in $C^\top C$. A full physical row or column costs at most one
start. Changing a single coordinate of an iterate also costs at most
one new index. Choices of indices and scalars may use the entire table.
The **answer** must be produced by the allowed vector operations.

Write $\|b\|_\infty\le1$, $\|Cb\|_2\le\epsilon$ for the two tests
on the answer, and put $B=1+\sqrt2\,\epsilon$.

* **Linear combinations.** If $q\le\sqrt d/12$ then
  $\|b\|^2\le48qB^2+2\epsilon^2$. For $1\le q\le\sqrt d$ one can
  attain $4q$ with zero residual.
* **Also allowing common coordinatewise functions.** Allow a new
  block whose entry at $i$ is any function of the entries at $i$ of
  the current blocks. The function can change at each step but is the
  same across inner indices. This includes clipping, rounding and
  products of entries. Then
  $$
                  \|b\|^2\le132\,4^q B^2+2\epsilon^2 .
  $$
  For $2\le q\le h$ we construct squared length $4\cdot4^q$ with zero
  residual using $O(q)$ bounded integer products and $\widetilde O(n)$
  other work. At $q=h$ the answer is a sign vector.

For inverse-polynomial residual and target $n/\mathrm{polylog}(n)$
the first model needs $\Omega(\sqrt n)$ indices. The second needs
at least $h-O(\log\log n)$ and $h$ suffice. These are restrictions
on how the answer is formed. An arbitrary mask depending directly
on the position, or a freshly computed dense start, can leave both
models. The bounds give no lower bound on the number of scalar reads.

## The four-cycle

Index the inner positions by $i=(u,v)$ with $u,v\in\mathbb F_2^h$.
Let $W$ be normalized Walsh, $g_i=(-1)^{u\cdot v}$,
$D=\operatorname{diag}(g)$, and $Ji=(v,u)$. We use
$$
              Wg=g,\qquad WDW e_i=g_i DW e_{Ji}.                 \tag{1}
$$
The first identity follows by summing over $u$. The entry of $WDW$
at $x,i$ is then $g_{x+i}/\sqrt d$, giving the second identity.
Set
$$
               U_0=U_2=I,\qquad U_1=W,\qquad U_3=WD .
$$
For distinct matrices $V,U$ among these three choices, $VU^\top$
is a normalized sign Hadamard by (1) and transposition.

On four blocks $b_j$ put $t_j=U_j^\top b_j$. For a matching of
the four-cycle, on each edge $(j,k)$ let $V$ be the third matrix
besides $U_j,U_k$. Form the two vectors
$$
                      V(t_j\pm t_k)/\sqrt2 .
$$
Mix the two difference vectors with one another and the two
sum vectors with one another, both times using normalized order-two
Walsh. Denote this map by $R$ for edges $(0,1),(2,3)$ and by $S$
for edges $(1,2),(3,0)$. Each is orthogonal by construction. Its
blocks are signed copies of $VU_j^\top/2$ for the respective edges,
so all entries have magnitude $1/\sqrt n$.

Take
$$
                   H=2^{-1/2}\begin{pmatrix}R&R\\ S&-S\end{pmatrix}.
$$
Use the first $n$ input positions and the difference outputs from
both matchings. This selects $n$ rows of a normalized sign Hadamard.
Undoing just the two mixes of differences gives
$$
         \|Cb\|^2=\tfrac14\sum_{j\bmod 4}\|t_j-t_{j+1}\|^2 .
$$
Thus $C^\top C$ in the $t_j$ coordinates is the cycle Laplacian
divided by four, with eigenvalues $0,1/2,1/2,1$ per inner index.
The kernel projector is
$$
 P=(I-C^\top C)(I-2C^\top C),\qquad
 (Pb)_j=U_j t,\qquad t=\tfrac14\sum_j U_j^\top b_j .
$$
Its diagonal blocks are $I/4$. For every tested answer,
$$
 \|b-Pb\|\le\sqrt2\,\epsilon,\qquad
 \|b\|^2\le4\|t\|^2+2\epsilon^2,\qquad
 \max\{\|t\|_\infty,\|Wt\|_\infty,\|WDt\|_\infty\}\le B.        \tag{2}
$$

## What the starts generate

For an index set $T$ closed under $J$, let $\mathcal L(T)$ be the
span of
$$
                  e_i,\quad W e_i,\quad DW e_i
                           \qquad(i\in T).
$$
The space is invariant under $W,D$ by (1) and $W^2=D^2=I$.
Consequently every block of $H,H^\top$ preserves it, as do the
maps in the formula for $t$.

For the linear model take $T$ to consist of the indices ever chosen
and their images under $J$. Every block obtained, and hence $t$,
belongs to $\mathcal L(T)$, regardless of the order of the choices.
Write $F$ for the matrix of the displayed vectors with $m=3|T|\le6q$
columns. Different columns have inner products of magnitude at most
$1/\sqrt d$ by (1). For $m>0$, $F^\top F\succeq
(1-(m-1)/\sqrt d)I$ by bounding the cross terms. Thus when
$q\le\sqrt d/12$,
$$
                  \tfrac12\|t\|^2\le\|F^\top t\|^2\le m B^2 .
$$
The first inequality uses $t$ in the column span and the second
uses (2). This proves the first bound, also immediate at $m=0$.
Conversely, take $t$ to be the sum of $q$ different coordinate
vectors. The two transformed peaks are at most $q/\sqrt d$.
The tuple $(U_jt)_j$ is obtained by applying $4P$ to the tuple
with $t$ in block zero and zeros elsewhere.

### Adding coordinatewise functions

Let $Q$ be the binary linear span of $T$. Then $JQ=Q$ and
$|Q|\le 4^q$. The space $\mathcal L(Q)$ consists of functions
arbitrary on $Q$ and constant on each of the sets
$$
          E_{A,\sigma}=\{i\in A\setminus Q:g_i=\sigma\},
         \qquad A\text{ a coset of }Q^\perp,\quad \sigma=\pm1 .
$$
Indeed the $W e_i$ for $i\in Q$ span the functions constant on
each coset, by character orthogonality. Multiplying by $g$ permits
the two different values there, and the $e_i$ permit the exceptions
on $Q$. Hence common coordinatewise functions preserve this space
as well. In particular $t\in\mathcal L(Q)$.

Every nonempty $E_{A,\sigma}$ has size at least $|A|/8$. At a point
of this set choose a binary linear form equal to one there and zero
on $Q$. Its one-set cuts out at least half of $A$, all outside $Q$.
On this affine slice the indicator of $g_i=\sigma$ is a nonzero
polynomial of degree at most two over the binary field. Such a
polynomial is nonzero on at least a quarter of its domain. In
multilinear coordinates, fix all variables outside a monomial of
maximum degree. Its coefficient survives every fixing, leaving at
least one nonzero evaluation on the remaining at most two bits.

Put $s_A=\sum_{i\in A} t_i$ and $r_A=\sum_{i\in A} g_i t_i$. Since
$t$ is constant on every nonempty $E_{A,\sigma}$,
$$
 \begin{aligned}
 \sum_{i\in A\setminus Q}t_i^2
 &\le \frac8{|A|}\sum_{\sigma=\pm1}
     \left(\frac{s_A+\sigma r_A}2-
             \sum_{i\in A\cap Q:\ g_i=\sigma}t_i\right)^2\\
 &\le \frac8{|A|}(s_A^2+r_A^2)+16\sum_{i\in A\cap Q}t_i^2 .
 \end{aligned}
$$
The last step uses $(x-y)^2\le2x^2+2y^2$ and Cauchy–Schwarz.
Projection onto coset-constant functions gives
$$
 \sum_A s_A^2/|A|=\sum_{i\in Q}|(Wt)_i|^2,\qquad
 \sum_A r_A^2/|A|=\sum_{i\in Q}|(WDt)_i|^2 .
$$
Summing, including the energy on $Q$ itself, gives
$\|t\|^2\le(8+8+17)|Q|B^2$ by (2). This proves the second bound.

## Making the long vector

We use the displayed layout, including its public inner labels.
For $2\le q\le h$ choose the $q$ addresses $i=(e_a,0)$ for
$1\le a\le q$, with $e_a$ here a unit bit. Both $W$ and $WD$
are available as individual blocks of $R$ up to known signs and
scaling, in input blocks 2 and 0 respectively. This also gives
$D=W(WD)$. By (1) we can form
$$
        \sqrt d\,W e_i,\qquad
        \sqrt d\,D W D W e_i=\sqrt d\,W e_{Ji}
$$
since $g_i=1$ on the chosen addresses. These are the signs of the
first $q$ bits on each of $u,v$. Denote the two prefixes by $u',v'$.

Choose a binary $q\times q$ matrix $L$ with both $L,L+I$ invertible.
Use disjoint blocks of size two, with one size-three block if $q$ is
odd, from
$$
       \begin{pmatrix}0&1\\1&1\end{pmatrix},\qquad
       \begin{pmatrix}0&0&1\\1&0&1\\0&1&0\end{pmatrix}.
$$
Both determinants stay one after adding the identity over the
binary field. Form the common coordinatewise function
$f(u,v)=(-1)^{v'\cdot L^{-1}u'}$ and set $t=2^{q-h}W f$.
Summing first over the unused bits and then over the second prefix
gives
$$
 t(u,v)=1_{\text{both suffixes zero}}\,(-1)^{u'\cdot L v'} .
$$
Thus $\|t\|^2=4^q$ and $Wt=2^{q-h}f$. Multiplication by $g$ on
this support replaces $L$ by $L+I$, so $WDt$ also has peak $2^{q-h}$.
Return $(U_j t)_j$. At $q=h$ every entry is a sign.

For the product accounting, one product by the raw $\sqrt{2n}\,H$
with a single nonzero block gives the corresponding raw inner
product by $\sqrt d\, W$ or $\sqrt d\, WD$ after extracting a
block and correcting its known sign. Keep the common scales outside
each constant-length product sequence. All inputs are integers of
polynomial magnitude, starting at unit vectors or sign words, and
the final $t$ is ternary. The bit operations on the prefixes take
$O(nq)$ arithmetic using the displayed small blocks. This gives
the claimed cost with the products charged separately. In this public
layout one can instead construct the Walsh circuits directly and
pay $O(n\log n)$ per full product.

### Small check

At $h=2$, $d=16$, a single start at the zero index only generates
three columns of $F$ in the linear model. Their Gram lower bound
is $1-2/4=1/2$, so an exact answer has squared length at most 24.
The two bit addresses and the size-two block of $L$ give all 64.
The following integer check forms the order-128 raw table, verifies
its full Gram and the cycle formula for the selected Gram, and
checks the sign answer.

~~~sh
python3 -B - <<'PY'
def dot(x, y):
    return sum(a*b for a,b in zip(x,y))

def chi(i,j):
    return (-1)**((i & j).bit_count() % 2)

d, n, r = 16, 64, 4
I = [[r*int(i==j) for j in range(d)] for i in range(d)]
W = [[chi(i,j) for j in range(d)] for i in range(d)]
g = [chi(i%4,i//4) for i in range(d)]
U = [I,W,I,[[a*b for a,b in zip(row,g)] for row in W]]
for i in range(d):
    j = 4*(i%4)+i//4
    for k in range(d):
        assert dot(U[3][k],W[i]) == r*g[i]*g[k]*W[k][j]

def matching(edges):
    out = []
    for z in (-1,1):
        for e in (1,-1):
            for i in range(d):
                row = [None]*4
                for (j,k,l),a in zip(edges,(1,e)):
                    for b,s in ((j,a),(k,a*z)):
                        row[b] = [s*dot(U[l][i],v)//r for v in U[b]]
                out.append(sum(row,[]))
    return out

R = matching([(0,1,3),(2,3,1)])
S = matching([(1,2,3),(3,0,1)])
H = [w+w for w in R]+[w+[-a for a in w] for w in S]
assert {a for w in H for a in w} == {-1,1}
for i,x in enumerate(H):
    for j,y in enumerate(H):
        assert dot(x,y) == 2*n*(i==j)
C = [w[:n] for i,w in enumerate(H) if i%n < 2*d]
for a,x in enumerate(zip(*C)):
    j,i = divmod(a,d)
    for b,y in enumerate(zip(*C)):
        k,l = divmod(b,d)
        lap = 2*(j==k)-(j-k)%2
        assert dot(x,y) == 2*lap*dot(U[j][i],U[k][l])
L = [0,2,3,1]
t = [chi(i%4,L[i//4]) for i in range(d)]
f = [chi(i//4,L.index(i%4)) for i in range(d)]
assert [dot(w,f) for w in W] == [r*a for a in t]
b = [dot(w,t)//r for block in U for w in block]
assert set(b) == {-1,1} and all(dot(w,b)==0 for w in C)
print(len(H),len(C),dot(b,b))
PY
~~~

The expected output is <code>128 64 64</code>.

## Scope

The [long-filter construction](../hs-cube/kernel-filters.md#separation)
forces high polynomial degree even with the boxes removed. Here
the exact projector is easy, and a single coordinate already gives
a nonzero kernel point. The obstruction is to making the point
long under the input cap. The [fixed-span bound](../hs-structure/spans.md#two-arbitrary-halves-and-linear-iterations)
allows arbitrary starts fixed before a signing. Our starts are
coordinate vectors chosen even after the table is known, and the
second model also allows nonlinear updates.

The explicit phase uses the public order. In particular these tables
have fast circuits for [general bank signing](../kh-sprint-2026-12-19/h1/circuit.md).
The argument gives no separation for [unrestricted HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).
Can one use a logarithmic number of adaptively read coordinates to
construct dense starts on a general constant-gap kernel, without
already knowing a suitable system of labels?
