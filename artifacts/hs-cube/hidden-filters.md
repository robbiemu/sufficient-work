# Finding the blocks behind a long polynomial

The [filter obstruction](kernel-filters.md) allows a short solution
when the coordinate layout is public. Here even **both physical
permutations can be hidden**. The extra promise concerns repetitions
among products of rows after factoring out translations. It holds
with probability tending to one in the same construction.

Use a raw sign Hadamard of order $d$ and dephase it in bits. Encode
$-1$ by one and add the anchor row, anchor column and corner to each
entry to zero both anchor lines. Call the result $M$, its row set $S$,
and its row translation space $K=\{x:S+x=S\}$. For a subgroup $D\le K$
put $\bar S=S/D$ and count unordered pairs
$$
 \mu_D(y)=\#\{\{u,v\}\subset\bar S:u\ne v,\ u+v=y\}
       \qquad (y\in\mathbb F_2^d/D).
$$
The bound $\mu_D\le1$ means no four distinct cosets sum to zero.
Changing the anchors just changes representatives of projective signs
and the origin. These counts are invariant under signed permutations
with the corresponding transport of $D$.

## Claims

1. Given a polylogarithmic integer upper bound $h\ge1$ on $\mu_K$,
   deterministic scalar access recovers generators of the **full**
   $K$ in $\widetilde O(d)$ probes and word operations. This assumes
   no structure on the columns.
2. Group the columns by their restriction to $K$, the functional
   $x\mapsto x_j$ at column $j$, and keep one row per $K$-orbit.
   Suppose the resulting square tables are each the transpose of a
   [two-stage table](../kh-sprint-2026-12-19/h1/two-walsh.md).
   Under the same row bound we learn an exact Walsh circuit with
   $\widetilde O(d)$ probes and word operations. This gives
   [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) for
   this promise by the [circuit selector](../kh-sprint-2026-12-19/h1/circuit.md),
   with total $\widetilde O(md)$ exact-real work for $m$ bank rows.
3. In particular, take powers of two $P,Q,R$ with $d=PQR$ and
   arbitrarily sign and permute both axes of the table
   $$
     A[(a,\ell,p),(b,k,q)]
       =(-1)^{\ell\cdot b+a\cdot k}F_{ab}[p,q].                    \tag{1}
   $$
   The binary labels $\ell,b$ range over $P$ values, $a,k$ over $Q$,
   and $F_{ab}$ are independently wired signed Walsh tables of order
   $R$, all unnormalized. Let $D$ vary $\ell$ by translation. Assume
   $\mu_D\le h$ and $QR>2h$. Then claim 2 applies. Moreover, for the
   [blocks and masks of (4)](kernel-filters.md#spreading-the-intermediate-modes-over-the-coordinates)
   with $P=Q=L$, $R=4r$, the [slack request](slack.md#the-weaker-request)
   there has a deterministic $\widetilde O(d)$ exact-real solution
   with **zero** narrow output. The allowed and narrow sets are
   supplied, transported by the same permutations as the table.

No factor sizes, generators, labels or inner signs need be supplied.
We assume the promises throughout. Testing them on arbitrary tables
is outside the result. The signing and slack algorithms use the
[exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement),
including large registers.

## Several singleton labels certify a translation

Extend the [singleton procedure](../kh-sprint-2026-12-19/h1/two-groups.md#1-separating-one-point).
A row label is its restriction to a common panel of columns, initially
empty. Pick a nonsingleton cell if any. Compare two rows of it in full,
append a distinguishing column on **all** rows, and follow the smaller
nonempty child until singleton. This takes at most $\log_2 d$ steps.
Continue from any nonsingleton until $2h+1$ such searches in total
or until every label is singleton.

After the first singleton, restriction is injective on $K$ since a
period in the kernel would fix that row. Let $K'$ be its image on the
final panel. Multiplicities are constant under the true shifts. Each
search therefore adds at least one previously unrepresented
$K$-orbit to the singletons. Write $Z$ for all singleton
labels, $i(z)$ for the unique corresponding row. Then $Z$ contains
at least $\min(2h+1,|S/K|)$ cosets of $K'$.

Start $G$ at the additive stabilizer of $Z$ by the
[sparse binary trie](../kh-sprint-2026-12-19/h1/fingerprint.md#a-deterministic-subroutine-on-sparse-binary-sets).
Maintain $K'\le G$ and keep the panel fixed. Select a polylogarithmic
list $W\subset Z$ meeting at least $\min(2h+1,|S/K|)$ cosets of $K'$,
as follows.

* With at least $2h+1$ orbits of $G$ on $Z$, take that many orbit
  representatives. Otherwise in each orbit translate a list in $G$
  meeting every affine flat of codimension at most
  $c=\lceil\log_2(2h+1)\rceil$. If $[G:K']\le2^c$ this hits every
  true coset. Otherwise it hits every coset of a supergroup of $K'$
  of index $2^c$.
* For completeness use the
  [powering construction](../kh-sprint-2026-12-19/h1/sidon.md#when-density-buys-complete-hitting)
  in $g=\dim G$ binary coordinates. Take the least power of two
  $s>2^c(g+1)$ and list $(\langle u,v^j\rangle)_{0\le j<g}$
  for all $u,v\in\mathbb F_s$, with binary dot product. Among at
  most $2^c-1$ nonzero combinations of independent constraints,
  each excludes at most $g-1$ choices of $v$ as roots of its
  coefficient polynomial. At a remaining $v$, varying $u$ realizes
  all right sides. The field can be built by trial division in
  $\operatorname{poly}(s)$ time. For $g=0$ use the singleton.

For each basis vector $u$ of $G$ test that
$$
            M[i(z+u),:]+M[i(z),:]                                 \tag{2}
$$
is the same full word for every $z\in W$. Suppose $u\notin K'$ passes.
The common difference has restriction $u$, hence is nonzero modulo $K$.
In $S/K$ at most $2h$ points are endpoints of pairs with this
difference, contradicting the sample if $|S/K|>2h$. For
$|S/K|\le2h$ the sample meets **every** coset. The common
difference would then preserve the whole quotient, making it a
period of $S$ as well. This too is impossible.

A failure at $z,z'$ in column $j$ yields the
[period cut](../kh-sprint-2026-12-19/h1/two-groups.md#4-discovering-the-full-translation-groups).
Replace $G$ by the period space of
$$
    f(x)=M[i(z+x),j]+M[i(z'+x),j],\qquad x\in G .
$$
It contains $K'$ by cancellation but omits $u$ since $f(0)\ne f(u)$.
Use a Walsh transform of the bit values as integers and take the
annihilator of its nonzero coefficients, by inversion. Recompute $W$
after a cut. At most $\log_2 d$ cuts suffice since $|G|\le |Z|\le d$.
Orbits can be listed by translating one point at a time over $G$ and
marking the resulting orbit. All panel labels have polylogarithmic
length. Reading whole rows in (2), the anchor lines and each new
panel column costs $\widetilde O(d)$ in total. Once every basis vector
passes, $G=K'$ and (2) gives its lifts.

## Completing the wiring

Select a transversal of the true row orbits without yet matching the
rows of each orbit. Among **all** observed panel labels, keep one
label per $K'$-coset and retain **every physical row** over it.
Each true orbit contributes exactly once. Column restrictions to
$K$ are known from the lifted basis. Each functional occurs $d/|K|$
times by Walsh inversion using orthogonality of the translated rows.
On a fixed group of columns the omitted copies differ from the kept
rows by signs constant across the group. Thus the representative
tables are square Hadamards by column orthogonality.

Apply the [two-stage learner](../kh-sprint-2026-12-19/h1/two-walsh.md#4-from-one-orbit-to-the-whole-table)
to their transposes, with total order $d$. We still have to identify
the representative matching each physical row. In the **zero**
functional group each omitted row is identical to its representative
in $M$. Use the learned description there to find a short panel
distinguishing all representative rows.

Indeed up to signs its learned form is
$$
       (-1)^{a\cdot k+\sigma_a(q)\cdot p}
       \quad\text{times a sign depending on }(a,q)
$$
with rows $(a,p)$ and columns $(k,q)$, using local coordinates and
permutations $\sigma_a$. Fix $q_0$. Ratios of columns $(k,q_0)$
to $(0,q_0)$ at unit $k$ recover $a$ after removing column signs. For each
$a$ we want the differences $\sigma_a(q)+\sigma_a(q_0)$ to span
the inner space. Choose one common list of $q$ greedily, maximizing
the number of current spans increased. Each unfinished span increases
on at least half the choices. Total dimension deficit therefore drops
by at least a $1/(2\log_2 d)$ fraction per step while positive, at
$\widetilde O(d)$ work per step by scanning all $(a,q)$. At $k=0$
the resulting column ratios distinguish $p$ within each $a$. Read the
panel on all rows. The matched representative and original panel
difference now give both the row orbit and its translation. The
outer Walsh transform and anchor signs complete claim 2.

## Solving the hidden filter instances

In (1) the dephased shifts $\ell\mapsto\ell+u$ add $u\cdot(b+b_*)$
where $b_*$ labels the anchor column. Thus $|D|=P$ and $|S/D|=QR$.
A larger translation group would pair the whole quotient at one
nonzero difference, contrary to $QR>2h$. Hence $D=K$. Its column
groups are exactly the $b$ groups and its row orbits fix $(a,p)$.
Up to signed permutations, each child is
$$
         B_b[(a,p),(k,q)]=(-1)^{a\cdot k}F_{ab}[p,q].              \tag{3}
$$
Choosing arbitrary row representatives changes only row signs here.
This is a transposed two-stage table. In particular the order of
the $a$ labels in one learned child need not match another child's.

Now use the normalized operators and the selected halves of
[kernel-filters.md](kernel-filters.md#a-block-with-two-intermediate-eigenvalues).
Undo the outer output signs and Walsh stage. This preserves the narrow
mask because it is constant on each row orbit. We have (3) separately
at each $b$, with known selected columns and rows. Dephase each child,
absorbing the signs into the two sides.

The two-stage learner gives the full translation group on the child's
**columns** and its action. Take its subgroup $E$ preserving the allowed
mask. On each orbit compute the periods of the membership bits by
Walsh transform, then intersect these subspaces. This costs near-linear
work in the child order. $E$ contains the natural $k$ translations
since mask membership depends only on $q$.

On each $E$-orbit of columns apply a normalized Walsh change of input
basis. Each row is supported in just one resulting frequency $\xi$
on every orbit, the functional describing the sign change on this
row. The input mask takes or discards a whole orbit at a time. Group
the rows by $\xi$. Restriction of $\xi$ to the natural $k$ translations
determines $a$ up to the fixed anchor offset. Thus splitting by $\xi$
**refines** the ordinary split by $a$, even if the learned group is
larger than the hidden one.

More explicitly, dephasing (3) changes the $k$ coefficient to
$a+a_*$ and leaves only row and $q$ signs decorating $F_{ab}$.
Transforming just in $k$ therefore gives the selected $F_{ab}$ up to
signs and permutations. For each fixed $a$, the refined frequencies
restricting to $a+a_*$ form another orthonormal basis of this same
input subspace. This follows on each allowed orbit by character
orthogonality, since it is a union of $k$-orbits. On the output side
only a row permutation is needed. We have obtained rectangular blocks
$G$ of the selected transform, indexed by $(b,\xi)$, implemented
together by composing the learned child circuits with these basis
changes.

For any such block put $T=G^\top G$, $C=GG^\top$ and $U=C(I-C)$.
By [the local spectrum (3)](kernel-filters.md#a-block-with-two-intermediate-eigenvalues),
$U^2=\rho_j U$ for the type of the enclosing $F_{ab}$.
Crucially, **every selected output row** has positive diagonal in
$U$, even after refinement. In the original block calculation, for
a fixed $u$ let $e$ be its number of selected $k$ indices. Undoing
the mixing in $v$ gives two left Grams
$I-\mathbf1\mathbf1^\top/r$ and $\mathbf1\mathbf1^\top/r$ of order
$e$. For either Gram the corresponding $U$ is
$\rho_j\mathbf1\mathbf1^\top/e$. Mixing back in $v$ leaves diagonal
$\rho_j/e$. The right basis change preserves the left Gram and
selecting the resulting diagonal blocks preserves these diagonals.

Use one output index $i$ in each nonempty row block to read
$\rho_j=\|Ue_i\|^2/U_{ii}$. All blocks can be queried simultaneously.
Use
$$
       Y_G=c_G(I-T)(\rho_j I-T(I-T)),
             \qquad 1/2<c_G\rho_j\le1
$$
with dyadic power $c_G$, found in $O(\log d)$ comparisons. With no
selected rows use $Y_G=I$. Each operator is the local kernel
projector times a scalar in $(1/2,1]$. Undo the input basis change
on their direct sum to obtain $Y$. As in the
[public layout algorithm](kernel-filters.md#solving-the-same-family-from-scalar-entries),
$A_-Y=0$, $\|Y\|_{\rm op}\le1$ and $\|Y\|_F^2\ge n/16$ for $2n=d$.

The entries of $G$ before selection are signs divided by
$\sqrt{QR/|E|}$ by summing its character on an orbit. Hence $T$
has denominator dividing $QR$, and conjugating the block operator
back uses a denominator $|E|$. These are powers of two, as are
the denominators of $\rho_j$ and the normalization of the full
table in this family. Thus $Y,A_+Y$ share a known denominator of
$O(\log d)$ bits, for instance $d^{10}$. Apply the
[capped direction operation](../h-circulant/balance.md#the-direction-operation)
with weights $-1$ on $Y$, zero on $A_+Y$. It finds signs $v$ with
$\|Yv\|^2\ge n/16$ and both peaks at most
$F_*=16\cdot10^4\lceil\ln(256n)\rceil^5$. Return $Yv/F_*$.
This proves claim 3 at the stated cost for the slack parameters
$l=n$, $s=n/4$, $D_{\rm weight}=I$, $c_0\ge12$ for large $n$.

## Scope and comparison

For the random blocks in the [filter construction](kernel-filters.md#spreading-the-intermediate-modes-over-the-coordinates),
a collision of two distinct pairs in $S/D$ requires that the product
of four distinct $(a,p)$ rows at $\ell=k=q=0$, as $b$ varies, be a
character up to a global sign. This follows by undoing dephasing
in the four-row sum. The products are independent fair signs over
$b$ even after fixing the types, permutations and inner column signs,
by independent inner row signs. Thus
$$
    \Pr[\max_y\mu_D(y)>1]\le (QR)^4\,2P\,2^{-P}.
$$
The analogous column failure bound is $(PR)^4\,2Q\,2^{-Q}$. Both
vanish for $P=Q=t^{12}$, $R=4t^2$. They can be excluded together
with failure of the filter construction's (6), before its final
signing. The dictionary quantifiers there are unchanged.

* With both bounds, the full group sizes are $P,Q$. The
  [two-groups algorithm](../kh-sprint-2026-12-19/h1/two-groups.md)
  charges a representative rectangle of size $d^2/(PQ)=dR$,
  superlinear here.
* The [three-stage promise](../kh-sprint-2026-12-19/h1/three-walsh.md#4-compilation)
  requires **forward** two-stage children after removing the full
  row translation group. Any forward two-stage table of order
  greater than one has nontrivial row translations, including when
  its first stage is trivial and it is Walsh. The same requirement
  thus covers the earlier [two-stage promise](../kh-sprint-2026-12-19/h1/two-walsh.md)
  by inserting a trivial stage. The following check rules these
  out in both orientations with probability tending to one.

Fix one $b$. Modulo constant signs, the rows of (3) in bits are
$$
          \bigcup_a \{a\}\times(\phi_a+V_a),
$$
where the first factor records the character of $k$, $\phi_a$
records the inner column signs, and $V_a$ is the space of Walsh
characters on the $R$ positions of $q$ after permutation, modulo
constants. Indeed a sum of a $k$ character
and a projective $q$ word determines both uniquely. A translation
has the same form as a row difference. Its first component $v$
must satisfy $V_{a+v}=V_a$ for all $a$. If these spaces are all
different then $v=0$, leaving only $\bigcap_a V_a$ as possible shifts.

Here the permutations are independent within both halves. Each space
has a character balanced on both halves, the original $x$ character.
Its random image belongs to another fixed space with probability
at most $2R/\binom{R/2}{R/4}^2$. No nonconstant character is
constant on both halves. That would make the selected graph
$y=\mathbf1_{i=0}$ affine, impossible for $r\ge4$. As characters
are balanced globally, each nonconstant one varies on **each**
half. Its orbit under these permutations has size at least
$(R/2)^2$ before quotienting by constants. Thus the chance that
a fixed nonzero projective word lies in one independent space is
at most $8/R$. The union bounds for equality of two spaces and
nontrivial intersection are respectively
$2Q^2R/\binom{R/2}{R/4}^2$ and $R(8/R)^{Q-1}$. Both tend to zero.

Apply the same argument to a fixed transposed child with $a$
fixed. The $v$ character is balanced on both row halves. A character
constant on the selected half would be independent of $v$ and
of the inner $k$ since the slice $u=1$ contains more than half
the $k$ values. Both $u$ occur. This proves the required nonconstancy
and the same bounds with $P$ replacing $Q$.

At the opposite extreme, taking every $F_{ab}$ equal to the same
plain Walsh gives a Walsh table. The intended quotient then has
large pair multiplicities and the full row group is larger than
$D$. The natural factor sizes need not be identifiable. Can one
still learn the mixed layout efficiently when many differences
repeat without giving additional periods? The example and recovery
above leave unrestricted HS open.

## Exact controls

In order 512 take $P=Q=R=8$ and use the nine unit columns as a
deliberately misleading initial panel, also on the transpose.
The inner permutations at $b=0$ leave the inner column labels in
order and those at $a=0$ leave the inner row labels in order.
All $512$ panel signatures are distinct in each test. Every shift
of the nine-bit cube therefore survives the initial panel. For
$h=1$ it suffices to translate zero and a basis of $G$ in each
orbit when there are fewer than three orbits. Their images span
the quotient, so give at least three points if it has dimension
at least two, and all points otherwise.

Run the Python 3 block below. It checks both pair bounds, both
recovered groups, and their column partitions. It prints
<code>8 2</code> twice, group size and number of cuts. This finite
control packs entire rows and uses exhaustive periods. It tests
the cuts. The singleton search and asymptotic cost rely on the proof.

The second check uses just a local Walsh block with $r=4$, $d_j=1$.
Translation of $x$ preserves the allowed mask. Splitting by its two
frequencies $u$ gives selected blocks of sizes $2\times4$ and
$6\times4$, with signs divided by $\sqrt8$. Clearing denominators
in $U$ by 64 gives diagonal entries 12 and 4 respectively, each
recovering $\rho_j=3/16$ by $U^2=\rho_j U$. The last two output
lines are <code>2 4 12</code> and <code>6 4 4</code>.

```python
from itertools import combinations
from random import Random

def dot(i, j):
    return (i & j).bit_count() % 2

s, d = 8, 512
B, I = range(s), range(d)
def fixture(seed):
    rng = Random(seed)
    def wire(a):
        x = rng.sample(B,s) if a else list(B)
        return [u + s*rng.randrange(2) for u in x]
    F = {(a,b): (wire(a), wire(b)) for a in B for b in B}
    def bit(i,j):
        a, l, p = i//64, i//8 % s, i%s
        b, k, q = j//64, j//8 % s, j%s
        x,y = F[a,b]
        return (dot(l,b)^dot(a,k)^dot(x[p]%s,y[q]%s)^
                (x[p]//s)^(y[q]//s))
    def pack(t):
        u = [sum((bit(j,i) if t else bit(i,j)) << j for j in I) for i in I]
        return [x^u[0]^(-((x^u[0])&1) & ((1<<d)-1)) for x in u]
    return [pack(t) for t in range(2)]

def sidon(M):
    K = {M[8*i] for i in B}
    A = [M[64*i+j] for i in B for j in B]
    return len({min(x^y^k for k in K) for x,y in combinations(A,2)}) == 2016

def basis(G):
    out, span = [], {0}
    for u in sorted(G):
        if u not in span:
            out.append(u)
            span |= {x^u for x in span}
    return out

def learn(M):
    Z = {sum(((x >> (1<<i)) & 1)<<i for i in range(9)): x for x in M}
    G, cuts = set(I), 0
    assert set(Z) == G
    while True:
        W, U, D = [], set(I), basis(G)
        while U and len(W) < 3:
            z = min(U)
            W.append(z)
            U -= {z ^ g for g in G}
        if len(W) < 3:
            W = [z^x for z in W for x in [0]+D]
        fail = next(((g,z) for g in D for z in W
                     if Z[z^g]^Z[z] != Z[g]^Z[0]), None)
        if fail is None:
            K = {Z[g]^Z[0] for g in G}
            assert K == {M[i*8] for i in B}
            tags = [tuple((x >> i) & 1 for x in basis(K)) for i in I]
            assert len(set(tags)) == s and all(tags[i]==tags[i & ~63] for i in I)
            print(len(K), cuts)
            return
        g,z = fail
        c = (Z[z^g]^Z[z]^Z[g]^Z[0]).bit_length()-1
        f = {x: ((Z[x^z]^Z[x]) >> c)&1 for x in G}
        G = {h for h in G if all(f[x^h] == f[x] for x in G)}
        assert g not in G
        cuts += 1

for M in fixture(49257):
    assert sidon(M)
    learn(M)

def mul(A, B):
    cols = list(zip(*B))
    return [[sum(x*y for x,y in zip(r,c)) for c in cols] for r in A]

for e in (1,3):
    G = [[(-1)**(dot(k,i) ^ (v*(i==0))) for i in range(4)]
         for v in range(2) for k in range(e)]
    C = mul(G, zip(*G))
    U = [[8*x-y for x,y in zip(a,b)] for a,b in zip(C,mul(C,C))]
    assert all(U[i][i]*e == 12 for i in range(2*e))
    assert mul(U,U) == [[12*x for x in r] for r in U]
    print(len(G), len(G[0]), U[0][0])
```
