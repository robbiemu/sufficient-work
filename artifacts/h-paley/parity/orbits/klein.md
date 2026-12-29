# When two projective orbits meet at each vertex

Use the [unsigned graph](../searches.md#what-is-an-edge) of distinct normalized pairs $(c,z)$ at one exact history over a finite field of order $q\equiv3\pmod4$. Write
$$
                    W=(A,B,C,D,E)
$$
for the five restored moments in order of omitted marks $(\infty,0,1,c,z)$, the reverse of $X$ there. An orbit means the full projective orbit of an **unordered** five-set. At a vertex fix its four marks, including infinity. Say two incident edges are Klein partners if a projectivity acting by a double transposition of these four marks exchanges their fifth labels.

## Statement

Suppose a nonempty subfamily has minimum degree four at both ends, and assume the following local conditions.

1. At each occupied vertex at most two orbits contribute edges. These can be different orbits at different vertices.
2. Whenever two incident edges belong to the same orbit they are Klein partners.

A sufficient condition for the second hypothesis is that at each occupied vertex its four marks have a nonexceptional cross-ratio and all deletions giving that invariant within each contributing orbit are equivalent under automorphisms of the five-set. In particular, five distinct nonexceptional deletion invariants on each edge suffice. This follows from the [stabilizer and deletion-class argument](orbit.md#count-deletion-classes).

If $W\ne0$, one of the following alternatives holds.

* The sole nonzero entry is $D=8$ or $E=8$, and $q\equiv7\pmod{16}$.
* There are **at least four different orbits** and **at least 36 edges**. Every individual orbit is a union of six-cycles, or every individual orbit is a union of ten-cycles. In the latter case at least 40 edges are needed. The restrictions on $W$ below apply even to arbitrarily many orbits.

Thus, for example, over any Mersenne prime above seven the two hypotheses and at most three orbits in total force balance. The argument does not exclude any of the following possibilities in general, namely more orbits together at a vertex, partners outside the Klein group, or the larger families described below.

## Why the local rule forces cycles

Use the [transport identity](orbit.md#transport-with-the-diagonal-retained). Write $d_i$ for its diagonal correction, $m$ for the determinant character and $s_i$ for the product of the four applicable row signs. For a map with source-to-target permutation $p$,
$$
 W'_{p(i)}=s_i(W_i+(m-1)d_i),\qquad d'_{p(i)}=ms_i d_i.
$$
At the left vertex the moving moments are $A,B,C,D$, at the right they are $A,B,C,E$. If the moving vector is nonzero, a Klein partner must have $m=-1$ and preserve the correction vector, by applying the involution twice. At most two same-orbit edges are possible there. Otherwise the product of two different nonsquare Klein maps gives a square-determinant involution between two distinct extensions, impossible for a nonzero moving vector.

If only $D$ is nonzero, choose a same-orbit partner on the left. The permutation swaps position $c$ with another moving position. Its equation forces $D=2d_c$. The triple correction $d_c$ is zero or four, so $D=8$. Integrality of the all-positive cell $(q+1+D)/16$ gives the asserted residue. Exchanging $c,z$ gives the other case.

Henceforth both moving vectors are nonzero. Every vertex uses exactly two orbits and exactly two edges from each. Each orbit therefore forms a disjoint union of cycles. At each endpoint of a given edge the Klein partner is unique even as a permutation. Two choices giving the same target would give a nonidentity square Klein map fixing the extension, also impossible by the transport equation for an involution.

## The finite classification of a cycle

Number the positions $0,1,2,3,4$ in the displayed omission order, so $0$ here denotes infinity. For a pair $P$ of positions among the first three and $j=3,4$, let $k(P,j)$ interchange the two members of $P$, interchange the other two positions outside $P\cup\{j\}$ and fix $j$. The following possibilities exhaust the cycles of any one orbit.

* **Six.** The two partner permutations throughout a cycle are $k(P,3),k(P,4)$ for a fixed pair $P$. All cycles of this orbit have the same $P$, and the same pair of source marks in these two positions.
* **Ten.** The whole cycle has one sign pattern. In the cyclic order starting at infinity in which all upper signs are positive, the five moments alternate $w,-w,w,-w,w$ with $w=A\ne0$.

Here are the finite steps, replayed by `python3 -B klein.py`. Choose an actual edge as source. Represent each edge in its orbit by **every** permutation of the five marks giving that normalized edge. Composition on the left by the partner permutations lifts the two steps to permutations. A cycle upstairs projects to a whole cycle downstairs. Its length is a multiple of the downstairs length by following the alternating steps, which cannot backtrack. The downstairs length is even and at least four. Thus lengths six and ten upstairs project to exactly those lengths.

Use the 32 choices of normalized skew signs $T$. For each permutation $p$, put $(f,b,l)=p^{-1}(0,1,2)$, $m=T_{fb}T_{fl}T_{bl}$, $r_f=1$, $r_i=mT_{fi}$ otherwise, and $s_i=r_i\prod_h r_h$. These follow from the normalized first three target marks. The target signs are $mr_i r_j T_{ij}$. An accepted permutation has
$$
                   W_{p(i)}=s_i(W_i+(m-1)d_i).
$$

If the corrections vanish, relax each moment to its sign in $\{-1,0,1\}$. The equation remains necessary. For all 12 such tournaments and every sign vector with both moving vectors nonzero, keep all accepted permutations. At each end there is at most one accepted Klein step, checked directly. Therefore a lifted cycle must be an entire component with both steps available everywhere. The counts by the list of component lengths, omitting paths, are

| Lengths | None | 6 | 6,6 | 10 | 10,10 | 10,10,10 |
|---|---:|---:|---:|---:|---:|---:|
| Cases | 2692 | 12 | 128 | 4 | 8 | 12 |

For the sixes the replay checks closure under the specified pair of steps and agreement of the target pair and source pair across components. For the tens it checks constant target signs within each component. Thus the actual ten-cycle is the [signed dihedral case](../symmetry.md#cyclic-order), which gives the asserted alternating values for the **exact** moments. Equivalently the ten permutations with those signs exhaust the dihedral group relative to one of them, permuting the alternating vector transitively.

Otherwise exactly two corrections are nonzero. For each partner the correction vector is preserved. Neither endpoint position can carry a correction. Indeed if one of them did, the partner step fixing that position could not also preserve the other nonzero position. The two nonzero positions must be interchanged by both steps. They give $P$, and their preimages are the original nonzero positions. The two steps generate the order-six group permuting the remaining three positions and swapping $P$ precisely for odd permutations of those three. Thus each lifted component has six members. To check agreement of $P$ across components, start with its two steps at the identity. Try every permutation mapping those two nonzero positions to a different anchor pair and impose acceptance of it and its two steps. In all 144 tests integer row elimination gives an inconsistency or forces one moving vector to vanish. Rows use the five unknown moments and a last constant coordinate. A pivot in the last column means inconsistency. No rank increase after adjoining the four vanishing equations forces that moving vector to vanish.

## Which histories admit the cycles?

For a six-cycle set $\delta=8$ if there are two nonzero corrections, zero otherwise. Here $P$ is written with actual mark names. The following implications use just the two steps at one edge.

| $P$ | Required equations | Possible signs $(\chi(x),\chi(x-1))$ for either label $x$ |
|---|---|---|
| $\infty,0$ | $A+B=\delta$, $C=D=E$ | $++,+-$ |
| $\infty,1$ | $C-A=\delta$, $B=D=E$ | $+-,--$ |
| $0,1$ | $D=-E$ and $B=C$ if $\delta=0$, $B+C=8$ otherwise | $++,--$ |

For the last row $D=-E$ holds in both cases. The sign column follows because the three possible involutions at label $x$ have determinant characters $\chi(-x),\chi(x-1),\chi(x(1-x))$ respectively. For the equations the replay takes each of the 32 tournaments and three pairs, keeps two nonsquare steps with consistent equations permitting nonzero moving vectors, and checks that adjoining the displayed equations leaves the rank unchanged in all 24 cases.

A ten-cycle requires two positive and two negative finite moments all of the same nonzero magnitude. This conflicts with every row of the table, so sixes and tens never mix. At most two different rows can apply to sixes at once. Indeed all three would give $B=C=D=E=0$, whence $A$ and $-A$ are both in $\{0,8\}$.

## Six-cycles give product-one triples

Permute the three anchor marks so that the swapped pair becomes $\infty,0$, using the same fractional linear change on both labels. This is only a change of coordinates. In the new frame the two steps are
$$
                 (x,y)\mapsto (x,x/y),\qquad (x,y)\mapsto (y/x,y).
$$
Both $x,y$ are squares since the involutions have nonsquare determinant. Iterating gives exactly
$$
         (a,1/b),\qquad a,b\in U,\quad a\ne b,\qquad
                    U=\{x,y/x,1/y\},\qquad \prod U=1.
$$
The three values are distinct since the cycle has length six. The matching $a\leftrightarrow1/a$ in the original coordinates is the transposition of the swapped anchors. It exchanges the two sign classes in the last column of its row. For the three rows its maps are $x\mapsto1/x,x/(x-1),1-x$, respectively.

For a fixed row a vertex and its matched vertex on the other side belong to exactly the same cycles of this row. If a second row is present, one of the two matched labels has a sign class exclusive to the first row. That vertex must use two orbits from the first row. Then so must its mate, which has room for no other orbit. Thus the rows can be treated separately.

Within a row every occupied left label appears in exactly two triples. Two different triples cannot share two elements, since the product determines the third and the triple determines all six physical edges. Make a graph with one vertex for each triple and one edge for each left label, joining the two triples using it. This is a simple cubic graph. It has at least six vertices. At four it would be $K_4$. Multiplying the two product equations at either end of an edge and dividing by the product at the opposite two vertices gives equal squares for the opposite labels. Both labels are squares in a field where $-1$ is nonsquare, so they coincide, a contradiction. This gives 36 physical edges.

One orbit contributes at most two triples, necessarily $U$ and $U^{-1}$ when both occur. Indeed the source and target anchor pairs are fixed within that orbit. The twelve permutations carrying one pair to the other comprise the six-step group above and its translate by exchanging $x,y$, which inverts the triple. No triple intersects its inverse. An inverse pair would require the third member to be one, and a self-inverse member would be one or the nonsquare $-1$. If just three orbits covered the row, there would be six triples paired by inversion. The nine distinct left labels would then be closed under inversion without fixed points. This is impossible.

## Ten-cycles determine their five-set

In the cyclic order above write the marks as $a_i$ with indices modulo five. Let $b_i$ be the last coordinate after normalizing $a_{i+1},a_{i+2},a_{i+3},a_{i+4}$ to $\infty,0,1,b_i$. Both signs of $b_i$ relative to $0,1$ are positive and its restored cubic moment is $A$. This follows by rotating to that frame, which permutes the alternating vector. Each left label in the cycle is a fixed anharmonic transform of the corresponding $b_i$, since the target order is fixed by the signs. Each index occurs by the dihedral action. The $b_i$ are distinct since the cycle has five distinct left labels.

In fact a left label determines its corresponding $b_i$ even across different cycles. In its anharmonic class the two possibilities with signs $++$ are $t,t/(t-1)$ once one such $t$ has been chosen. Their ordinary sums have opposite signs by $S(1-u)=-S(u)$ and $S(1/u)=\chi(u)S(u)$. Neither has a diagonal correction. As $A\ne0$, only one can work. Conversely, given $b_i$, a prescribed left sign pair and the fixed nonzero left cubic moment $E$ determine at most one left label, by the same argument after a fixed anharmonic change. In more detail, the six possible labels group into the pairs $\{t,t/(t-1)\}$, $\{1/t,(t-1)/t\}$ and $\{1-t,1/(1-t)\}$ with signs $++,+-,--$ respectively. Within each pair the two ordinary sums are opposites.

The unordered set of five letters $b_i$ determines the projective orbit. Indeed put $u_i=1/b_i$. Direct normalization of $\infty,0,1,x,y$ gives
$$
               u_{i-1}u_{i+1}=1-u_i.
$$
An adjacent pair forces the whole cyclic word by recurrence, with reversal allowed. If two orders share no adjacency they are complementary cycles on five letters. Then every letter would satisfy $u(1-u)^2=\prod_i u_i$, impossible for five distinct letters. The word determines the five-set, for example from $b_4=x,b_3=y/(y-1)$.

Fix any left sign pair that occurs. Every orbit using it contributes exactly five left labels there. Indeed each contributing cycle has this sign pair throughout, and each covers its orbit's same five letters, since cyclic order is intrinsic up to reversal. Each of the five letters gives at most one label with that sign pair and moment. Every label occurs in exactly two orbits, so the number of contributing orbits is even. If it were two they would have the same five labels, hence the same five letters and the same orbit. Consequently at least four orbits and 40 edges are required.

The [further restrictions](many.md) increase the latter minimum to six orbits and give a four-label condition for the six-cycle branch with at most five orbits.

## Examples and boundary

At $q=71$ the ordered pairs $(10,16),(10,25),(47,16),(47,62),(56,25),(56,62)$ have $W=(8,0,0,-8,8)$. The swapped anchors are $0,1$. Applying $x\mapsto x/(x-1)$ gives the product-one form above. For a ten-cycle the [example at 743](../symmetry.md#when-the-ten-histories-agree) has $W=(24,-24,24,-24,24)$. Each example has degree two in one orbit. At 67 the [three-choice list](refinement.md) cannot have all pairs related by Klein maps because its moving vector is nonzero. It illustrates why the second local condition has content. The full prime-field pruning implication remains open.
