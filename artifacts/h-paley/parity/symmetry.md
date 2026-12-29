# Which signed cores come from a single projective orbit?

Let $q\equiv3\bmod4$ be a prime power. Use the five parts, fixed signs, and exact moments of the [projective history](border.md#statement). Each edge is one ordered normalized pair $(c,z)$. Subfamilies of minimum degree two require at least two edges at every occupied vertex in the parts being tested. No separation condition is imposed here.

**Results.**

1. Within one $\mathrm{PSL}_2$ orbit of unordered five-sets, any two parts give a forest. This already holds at fixed signs without fixing moments.
2. Within one $\mathrm{PGL}_2$ orbit at a fixed signed history, minimum degree two in **four** parts implies it in all five for the very same subfamily. There is just one possibility up to changing the frame. It consists of the ten dihedral arrangements of a cyclically ordered five-set with distinct deletion coordinates and constant alternating moments, defined below. All ten work in this case. Each projection has degree exactly two.
3. These ten arrangements have partners with repeated four-point invariants. Thus a four-part core with separated pairs needs more than one projective orbit. So does any strict improvement from the fifth projection.

The [unsigned single-orbit bound](orbits/README.md) concerns a different projection problem. It can be used before signs are fixed.

## Two types of orientation data

Use $T$ as in the [change of frame](border.md#changing-which-row-plays-infinity), and
$$
                    \epsilon(i,j,k)=T_{ij}T_{ik}T_{jk}.
$$
A projectivity multiplies these orientations by its determinant character. The orientations recover the skew signs after making one mark infinity, since then $\epsilon(\infty,i,j)=T_{ij}$. Hence it suffices to study permutations of the five positions preserving all orientations, or reversing all of them at once. A permutation and a choice of three target coordinates specify at most one labeling of the normalized set. Relabeling positions and using a common permissible new frame preserves equality of vertex coordinates in each part, by uniqueness of the normalizing projectivity. It also preserves equality of the moment data by the determinant calculation in the border argument.

There are two types, represented in the order $(\infty,0,1,c,z)$.

* **Cyclic order.** All upper-triangular entries of $T$ are positive. The positive triples are exactly the cyclically ordered ones. The orientation-preserving permutations are the five rotations. The reversing ones are the five reflections. No four-set is [critical](cycles.md#the-relation).
* **Two critical deletions.** The signs of $c,1-c,z,1-z$ are all negative and $\chi(z-c)=1$. Deleting either $c$ or $z$ gives a critical quartet, and the other deletions do not. Thus the common triple $A=(\infty,0,1)$ is distinguished. The preserving permutations rotate $A$ and fix $c,z$. The reversing ones transpose two members of $A$ and swap $c,z$. Indeed $\epsilon$ on $A$ is positive in its displayed order, $\epsilon(i,c,z)=1$ for $i\in A$, and $\epsilon(i,j,x)=-1$ for consecutive $i,j$ in its cyclic order and $x\in\{c,z\}$.

This is exhaustive even for formal signs. Switching a skew sign system by vertex signs leaves $\epsilon$ unchanged. Setting the entries out of one vertex positive leaves six free bits, recovered by the triples through that vertex. The two permutation orbits on these systems have $120/5=24$ and $120/3=40$ elements, distinguished by the number of critical deletions. The representatives can be used for any normalized history of their type by choosing its position order accordingly.

## Cyclic order

Write the ordered points as $a_i$ with indices modulo five. Let $b_i$ be the image of $a_{i+4}$ under the projectivity sending $a_{i+1},a_{i+2},a_{i+3}$ to $\infty,0,1$. This is the deletion coordinate up to a fixed invertible change in each part. Reversing an ordered quadruple leaves the cross-ratio unchanged. Thus the dihedral arrangements act by rotations and reflections of the five-letter word $b$.

Any two coordinates with their positions determine the whole word. Normalize the three marks common to the corresponding four-sets and solve separately for the two others. A repetition $b_i=b_j$ for $i\ne j$ forces the reflection $t\mapsto i+j-t$ to preserve the entire word by this uniqueness. Two different reflection axes give a nonidentity rotation, hence a constant word. The word is therefore constant, has all letters distinct, or takes the form $A,B,C,C,B$ after rotation with $A,B,C$ distinct.

In the square-determinant orbit only rotations are possible. In two projected parts, a constant word gives a single edge and distinct letters give a matching. In the remaining case take the cyclic step between the two parts as the indexing step. This only exchanges the roles of $B,C$ if needed. The edges up to renaming are
$$
                 (A,B),(B,C),(C,C),(C,B),(B,A).
$$
These form a path since the two copies of each letter lie in different parts. Any further tests only remove edges. This proves the forest assertion for this type.

For the full projective orbit a repeated letter adds no possibilities, since some reflection already preserves the word. Otherwise all ten dihedral arrangements are distinct. Each vertex occurs in two edges related by the reflection fixing its position. Minimum degree two in any two parts requires closure under those two reflections, which generate the full dihedral group. Hence either all ten are present or there is no nonempty such subfamily.

### When the ten histories agree

Write $W_i$ for the restored four-row moment omitting position $i$, numbered from zero, and put $V_i=(-1)^iW_i$. For the cyclic order representative in the new frame, all ten vectors of moments agree exactly when
$$
                      V_0=V_1=V_2=V_3=V_4.
$$
To check this, take $\sigma(i)=l+i$ or $l-i$ modulo five with $0\le l<5$ and determinant sign $m=1$ or $-1$ respectively. Choose $r_0=1$, $r_j=mT_{\sigma(0),\sigma(j)}$ for $j>0$. Every diagonal correction is zero because no deletion is critical. Thus [transport for either determinant](orbits/orbit.md#transport-with-the-diagonal-retained) gives $W'_i=(\prod_{j\ne i} r_j)W_{\sigma(i)}$. For a rotation $r_j$ changes to $-1$ at wraparound. For a reflection it is $-1$ exactly for $j>l$. In both cases $\prod_j r_j=(-1)^l$ and $(-1)^i\prod_{j\ne i}r_j=(-1)^{\sigma(i)}$. Thus $V$ is simply permuted.

For an example, take $q=743,c=3,z=478$. In this order all upper signs are positive, the five deletion coordinates are distinct and $V=(24,24,24,24,24)$. Each partner in a projected pair belongs to the same unordered projective orbit. With four anchors fixed, the multisets of the five invariants coincide, including the fixed one. Removing one occurrence of the fixed value shows that some other slots agree across the two extensions. This violates separation already at level one.

## Two critical deletions

A single square-determinant orbit contributes at most three edges. The projection to any two parts is a simple bipartite graph, by the same uniqueness given two ordered cross-ratios. It must be a forest.

In the full projective orbit the possible arrangements are
$$
            (c,z)\mapsto(g(c),g(z))\quad\text{or}\quad
            (c,z)\mapsto(g(z),g(c)),
$$
where $g$ permutes $\infty,0,1$ by a three-cycle or the identity in the first case and by a transposition in the second. The other three deletion coordinates can be taken as
$$
          a=z/c,\qquad b=(1-c)/(1-z),\qquad d=1/(ab).
$$
These are the last three coordinates in (1) of the [projection argument](border.md#statement), with the middle one inverted. Their product is one and all three parameters and their complements are squares. For example $1-a=(c-z)/c$ and $1-d=(z-c)/(z(1-c))$. Conversely $c=(1-b)/(1-ab)$ and $z=ac$. Rotation by $g(t)=1/(1-t)$ cycles $(a,b,d)$, while $g(t)=1-t$ with the swap transposes the first two. Thus we get at most the six permutations of this triple.

If the triple has a repeated value there are at most three edges, precluding even two-part minimum degree two. Otherwise a test of any two of these three parts forces the full six permutations as before, since two distinct transpositions generate $S_3$. Testing four of the five parts includes at least two of these three and at least one of the two critical deletions.

Now the projection retaining $c$ can have a second arrangement with the same $c$ only if $c^2-c+1=0$. Indeed a nonidentity rotation would have to fix $c$, giving this equation. A transposition with $g(z)=c$ also has $g(c)=z$ and gives no distinct arrangement. For all six arrangements to have partners in that part, **both** $c,z$ must therefore solve the quadratic, by taking a swap and using invariance of its root set under $g$. If two distinct roots exist, the three-cycle fixes each, contradicting six distinct arrangements. The projection retaining $z$ is symmetric. This proves the assertion in the second type, including characteristic three.

## Limits of the argument

Different projective orbits can share some ordered deletion coordinates. At $q=3299$ the second orientation type has a signed history with 18 surviving edges across three projective orbits. The five individual four-point invariants are distinct on each edge. The separate condition on **pairs** of extensions still removes the core. Conversely at $4663$ even separated alternatives occur in two parts, and adding more parts removes them. See the [projection census](searches.md).
