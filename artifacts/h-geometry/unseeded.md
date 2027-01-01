# A hidden grid with one random internal wiring

Let $t=2^r\ge 2$ and $d=t^2$. The physical sign Hadamard $A$ can have arbitrary permutations and signs on both axes. Before these operations its entries are
$$
 A_0[(y,a),(b,v)]=(-1)^{a\cdot b}Q_b[y,v],
 \qquad a,b\in\mathbb F_2^r,\quad y,v\in[t].
$$
The $Q_b$ are arbitrary sign Hadamards of order $t$. Only the outer Walsh coordinates are shared. The input gives $t$ and access to individual physical signs. No block, representative, wiring, factor or pair of factors is supplied.

**Result.** Under the deterministic conditions below, one can recover both partitions into groups of size $t$ and return a mask $s$ with $|(As)_i|=t$ on every physical row. The algorithm is deterministic and costs $\widetilde O(d)$ time and probes. For **any two fixed inner Hadamards**, permuting the rows of just one uniformly relative to the other makes the conditions hold with probability $1-t^{-\Omega(\log t)}$ as $t$ grows. All other factors and both physical permutations may be chosen adversarially even after that permutation. The randomness concerns which $y$ feeds which row of one $Q_b$. A shuffle of the physical rows alone would leave this relationship unchanged.

The [general grid argument](../kh-sprint-2026-12-19/h1/grids.md) counts completions. The [single-group algorithm](blocks.md) allows independent arbitrary outer factors. Here we use the singleton, orbit and linearity tests from [two translation groups](../kh-sprint-2026-12-19/h1/two-groups.md) and [two Walsh stages](../kh-sprint-2026-12-19/h1/two-walsh.md). The latter allows every internal wiring when the inner factors are Walsh. Its extension from tested columns uses affineness within each block. Instead we will force large rank-one rectangles in two arbitrary inner factors, then use the rows outside those rectangles. The conclusion concerns the flat input in [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

## Conditions on two factors

Call two sign vectors projectively equal if they agree up to one overall sign. Take two distinct blocks with inner factors $Q_0,Q_1$, using subscripts 0 and 1 just as names. Fix one reference column in each. The choice can be made before the permutation.

For a nonempty set $H$ of $h$ row indices, let $C_i(H)$ be all columns of $Q_i$ projectively equal to its reference column on $H$. Then $h|C_i(H)|\le t$. Indeed, in any rank-one sign rectangle of height $h$, orient its rows to agree on its columns. The squared norm of the sum of these full rows is $ht$ and each such column contributes $h^2$. At equality every other column sums to zero under this orientation. By transposition every outside row is balanced on the rectangle's columns relative to any inside row.

Call a rank-one rectangle of area $t$ maximal. Put $B=8r$, $L=B^3$. Require the following for dyadic heights $h$.

1. No product of two distinct columns of $Q_0$ is projectively equal to a product of two distinct columns of $Q_1$. Products are entrywise.
2. For $B<h<t$, no common row set $H$ supports a maximal rectangle in each factor. The columns in the two rectangles may be arbitrary.
3. For $2\le h\le B$, $h<t$, consider only $H$ with $|C_0(H)|=|C_1(H)|=t/h$. On the complement of $H$, group rows by agreement **projectively in each factor separately** on $C_0(H)$ and $C_1(H)$ respectively. For these joint classes $F$ require
   $$
   \sum_F\lfloor |F|/2\rfloor < m_h,\qquad m_h=\min(L,t/h-1).
   $$
   Equivalently, there are fewer than $m_h$ disjoint pairs agreeing in both tests.

It suffices that some two factors and two reference columns satisfy these conditions. They are properties of the labelled inner tables. The algorithm neither searches for them nor certifies them.

## One projected orbit

Encode minus by one and dephase in bits using one anchor row and column, with their corner added back. This costs $O(d)$ and each later bit of the dephased table $M$ costs at most one new probe. A translation of $a$ by $u$ adds $u\cdot (b+b_*)$ to an entry, where $b_*$ is the block of the anchor column. Hence the $t$ shifts have distinguishable actions and their orbits are exactly the groups at fixed $y$.

Label the rows by a list of columns of $M$. To obtain one singleton label, start with the whole row set. Compare two rows of the current cell in full, append a distinguishing column on all rows and continue in the smaller nonempty child. Within $2r$ steps there is a singleton $z$. Let $G$ be the additive period group of the multiset of labels. Compute it by a Walsh transform of the counts on the label cube, whose size is at most $d$. A period annihilates every frequency with nonzero coefficient, and conversely by inversion.

The true translations project to a space $D\le G$ of dimension $r$. A shift invisible on the list would fix the singleton. In particular, for each $y$ the list of row labels runs bijectively over a coset of $D$, though different $y$ can give the same coset. We will shrink $G$ while retaining $D$. Write $|G|=th$. Let $p(g)$ denote the unique physical row with label $z+g$. These rows comprise $h$ entire true groups, indexed by some $H\subseteq[t]$, one $y$ per $D$-coset in $G$. If $h=1$ we have $D$ and can go straight to the output step.

For a physical column $j$ put
$$
 f_j(g)=M[p(g),j]+M[p(0),j].
$$
On every $D$-coset this is affine, with the same derivative on $D$ determined by its true block. Different blocks have different derivatives. Interpolate a linear form $\lambda_j\in G^*$ from the values on a basis of $G$ for every $j$. A mismatch $f_j(g)\ne\lambda_j(g)$ allows a strict cut. Read $f_j$ in full and replace $G$ by the set of $u$ for which $f_j(g+u)+f_j(g)$ is constant in $g$. Such a translation multiplies $(-1)^{f_j}$ by one sign, so all its nonzero Walsh coefficients must acquire the same sign. By inversion this suffices. Thus we take the annihilator of all differences from one fixed frequency in the support. It retains $D$ and is proper since $f_j(0)=0$ and $f_j$ is nonlinear. Restart after each cut.

First check uniformity of the $\lambda_j$ counts on $G^*$. Nonuniform counts have a nonzero Walsh coefficient at some $g\ne0$. But $\sum_j(-1)^{f_j(g)}=0$ by orthogonality. Scan that $g$ to locate a mismatch. Hence each remaining label occurs $t/h$ times.

## Forcing a rectangle in every block

We use the project's [lossless rank dispersers, Theorem 1 and Corollary 2](../../drafts/rank-dispersers-and-hadamard-signing.tex). In $n=O(r)$ binary dimensions a list hitting every affine flat of codimension $k$ takes $2^k\mathrm{poly}(r)$ time including generation. Thus we can make a list $S\subseteq G$ of size $\widetilde O(h)$ spanning each $D$-coset affinely without knowing $D$. Hit all $(r-1)$-flats, so that within each coset both halves of every affine hyperplane test are hit. For any selected column $j$, testing $f_j=\lambda_j$ on $S$ is exact by affineness on these cosets.

If $h\le B$ test **all columns** at cost $\widetilde O(hd)=\widetilde O(d)$. For larger $h$ select labels as follows. Write $\pi:G^*\to D^*$ for restriction. Generate polynomially many $r$-spaces $U\le G^*$ such that for at least one of them $\pi|_U$ is bijective. In coordinates take the row spaces of the rank-$r$ matrices in Theorem 1, discarding deficient matrices. A map injective on $D$ has the required row space. For each $U$ select $U$ and its translates by each coordinate vector in $G^*$. Test all occurrences of all selected labels. The resulting rectangle of probes costs
$$
 \widetilde O(h)\,\widetilde O(t)\,(t/h)=\widetilde O(d).
$$
Use any mismatch for a cut.

On a pass, every tested label gives $t/h$ columns of a single true block, since $\pi(\lambda_j)$ gives the derivative. Their restrictions to $H$ in that inner factor are projectively identical, by the definition of $f_j$. These columns already attain equality in the rectangle bound. Each block is reached, using a good $U$ or, when testing everything, the whole dual space.

Thus condition 2 rules out a pass with $B<h<t$, even though the partial test might miss the reference columns. When all columns are tested, each block is partitioned into $h$ label fibers of size $t/h$. Each $C_i(H)$ is exactly the fiber containing its reference, by equality in the bound.

For $h=t$ take a good $U$ and any coordinate vector $e\notin U$. For each block the labels in $U$ and $U+e$ over its derivative differ by the **same** nonzero $w\in\ker\pi$, the component of $e$ in the decomposition $G^*=U\oplus\ker\pi$. All these labels are tested, also if we tested everything. The products of each such column pair on $p(g)$ are $(-1)^{w(g)}$ up to a global sign. Row signs cancel, and the outer signs cancel within a block. Since $H=[t]$, these give a common projective product of the two inner factors, impossible by condition 1.

## Separating groups outside the rectangle

We are left with $2\le h\le B$, $h<t$, and exact labels on all columns. We need a small set $R$ of physical rows containing an affinely spanning set of labels for **each** true group. In each occupied $G$-orbit of the original row labels take a translate of $S$, keeping every physical occurrence of the selected labels. Each orbit has constant multiplicity, so $|R|\le d|S|/|G|=\widetilde O(t)$. This is the [translated sample](../kh-sprint-2026-12-19/h1/two-groups.md#2-short-samples-which-span-each-orbit).

Read $R$ on one entire column label fiber and partition $R$ by projective row signatures there. Each class is a union of the sampled parts of at most $h$ true groups by the rectangle bound in that block. The $h$ groups of $H$ coincide in one class, identifiable by the signature of $p(0)$. At least $t/h-1$ other classes remain. Try $m_h$ distinct such classes.

Within a trial let $V$ initially be the class being tried. Keep $V$ a union of the complete sampled parts of true groups.

* If the affine span of the original row labels on $V$ has dimension $r$, its direction is $D$. Return this space. Even a single sampled group spans a translate of $D$.
* Otherwise choose $r+2$ physical rows in $V$ with affinely independent labels. They include two different $y$'s. Read those rows in full. If any pair has nonconstant sign ratio within a column label fiber, take two columns witnessing this. Split $V$ by the product of these columns and continue with either child. The columns are in one true block, so their product depends only on $y$. Both children are nonempty.
* If no pair splits, end this trial. Two distinct $y$'s outside $H$ agree projectively on every fiber, in particular on both $C_i(H)$.

There are at most $h-1$ splits per trial. A failed trial supplies a pair disjoint from those in the other trials because their initial classes were disjoint unions of sampled groups. Condition 3 therefore forces success.

## Cost and output

There are at most $r$ cuts. Each Walsh transform, basis calculation, label grouping, sampling step and test at one stage fits $\widetilde O(d)$, using short binary coordinates and polynomially bounded counts. The trials use at most $L B$ iterations, each with $O(r)$ full rows and $\widetilde O(d)$ work including comparisons by fiber. The algorithm can report failure outside the promises if it exhausts the trials or encounters an excluded pass.

Restricting the column forms to $D$ gives the true blocks. If $G=D$ at entry to a stage, just interpolate again on its basis. Use $R$ as above, constructing it also in this last case. Read $R$ on one recovered block. The projective signatures give the $t$ different groups and one representative of each. To extend to all physical rows, normalize each signature by its first entry. Any two different normalized signatures disagree on half the block by orthogonality. Greedily append a column separating the most still colliding pairs of the $t$ representatives. Each step at least halves their number and costs $O(t^2)$ by summing products of child sizes in each current cell for each candidate column. Reading the resulting $O(\log t)$ columns and the normalizer on all physical rows completes recovery.

Finally assign the groups bijectively to the blocks and read the assigned representative on each block as the sign mask. At a given physical row, orthogonality within $Q_b$ kills every block except its assignment, whose contribution is $\pm t$. This takes $d$ additional probes and proves the flat claim. The recovered groups can also supply the input to the [exceptional block method](exceptional.md).

## Why one relative permutation suffices

Fix $Q_0$ and uniformly permute the rows of a fixed $Q_1$. Products of distinct columns are balanced, so a union bound for condition 1 gives failure probability at most $2t^4/\binom{t}{t/2}$.

In a fixed factor there are at most $t^{r+2}$ possible row sets of maximal rectangles of any one height. In such a rectangle $H\times C$ choose an anchor column in $C$, and normalize the rows on it. Each outside row disagrees with the common pattern on half of $C$ by equality in the rectangle bound. Greedily add a column from $C$ eliminating at least half the remaining outside rows. At most $r$ additions isolate $H$ exactly. An ordered list of $r+1$ columns, padding with the anchor, and one row specifying the desired pattern suffice. Thus for $B<h<t$ the probability of any common such $H$ is bounded, summed over dyadic heights, by
$$
 \sum_{B<h\le t/2}\frac{t^{2r+4}}{\binom{t}{h}}
 \le t^{-\Omega(r)}
$$
since $\binom{t}{B}\ge(t/B)^B$ for large $t$.

For $2\le h\le B$ fix $H$ and condition on its preimage under the permutation in $Q_1$. The reference classes are determined as sets of columns. If both have size $t/h$, each partitions the outside rows into projective classes of size at most $h$. The second partition is still uniformly permuted on the complement. For sufficiently large $t$, $m_h=L$ and $t-h-2L\ge t/2$. The first partition offers at most $th$ pairs. For any $L$ disjoint pairs, exposing their images in order gives probability at most $(2h/t)^L$ that all agree in the second partition. After the first endpoint of each pair there are at most $h-1$ available partners. A union bound over the pairs and over $H$ gives at most
$$
 \sum_{2\le h\le B} t^h \binom{th}{L}(2h/t)^L
 \ \le\ \sum_{2\le h\le B}t^h (2e h^2/L)^L
 \ \le\ t^{-\Omega(r)} .
$$
Indeed $h\le8r$ and $L=(8r)^3$. The conditions hold simultaneously independent of any adaptive choice of $H$ by the algorithm.

## Example and boundary

At $t=16$ take $Q_0$ to be the [switched table](blocks.py) with entries $(-1)^{i\cdot j}$ negated when $i<4$ and $j\bmod4=0$, using zero-based indices. Take $Q_1$ to have the rows of $Q_0$ in order
$$
 (15,11,4,13,3,1,10,12,5,2,6,14,9,0,7,8).
$$
Use column zero in each. Each table gives 27 projective products of distinct columns, with no overlap. Enumerating the $\binom{16}{h}$ possible $H$ for $h=2,4,8$ gives respectively 120, 0, 0 cases where both reference classes have width $16/h$. In each of the 120 cases the joint outside classes are singletons. Thus if an orbit survives with $h=2$, each label fiber has eight columns. An initial class outside the two anchor groups can contain two groups, but then a pair of columns in some fiber distinguishes them. The other 14 inner factors can be arbitrary.

Run this check from the repository root. It tests the hypotheses on the example, independently of the discovery algorithm.

~~~sh
python3 -B - <<'PY'
from itertools import combinations
import sys
sys.path.insert(0, "artifacts/h-geometry")
from blocks import switched
Y = range(16)
p = (15,11,4,13,3,1,10,12,5,2,6,14,9,0,7,8)
Q = [[[switched(y,j) for j in Y] for y in order] for order in (Y,p)]
def norm(v):
    return tuple(s*v[0] for s in v)
def products(q):
    return {norm([row[j]*row[k] for row in q]) for j,k in combinations(Y,2)}
P, T = map(products, Q)
assert len(P) == len(T) == 27 and not P & T
for h in (2,4,8):
    count = 0
    for H in combinations(Y,h):
        C = [[j for j in Y if len({q[y][j]*q[y][0] for y in H}) == 1] for q in Q]
        if all(len(c)*h == 16 for c in C):
            count += 1
            labels = {tuple(norm([q[y][j] for j in c]) for q,c in zip(Q,C))
                      for y in Y if y not in H}
            assert len(labels) == 16-h
    assert count == (120 if h == 2 else 0)
    print(h, count)
PY
~~~

For a boundary take all $Q_b$ equal to Walsh with identical row ordering. Every column product is shared. At $h=t$ the entire table can have a linear orbit and the test need not cut. The [two Walsh stage algorithm](../kh-sprint-2026-12-19/h1/two-walsh.md) covers that particular case. It remains open here how to handle arbitrary aligned inner Hadamards or independent outer Hadamards with both partitions hidden.
