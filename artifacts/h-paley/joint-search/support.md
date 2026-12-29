# Require alternatives at every triple projection

Combine the [four-projection search](peeling.md#a-different-bound-from-the-four-triple-projections) with [whole-configuration separation](whole.md). One large extension list is cheap if another triple can be used to recover a missing position. This gives a smaller target for the same search problem.

## Conditional statement

Use the [marked prime template](width.md) and the indexed exact-real [batch algorithm](../batch.md). Fix $k=7$ or $8$, $k\le q$, and assume every ordered $k$-panel is identified up to square-affine symmetry by its full histogram. Write $h=k-4$, $1\le N<q$ and take the [whole exclusion budget](whole.md#strengthened-reduction) $D=4080\Psi+2$ or $14490\Psi+3$ respectively, where $\Psi=\sum_{m\le N}\psi(m)$ for the Dedekind psi function.

For a fixed ordered four-row history use a hyperedge for each matching normalized assignment. Its four vertices are the normalized triples obtained by deleting one position, retaining the position names. At each vertex group extensions by the three root signs of the missing label in that triple's coordinates. A star consists of $h$ edges in one such group with all $\binom{h+4}4$ invariants separated through level $N$. Require each edge to belong to at least one star at **each of its four vertices** within the family. There is a largest such family $F$ since unions preserve this condition. It is defined separately at each history.

For one ordered projection, count all stars in $F$, summing over normalized triples and signs. Let $P_h$ be the maximum over histories and projections. Define $P_{2\mid h}$ analogously counting unordered pairs of edges in a common star, each pair just once per projection regardless of the number of completions. Either orientation can be handled by permuting positions. Consequently $P_h$ is at most twice the corresponding single-orientation whole count in [the earlier bound](whole.md). The following work bounds apply.

| Rows | With the [preprint incidence bound](arithmetic.md#two-pencils-of-lines) | With the older incidence theorem |
|---:|---|---|
| 8 | $\widetilde O(q+LN^8+\min\{P_4,P_{2\mid4}^{13/8}\})$ | Replace $13/8$ by $18/11$ |
| 7 | $\widetilde O(q+LN^6+\min\{P_3,P_{2\mid3}^{21/16}\})$ | Replace $21/16$ by $29/22$ |

For example $P_{2\mid4}=\widetilde O(q^{8/13})$ would suffice at eight with the first incidence estimate and $N=\lfloor q^{1/16}\rfloor$. Neither the moment estimate nor uniform identification has been proved.

## How to find a search order

Build the hypergraph on all triples of the $k$ observed positions, and all matching four-position assignments, in $\widetilde O(q)$ as in the [projection search](peeling.md#a-different-bound-from-the-four-triple-projections). Now a group at a vertex also fixes the extra position. At a given triple and extra position, normalize the first two triple labels to $0,1$ in square order. For an extension, signs always refer to this frame. Each incident edge determines one distinct missing label there.

Whenever a group has between one and $D$ remaining edges, remove them and record the corresponding proposals from the triple to the extra position. Such a group triggers at most once. This leaves at most $8D$ proposals per triple and target. A queue and four incidence references per edge suffice. Keep every residual edge, including ones failing separation. Keep isolated vertices. Repeatedly remove a minimum-degree vertex of this residual hypergraph and give it ownership of all its remaining edges. Denote the original residual degree by $d(x)$ and the owned degree by $d_+(x)$.

In a true assignment each removed edge gives an implication from its three source positions to its target. Take an inclusion-minimal set of positions from which repeated implications give all $k$. It has at least three members. Every quadruple within it is residual, since an implication inside the set would allow deleting its target. Among the triples within this set take the first vertex $x$ in the ownership order. It owns every edge extending it within the set because all four projections of each such edge also lie within the set. For a set of size three this step needs no edges.

Try all plans at constant overhead. Guess the initial triple and its labels, complete the minimal set from its owned edges, then apply the recorded proposals in order. Each list has size at most $8D+d_+(x)$. The unique square-affine transport back to the current labels is determined by the ordered source triple. Reject repeated labels. Use [full marginal uniqueness](residual.md#use-the-last-two-positions-separately) to test the penultimate list before requesting the last one. Even a wrong injective prefix admits at most one successful penultimate label. Batch by plan and stage, verifying the full histogram at the end. Besides setup the resulting work up to logarithms is
$$
       O_k\left(\sum_x (8D+d_+(x))^h\right).
$$

## Why the smaller moments pay for the search

Every nonempty residual group has size $s>D$. For analysis only, mark edges on which the five four-point subsets of the border and the four row labels are separated. Marking is independent of the projection. Given any marked edge, extend it greedily at any of its four vertices. Use the **original residual group** there. At most $D$ choices are forbidden per step, including all unmarked edges, since all five of their slots occur in the whole test. Each extension therefore gives another marked edge. Thus the marked residual edges support each other at all four projections and lie in $F$. No modular tests are needed by the algorithm.

Starting from the empty choice in such a group yields at least $(s-D)^h/h!$ stars. Summing $s^h\ll_h D^h+(s-D)^h$ with constantly many signs and target positions per vertex, and $O_k(L)$ vertices, gives the bound using $P_h$.

For the second bound the same construction supplies at least
$$
             (s-96\Psi)(s-840\Psi-1)
$$
ordered pairs in each nonempty residual group, each extendable to a full star by the remaining greedy steps. This counts each order at most once before extension. Both factors are bounded below by constant multiples of $s$ since $s>D$. Dividing by two counts unordered pairs. Summing squares over the constantly many groups per vertex gives
$$
       T=\sum_x d(x)^2\ll_k P_{2\mid h}.
$$
Here even unmarked edges were charged in $s$, so no $LD^2$ error is needed. The [induced incidence bound](peeling.md#a-different-bound-from-the-four-triple-projections) still applies to the residual graph. It gives $\Delta=\max_x d_+(x)\ll T^{5/16}$, or $T^{7/22}$ with the older incidence bound. Thus $\sum_x d_+(x)^h\le\Delta^{h-2}T$. Substitution proves the table since $D=O_h(N^2)$.

## Boundary at the border

The four projections all retain the marked border. Permuting the anchor frame of a star carries the moving point along. It does not supply a star in which the old border varies instead. With five distinct invariants each omitted point is individually distinguished by the other four, so a projective automorphism preserving this five-set must fix every point.

For example take the [34231 star](whole.md#a-boundary-for-the-new-exclusion) and $z=142$. The map $x\mapsto (1/x-7424)/(1-7424)$ sends zero to infinity and the old border to 9081. The new anchors are $0,1,27820$. With these three anchors fixed, only 9081 gives the transformed history $(4274,4270,4273,4283,39)$, even before imposing signs. If the third anchor is allowed to change, $c=868$ and $z=22448$ also work. Check from this directory with

~~~sh
python3 -B - <<'PY'
from separated import Field
q = 34231
f = Field(q)
key = f.key(27820, 9081)
assert key == (4274, 4270, 4273, 4283, 39) == f.key(868, 22448)
print([z for z in range(2, q) if z != 27820 and f.key(27820, z) == key])
PY
~~~

This tests what can be inferred from a single star. It leaves open a separate implication for families with recursive support.
