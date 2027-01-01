# Make all five deletions available to the decoder

The [four-projection argument](../joint-search/support.md) keeps the marked border in every triple vertex. It correctly points out that a single star need not have a counterpart obtained by varying the old border. We can instead **use the missing counterpart to infer where the old border is in a new frame**. This gives five choices of projection at the same search cost.

## Statement

Use the [prime Paley promise](../../../docs/hadamard-paley.md#what-we-know-and-what-we-read) and the indexed exact-real model. Let $k=7$ or $8$, $k\le q$, and assume full identification of every ordered panel of $k$ distinct finite rows up to square-affine equivalence. Put $h=k-4$.

Take an oriented frame $(\infty,0,1,c,z)$. Fix all five signs
$$
     \chi(c),\ \chi(c-1),\ \chi(z),\ \chi(z-1),\ \chi(z-c)
$$
and the five restored four-mark product sums (one for each omitted mark). This is a [four-row history](../joint-search/packed.md) with signs. Regard the pairs $(c,z)$ fitting it as edges of a five-partite hypergraph. Each edge has these five vertices in separate parts, indexed by the omitted mark:
$$
 \begin{array}{c|ccccc}
     \text{omitted}& z&c&1&0&\infty\\ \hline
     \text{coordinate}&c&z&z/c&(z-1)/(c-1)&c(z-1)/(z(c-1)).
 \end{array}                                                    \tag{1}
$$
A projection fixes the other four marks up to a projectivity of square determinant. To study extensions there, renormalize three of those four to $\infty,0,1$ by such a projectivity. The order of the three can be chosen once per part. A star means $h$ distinct edges incident to that vertex with the [whole separation condition](../joint-search/whole.md#strengthened-reduction) through level $N$ on these four fixed and $h$ additional projective points.

In each such graph take the largest subfamily in which each edge belongs to a star at **all five** of its vertices. Unions give existence. Define $P_h^*$ to be the maximum number of stars there in one part, summed over its vertices, maximizing over graphs and parts. Let $P_{2\mid h}^*$ count unordered pairs contained in at least one such star in the part, once per pair, with the same maximum. These quantities are bounded by the corresponding four-projection quantities. To see this, use a retained mark as infinity, so that the chosen projection varies one of the finite positions. All edges still have one common signed history, and those surviving five tests also survive the four retaining that infinity.

With $L$ the largest normalized triple list and $1\le N<q$, search work including setup is
$$
 \widetilde O\!\left(q+L N^{2h}+
       \min\left\{P_h^*,\, (P_{2\mid h}^*)^{1+(h-2)\theta}\right\}\right),
       \qquad \theta=5/16\text{ or }7/22.                      \tag{2}
$$
Use $5/16$ with the [cited preprint estimate](../joint-search/arithmetic.md#two-pencils-of-lines) and $7/22$ with the older theorem. As before this gives [deterministic completion](../completion.md) and the target sign selection for this promise if the extra terms fit in near-linear work. Neither uniform identification nor the residual bound is assumed to be known.

## Changing which row plays infinity

Augment the observed panel by the marked all-positive row. Denote its position by $*$, initially at infinity. Record $W(S)$, the row product summed over the $q+1$ restored columns, for every even set of positions, including those containing $*$. These data contain all the original Walsh coefficients since $*$ may be added to an odd set. A fixed number of full row reads suffices.

For finite labels put $T_{ij}=\chi(j-i)$ and set $T_{\infty j}=1$ for finite $j$, extending by skew symmetry with zero diagonal. Negating the infinity column of the restored matrix gives $T-I$, which has the same even moments. Guess the entire skew sign array on the $k+1$ positions, with $T_{*j}=1$. There are constantly many guesses. The signs are for enumeration, with no presumption that the diagonal column is recognizable.

For a projectivity $f$ of square determinant there exist row signs $r_i$ with
$$
             T_{f(i),f(j)}=r_ir_jT_{ij}.
$$
Indeed use $v_x=(x,1)^t$ and $v_\infty=(1,0)^t$. Then $T_{ij}=\eta_i\eta_j\chi(\det(v_j,v_i))$ where only $\eta_\infty=-1$. Comparing determinants after applying a matrix for $f$ gives the formula. It extends to $T-I$ because $r_i^2=1$. Therefore
$$
          W(f(S))=\left(\prod_{i\in S}r_i\right)W(S)               \tag{3}
$$
for every even set, since column factors cancel and columns permute.

Send a chosen position $a$ to infinity. Take $r_a=1$ by a common sign adjustment. Now $r_i=T_{ai}$ for all the others. For a second and third position $b,c$ use the order making $T_{ab}T_{ac}T_{bc}=+1$. This ensures that the unique projectivity sending $(a,b,c)$ to $(\infty,0,1)$ has square determinant. The product of those three skew entries changes by the determinant character under a general projectivity, and the target product is positive. This proves that all new signs and moments are determined from the guess and the observed data **before any labels are known**. The calculation can be repeated in any subframe. On a position subset, only the signs within the subset enter.

Consequently two restrictions to the same four positions with the same prescribed orientation are equivalent by a square-determinant map exactly when their ordered cross-ratios agree. The order can be arbitrary but must be the same on both sides. Equality of the triple orientation ensures that the unique map is allowed. Normalizing the first three retained positions in the order used in (1) gives the displayed ratios, regardless of the determinant for computing the coordinate. The actual search uses the square-determinant order. In particular, when the old infinity is missing, the coordinate is the ordinary cross-ratio of **four finite labels**.

## The search

Work separately on each guess. On every four positions make a vertex for each normalized four-mark assignment matching its transformed signs and even moments. Normalizing three positions to $\infty,0,1$ leaves at most $L$ choices by the triple table. On every five positions make hyperedges from their normalized assignments with the prescribed signs and all five moments, incident to the five restrictions. Any pair of four-subsets sharing three positions gives at most $L^2$ trials by normalizing their overlap. The [two tables](../joint-search/arithmetic.md) test the remaining moments. Total setup is $\widetilde O(q)$.

At a four-mark vertex group incident edges by extra position. There is no additional sign split since it was already guessed. Use the [same cutoff](../joint-search/support.md#conditional-statement) $D=4080\Psi+2$ for $h=3$ or $14490\Psi+3$ for $h=4$. Whenever a group has between one and $D$ remaining edges, record its extensions as proposals and remove those edges. A group triggers at most once. Now repeatedly remove a minimum-degree vertex of the residual hypergraph, assigning it ownership of all remaining edges there. Include isolated vertices. Write $d(x)$ for the degree at the start of this ownership pass and $d_+(x)$ for its owned part.

In a true assignment the first pass supplies implications from four positions to a fifth. Choose an inclusion-minimal set of positions generating all $k+1$ under these implications. It has at least four members. All five-subsets of this set are residual, else the target could have been removed. The earliest removed four-subset $x$ within the generating set owns all its extensions inside that set. Try all such plans at constant overhead. Start with the labels of $x$ in its own frame. Add the other generators from its owned lists. Apply the proposals in the remaining order. Every proposal can be transported using three of its source marks and checking the fourth. The old $*$ need not be among the generators.

In this initial frame one of the starting positions plays infinity throughout. Reject repeated labels and incorrect transformed signs. Equation (3) supplies the full target histogram on any prefix containing this infinity by passing to ordinary finite-row moments and using Walsh inversion. If a guessed target does not give a valid histogram, reject it. With $k-1$ projective positions fixed there are $k-2$ finite anchors. Among candidates for the next position at most one passes the full marginal test, even for an incorrect prefix. Otherwise swapping two such candidates in a $k$-row panel contradicts the identification assumption by [cell symmetry](../joint-search/residual.md#use-the-last-two-positions-separately). Use the [batch test](../batch.md) at that step, before extending to the final position. Finally send $*$ to infinity and the first two physical rows to $0,1$ in square order. Verify the actual original data in one last batch. Subtract the single restored all-positive column from the prescribed full histogram when using a core-only test. The same subtraction applies to transformed prefixes where the temporary infinity is a different mark. The remaining freedom fixes infinity and is exactly the allowed square-affine symmetry.

## Cost

The number of sequential choices before the last step is $(k+1)-4-1=h$. A list costs at most $D+d_+(x)$ trials. By marginal uniqueness the last step costs at most one more list per prefix of length $k-1$ in projective positions. Thus, besides setup, the cost up to logarithms is
$$
                    O_k\left(\sum_x(D+d_+(x))^h\right).
$$

Every nonempty residual group has size $s>D$. Mark an edge when its five four-point invariants are separated through level $N$. This definition is projectively invariant. In any of the five parts normalize its four retained marks and reuse the [pole count](../joint-search/whole.md#strengthened-reduction). Each marked edge extends greedily to a star in that group with at most $D$ forbidden choices per step. Every edge in a separated star is itself marked. Thus marked edges survive the five-way star condition at one common history and sign pattern. No modular test was performed by the search.

The [same counting inequalities](../joint-search/support.md#why-the-smaller-moments-pay-for-the-search) apply. Each nonempty group yields at least $(s-D)^h/h!$ stars. It yields at least $(s-96\Psi)(s-840\Psi-1)$ ordered pairs extendable to a star, counting each order once, hence $\gg s^2$ such pairs. There are constantly many choices of positions. Consequently
$$
 \sum_x d_+(x)^h\ll_k LD^h+P_h^*,\qquad
 R=\sum_x d(x)^2\ll_k P_{2\mid h}^* .
$$
For the second estimate in (2), any subgraph on $s$ vertices has $O_k(s^{11/6})$ edges, or $O_k(s^{15/8})$ with the older result. For each five-set choose any local infinity and just use the four projections retaining it, exactly as in [the induced incidence bound](../joint-search/peeling.md#a-different-bound-from-the-four-triple-projections). With $\Delta=\max_x d_+(x)$ and $s$ current vertices at attainment, $s\Delta^2\le R$ and $\Delta\ll_k s^{5/6}$ or $\ll_k s^{7/8}$. Hence $\Delta\ll_k R^\theta$. The bound $\sum_x d_+(x)^h\le\Delta^{h-2}R$ completes (2).
