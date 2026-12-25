# Independent review of the freely chosen inner basis

**Verdict.** I support the [budget theorem and examples](../../shared/theory/gauge-frontier.md) under the specified joint, two-product encoder. I checked the [initial text](../initial/shared/theory/gauge-frontier.md.txt) and the revised text. The revision makes the row partition, rational data assumption, maximizing multiplier and failure of slope-dependent basis selection explicit. I found no remaining error in the stated theorem.

| Evidence | SHA-256 |
| --- | --- |
| Initial text | `65f063d0ace25d8a98c0ab8da59d2076a0df9f3bd4eb31982fd97c069035f915` |
| Reviewed revision | `e8467a41ebc6ad3292b3bf6cf97b4a828fa4d1b21c498c90b028860d5fbabb84` |
| [Criterion revision](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) | `6604f41b54b8110c2d62680f9845f556a04f2d1467188832aceee4ae2ca6ce92` |
| [Related one-channel example](../../shared/theory/many-columns.md) | `f4cc5adcf907c9e64c935b17a2a8dee940729d3901dd402403e78397a6601c6a` |

## What the proof establishes

**Orbit.** With $B=[B_1\ B_2]$, take $a=\operatorname{rank}A$, $d=\operatorname{rank}B$, $c=\operatorname{rank}AB$. The map $Y'z\mapsto Bz$ pairs $d$ dimensions, including $d-c$ dimensions in the first-factor kernel. Extending along that kernel adds $k-a-(d-c)$ dimensions. Lifting the missing image directions adds $a-c$. These give $k$ independent vectors on each side, also at zero ranks. Hence (1) describes precisely the common inner orbit. Transformation rules must see only the transformed data and the mode. Bounds on $G$ itself would require the supplied factors again.

**Fixed law.** Disjoint complete row blocks make the two squared losses additive. For a fixed private coupling $\gamma$, a zero column has zero mass in every transport. The other columns normalize to conditional distributions that can be sampled independently given the private pair, preserving both losses and one shared weight realization. The converse follows by taking the appropriate marginals. This step needs the freedom to couple all prescribed block laws.

**Finite dual.** After eliminating each row price, every normalized column potential is feasible. Subdividing by *all* pairwise comparisons for each word gives pointed cells. A line in any such cell would preserve every pairwise difference and the fixed root value. Finite transport duality supplies an attained optimum and the maximizing face in a cell contains a vertex. The tight differences there connect all nodes, so a labeled spanning tree recovers the potential. Redundant trees and ties off the active minimum cause no loss. This covers zero masses and the one-node case.

**Budget test.** At fixed mode, basis and $\gamma$ the loss image is a compact polytope. Adding the positive quadrant gives a closed convex upper set. Strict separation uses nonnegative coefficients. If $b$ is too small, the strictly positive gap to the minimum second loss defeats any finite $x$ at a sufficiently large finite multiplier. The same mode and basis must work for every multiplier. At a passing sample the support minimum minus $\lambda b$ is concave and piecewise linear. Its left and right derivatives are the largest and smallest second costs among minimizers, each shifted by $-b$. The two tie optima therefore bracket $b$ at a positive maximizer. At zero, the minimum second cost suffices. Interpolating the transport tables preserves their common margins.

**Complexity and attainment.** There are at most $2k^2+r+3$ scalar variables for (1), the private table, the multiplier and the two budgets. Here $r$ counts the Cartesian product of the active private supports. For fixed $k,r$, polynomially many explicit predicates and the stated polynomial size and degree bounds, refining sign conditions a fixed number of times remains polynomial. Retain zero signs for ties and strict domain boundaries. Quantifier elimination can then exclude a violating multiplier before projecting out the common choices. This argument requires polynomial work to generate the active lists on the cells. The rational input restriction matters since many independently algebraic coefficients of degree two can generate a field of unbounded degree. I checked the reduction analytically. I did not implement general quantifier elimination or benchmark recovery.

Every nonempty fiber is an upper ray whose finite endpoint can be retested. Finite deterministic books and modes give finitely many loss pairs. Compact factors with closed law graphs also suffice. In the clipped scalar example the first-task factors have positive probability of both being nonzero at every finite $g>0$, since their two nonzero marginal probabilities sum to more than one. For $g\ge1$ the first excess is $1/(9g)$ and the second loss is $1/4$. Swapping tasks excludes equality at the second threshold.

## Boundary cases

* In the image example one of the two absolute center tests is at least one, exceeding $3/4$. All alternatives cost $1/4$ on each product. In the joint-kernel example the center tests require $s\ge5/8$ and $s\le1/4$ simultaneously. The two given inverse bases attain opposite endpoints. At $x=b=1/32$ every slope passes if allowed to pick the better endpoint, yet every single basis has a loss of at least $1/16$ on one task. This excludes exchanging the basis and multiplier quantifiers.
* The nuclear projection inequality gives equality for an actual law exactly when $Z=P$ almost surely. A sharp infimum can lack such a law. For example, take $A=2$, $B_1=B_2=1$, domain $X>2$, singleton $U=V_2=1$ and adjacent rounding of $Y_1$ on $\{0,1\}$. Then $G>1$, $\Pr(V_1=1)=1/G$, and $P=[1,\sqrt\lambda]$. The weighted loss is $1+\lambda+3(1-1/G)$, strictly above the floor $1+\lambda$ while converging to it as $G\downarrow1$.

## Exact replay

Run these commands in this directory. The checks used Python 3.15.2 with the standard library, integer and rational arithmetic, and no random seed.

```sh
python3 -I -B check_gauge_frontier.py | diff -u expected.txt -
shasum -a 256 -c SHA256SUMS
```

The [script](check_gauge_frontier.py) tests five additional transport instances and independently enumerates the four-bit joint law with means $(3,1,1,3)/4$. The five marginal equations including normalization have rank five. Every vertex has independent support extendible to a five-column basis. Enumerating 4,368 candidate supports and retaining full-rank nonnegative solutions yields 42 distinct feasible vertices and 30 distinct projected vertex pairs. In units of $1/256$, they satisfy $x\ge10$, $b\ge66$, $x+5b\ge380$, with both $(10,74)$ and $(50,66)$ attained. Convexity gives the entire lower edge.

For three private tables the script checks 94 conditional constructions by projecting back to both row tables and recomputing both losses. It compares the tree dual at six multipliers for both rows with direct transport enumeration. Integer margins suffice after scaling because a transport vertex has acyclic support and successively removing leaves gives integral flows. The sampled private tables recover both endpoints and $(30,70)$. No general grid restriction on $\gamma$ follows. The [expected output](expected.txt) also covers 50 invertible basis probes including exact ties and ten scalar couplings. The all-basis conclusions use the inequalities above.

## Settlement scope

This is partial evidence for the cited criterion. The public mode, fixed books, charged fields and uncharged joint encoder randomness are explicit. The result handles finite vector words, clipping, marginal-preserving couplings and a bounded rectangular residue encoder with no extra decoder information. It leaves open more general nesting and decoder information, separately encoded or future inputs, source-distribution codebook optimization and practical inference costs. I used the repository criterion and [scope notes](../../../../drafts/gauge-floors-op4-notes.md) for the comparison with Sao et al. I did not independently retrieve the external paper.

A useful follow-up is whether the bounded-dimension decision argument extends to many separately constrained input columns when their combined support is large but the reachable moment states stay polynomial in number.
