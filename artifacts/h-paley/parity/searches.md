# Exact prime-field searches

Use the [marked prime Paley convention](../../../docs/hadamard-paley.md#what-we-know-and-what-we-read). All field ranges are half-open and include just primes congruent to three modulo four. The computations use integers. They enumerate properties of particular graphs, independently of the cost to decode a single input.

## What is an edge?

Use $0,1,c,z$ in that order, with distinct labels. The edge is the **ordered pair** $(c,z)$. The five integers of the unsigned key are the four core common-positive counts $T$ on $01c,01z,0cz,1cz$, followed by the core fourth product sum $G$. In this file write
$$
                 X_i=8T_i+7-q\ (1\le i\le4),\qquad X_5=G+1.
$$
Thus $X$ gives the restored moments, in order of the **omitted** marks $z,c,1,0,\infty$. Some of the orbit proofs use the reverse order. Balance means $X=0$. The signed key also fixes $\chi(c),\chi(c-1),\chi(z),\chi(z-1),\chi(z-c)$.

A part of the graph is a choice of omitted mark, with the [ordered deletion coordinate](border.md#statement) as vertex. The first two parts are just $c,z$. Use separate copies of each part at each key. At threshold $r$ repeatedly remove edges incident with a vertex of current degree below $r$ in any tested part. For *separated partners*, instead require a neighbor at the same vertex such that on the four retained points and the two alternatives, all 15 four-point invariants are distinct. Iteration ends with the largest family satisfying the condition. The counts below are numbers of surviving **edges** unless otherwise indicated.

## The signed census

[project.cpp](project.cpp) checks full histories in all fields of the given sizes. It uses the [shared cubic and fourth tables](panel.hpp) and these steps.

1. Normalize the three anchors $0,1,c$ in all six affine orders. Compute the lists only at the least third label, keeping one transport to each possible image. The scale may be nonsquare. At fixed signs both diagonal corrections and twists are determined. Hence a tie transports both ways by the [transport identity](orbits/orbit.md#transport-with-the-diagonal-retained). The generator checks the resulting keys and total frame count.
2. For each representative, partition extensions by the three triple values and three extension signs. Test $G$ in repeated groups, transport repeated full lists and sort by signed key. Missing singletons cannot contribute to any test because the first part is always included.
3. Within each key construct the projection coordinates and, for each projection, the coordinate of the fifth point after normalizing three of the four retained ones. For omission of the old infinity these two values are $c(z-1)/(z(c-1))$ and $c/(c-1)$. Use all combinations of four points when testing partners. A nonempty result at threshold $r$ on at least two parts needs at least $r^2$ edges by simplicity.

The output line `survey` gives $q$, normalized assignments $(q-2)(q-3)$, edges in repeated first-part lists, unordered pairs in those lists, and such pairs passing the 15-invariant test. It then gives the seven columns below, followed by the same seven with balanced histories omitted. With `--details`, `edge` lists the repeated edges and `kept` gives each survivor by zero-based test index.

| Scope | Min 2 in 2 parts | Min 2 in 4 | Min 2 in 5 | Separated in 2 | Separated in 4 | Separated in 5 | Min 3 in 5 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Edges at $7\le q<50000$ | 1386906 | 90552 | 90552 | 108 | 0 | 0 | 0 |
| Edges there outside balance | 1383114 | 87492 | 87492 | 108 | 0 | 0 | 0 |
| Primes with survivors among 2582 | 2547 | 625 | 625 | 3 | 0 | 0 | 0 |
| 8191 | 312 | 0 | 0 | 0 | 0 | 0 | 0 |
| 26111 | 696 | 240 | 240 | 0 | 0 | 0 | 0 |
| 131071 | 1440 | 0 | 0 | 0 | 0 | 0 | 0 |
| 524287 | 2556 | 0 | 0 | 0 | 0 | 0 | 0 |

The small interval includes 7 and 11 in addition to the [earlier 2580-prime range](../joint-search/whole.md#check-all-slots-and-keep-the-history). It contains 756,360,744 unordered pairs in signed lists, of which 590,517,672 pass the local 15-slot test. The table counts directed incidences *after* requiring support.

The fifth projection did not reduce the final counts below the four-part result in these tests. It can be nontrivial. At $q=31$, $(2,7)$ and $(20,28)$ have the same signs and history, and the fifth coordinate is 15 for both. The old border can then be 2 or 19 in this frame. At 151 the edges $(12,83),(89,57)$ share coordinate 119 and give old borders 56 and 140. For a one-orbit example at 743 and a three-orbit history at 3299 see the [classification](symmetry.md).

### The remaining six-cycles

All 108 separated survivors in the first two parts are accounted for by three small constructions. In each row put $f(t)=t/(t-1)$. The edges are $(a,f(b))$ for $a,b\in A$, $a\ne b$.

| $q$ | $A$ | Signs | Restored $X$ | Different invariants among 126 |
|---:|---|---|---|---:|
| 4663 | 2452, 4617, 4628 | `--+--` | $(88,88,-16,-16,-24)$ | 64 |
| 31667 | 7487, 15386, 17733 | `-+-+-` | $(-68,76,12,-84,12)$ | 66 |
| 41023 | 12020, 17483, 34163 | `++++-` | $(16,-16,-56,272,-56)$ | 66 |

This is $K_{3,3}$ minus the matching given by $f$, hence a six-cycle. Every adjacent pair passes the 15-slot test. The entire set of nine marks has a projective involution swapping sides and permuting the anchors. In particular labeling two four-subsets by an anchor triple together with $a$ or $f(a)$ gives the same invariant. The six edges split between three unordered projective orbits with two edges apiece. Apply $x\mapsto1-1/x$ simultaneously zero, one or two times, and optionally swap the two positions. This gives six histories per prime and six edges per history. The [physical replay](projections.py) checks these statements and compares the 108 edges with the detailed output. This is the reason for asking about separation [on a cycle](walks.md) instead of testing only adjacent pairs.

## Unsigned tests near balance

The [previous complete sweep](../joint-search/peeling.md#how-many-proposals-are-actually-needed) checked every unsigned history at threshold four up to 50000 starting at 19. It found only balanced survivors. The following extensions use the first two parts only and cover **specific ranges of histories**. The [generator](slices.cpp) emits all first-part lists of length at least three for each specified condition. The [reader](slices.py) checks the original intersections and then peels, starting at threshold three. For each history either every edge is in the chosen slice or none is. A shorter first-part list cannot contribute.

| Mode | Condition | Field range | Primes | Edges in emitted lists | Primes at min 3 | Primes at min 4 |
|---|---|---|---:|---:|---:|---:|
| `twin` | $X_1=X_2$ | $[19,100000)$ | 4805 | 615036 | 120 | 48 |
| `opposite` | $X_1=-X_2$ | $[19,100000)$ | 4805 | 553781 | 118 | 48 |
| `three` | $\lvert X_1\rvert=\lvert X_3\rvert=\lvert X_4\rvert$ | $[19,100000)$ | 4805 | 242436 | 120 | 48 |
| `near` | $\lvert X_i\rvert\le8$ for $i=1,3,4$ | $[19,200000)$ | 9003 | 61922 | 189 | 68 |
| `near` | same | $[200000,250000)$ | 2041 | 5361 | 34 | 14 |
| `nearest` | $X_1=X_2,\ \lvert X_1\rvert\le4$ | $[19,200000)$ | 9003 | 58185 | 189 | 68 |
| `nearest` | same | $[200000,250000)$ | 2041 | 5248 | 34 | 14 |

All threshold-four survivors in these slices are balanced. The modes overlap, so counts should not be added across modes. The two `near` rows together with `nearest` cover **every history having at most one nonzero triple moment**, up to transposing $(c,z)$, regardless of $X_5$. If $X_1$ or $X_2$ is the only nonzero triple, order it second, which gives `near`. If $X_3$ or $X_4$ is nonzero, the first two vanish, giving `nearest`. Transposing only interchanges the two parts of the graph, preserving its minimum degree. This coverage is for survivors at thresholds three and four since the generator elides shorter lists.

**Coverage correction.** Reversing $(c,z)$ swaps only $X_1,X_2$. The last three entries do not move. Thus `near` alone misses $(0,1,4,21)$ at $47$ with $X=(0,0,0,16,0)$. It also misses $(0,1,2,8483)$ at $200087$ with key $(25010,25010,25010,24973,-1)$. The additional `nearest` run through 250000 closes the coverage gap for this class. The reader uses reversed keys to identify the right-hand vertices for peeling. Inserting a reversed edge with its reversed key does not assume that arbitrary permutations of the four labels preserve an unsigned history.

Here is the full list of nonuniform survivors at threshold three among the indicated slices. The key is represented by $X$ and the counts are per displayed key.

| $q$ | $X$ | Edges |
|---:|---|---:|
| 151 | $(0,8,0,0,0)$ or $(8,0,0,0,0)$ | 12 each |
| 251 | $(-12,-12,12,-12,12)$ or $(12,12,12,-12,12)$ | 20 each |
| 479 | $(0,-32,0,0,0)$ | 9 |
| 1307 | $(4,4,28,-28,28)$ | 18 |

In particular a general proof for threshold four cannot simply use threshold three. The [one-orbit obstruction](orbits/core.md) is compatible with the last example, which uses three projective orbits. The [parity law](arithmetic.md) explains the necessary factor of 32 **once balance is given**. None of these finite tests proves that pruning forces balance for every prime.
