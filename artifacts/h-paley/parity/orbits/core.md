## A stronger test for a whole subgraph inside one orbit

**Claim.** At any nonuniform four-row history the unsigned subgraph
formed by one projective orbit of unordered five-point sets is
2-degenerate. In particular it cannot by itself support even a
minimum-three subgraph. A single list of three can still occur, as at
67. The proof uses the deletion-class argument and two finite checks.

Work first in characteristic greater than three. Suppose a nonuniform unsigned
minimum-three subgraph is contained in one orbit of unordered five-sets.
At least one side has a nonzero moving vector. On that side at most two
field labels are equianharmonic. A vertex at any other label has at least
three neighbors, so its anchor parameter must be generic by the one-class
bound. The generic triple calculation in `orbit_refine.py` forces all
five absolute moments to have the same nonzero value $w$. Thus the
moving vectors on *both* sides are now nonzero. A harmonic parameter
cannot participate, by the one-class bound again. There must be an edge
with both endpoint parameters generic. Choose such an edge as the source
$S=(\infty,0,1,c,z)$.

The following finite test intentionally permits impossible configurations.
Its nodes are the 120 possible permutations $p$ of source indices to
target indices. Any such permutation determines at most one oriented
edge since the three preimages of $\infty,0,1$ fix the projectivity. An edge
may be represented more than once. If an actual subgraph exists we retain
*every* representative of each of its edges in the following argument.

* Choose the five free source tournament signs and five signs of the
  moments. For $w=4$ use the transport formula unchanged. For any other
  $w$ use magnitude one in the test. Indeed a nonsquare map with
  $D_i\ne0$ somewhere could preserve the common absolute value only if
  $|W_i-2D_i|=|W_i|$, forcing $W_i=D_i=\pm4$. All other successful
  comparisons are homogeneous. Each $D_i$ is zero or $\pm4$ since the
  four terms in it multiply to $(-1)^6=1$ by skew symmetry. Keep the
  permutations matching the exact source history.
* Let $E$ be the set of source deletion indices whose remaining four marks
  have equianharmonic cross ratio. It is a subset of the first three
  indices since the source edge has generic endpoints. In fact $|E|\le1$.
  If two deletions were equianharmonic, normalize their common three
  marks to $\infty,0,1$. The other two would be the two roots of
  $t^2-t+1=0$. Every permutation of the common triple preserves
  that pair setwise, hence acts on all five marks. The remaining
  three deletions would all be equivalent. A generic parameter could
  then arise from only one deletion class, precluding the generic
  minimum-three vertex. Thus try the empty set and three singletons.
  When testing one endpoint of the image by $p$, let $j=3$ or
  $4$ be the omitted target index, counting from zero. The fixed label is
  the other of these two indices. Discard candidate neighbors whose signs
  for the fixed label relative to $0,1$ differ from those in the image.
* If $p^{-1}(j)\in E$, the fixed label must have signs $(-,+)$ since
  $u^3=-1$ and $u-1=u^2$ there. The
  only deletion class is covered by $A_4 p$, where $A_4$ acts on the
  four target anchors fixing $j$. If $p^{-1}(j)\notin E$, an actual
  minimum-three vertex must be generic. Write $K$ for the Klein four
  on those anchors. The candidates then lie in $Kp\cup K\rho p$ for
  some $\rho$ exchanging $j$ with another target index $i$ and cycling
  the other three indices. Require $p^{-1}(i)\notin E$. This follows
  from the deletion-class argument applied with the image by $p$ as
  the new source. Equivalent deletions give the same candidate labels.
  For each distinct actual neighbor at least one of its representatives
  lies in this one union.
* Repeatedly remove permutations for which, at either endpoint, no such
  choice has at least three remaining permutations. Every representative
  of each edge of the hypothesized subgraph survives by induction. In
  particular the identity survives.

The replay in `check_single_core.py` performs this elimination with
integer bit sets. For each magnitude it tests $32\cdot32\cdot4=4096$
cases. The identity survives in **none**. This contradiction proves
the claim. To check all finite steps together, run

~~~sh
python3.11 -B orbit_check.py
python3.11 -B orbit_refine.py
python3.11 -B check_single_core.py
~~~

Characteristic three uses the extra argument in `char3.md`. There is
at most one exceptional deletion because its cross-ratio orbit is a
singleton. At the exceptional parameter the full stabilizer is $S_4$,
but the candidates tying a given extension still come from the
square-determinant $A_4$ by that argument. The same test applies.

At threshold four the result yields a further necessary condition even
if many projective orbits occur in a graph. Every nonempty subgraph
whose edges all belong to a single orbit can be peeled at threshold three
when the history is nonuniform. It does not follow that the union peels.
At 1307 the history $(163,163,166,159,27)$ has a degree-three graph
on the two copies of $\{5,328,523,785,980,1303\}$ with edges from
three projective orbits. A residual question is whether two or more
orbits can jointly sustain minimum degree four at one nonuniform
history.
