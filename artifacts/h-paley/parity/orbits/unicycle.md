# A single orbit needs at most one proposal per vertex

Let $p\equiv3\pmod4$ be prime. Take the [unsigned graph](../searches.md#what-is-an-edge) of **distinct ordered pairs** at one exact history, writing
$$
        W=(A,B,C,D,E)
$$
for the five restored moments in omission order $(\infty,0,1,c,z)$, the reverse of $X$ there. Suppose that **both moving vectors** $(A,B,C,D)$ and $(A,B,C,E)$ are nonzero. There is no assumption on the signs, the number of shared deletion invariants, or the stabilizers.

**Claim.** Within one full projective orbit of unordered five-sets, each connected component is a tree or has exactly one cycle. A cycle has length 6, 10 or 12. If the five absolute moments are not all equal, every component with a cycle consists of just that cycle.

Here are necessary conditions for a cycle, with a separate row for each test in the replay. Parameters $a,b$ can be signed and the rows can overlap.

| Cycle | Condition |
|---|---|
| 6a | $C=D=E$, $A+B\in\{0,8\}$ |
| 6b | $B=D=E$, $C-A\in\{0,8\}$ |
| 6c | $D=-E$, $\lvert A\rvert=\lvert D\rvert$, and either $B=C$ or $B+C=8$ |
| 6d | $W=(a,-a,a,b,b)$ |
| 6e | $W=(a,b,b,b,b)$ |
| 6f | $W=(a,b,b,-b,-b)$ with $\lvert a\rvert=\lvert b\rvert$ |
| 10 | $A\ne0$ and two of $B,C,D,E$ equal $A$, two equal $-A$ |
| 12 | $W=(a,a,4,-a,4)$ or $(a,4,-a,a,4)$, allowing $D,E$ to be interchanged |

A pseudoforest, a graph whose components have at most one cycle, admits an orientation of outdegree at most one by directing each cycle consistently and each tree towards its cycle or a chosen root. This gives one proposal per vertex for this orbit, improving on the [single-orbit degeneracy bound](core.md) under the two moving hypotheses. Conversely no subfamily of minimum degree four can be covered by just two such orbits unless **both** are unions of components with one cycle each on exactly the same occupied vertices. More generally, for $v$ occupied vertices and $e$ edges, let $r_x$ count the orbits contributing at vertex $x$. Then
$$
                  2v\le e\le \sum_x r_x
$$
for minimum degree four, by summing the single-orbit bound. If $r_x\le2$ at every vertex, equality holds throughout, every occupied vertex has degree four, and every contributing orbit in the subfamily has equality between its vertex and edge counts. In particular the history must be on the list. When the absolute moments differ every occupied vertex then receives exactly two edges from each of two orbits. If the history is off the list every nonempty subgraph in a single orbit is a forest, giving strict inequality on the right.

## Replay and proof

Use `python3 -B unicycle.py` here, with `partitions.py` and `klein.py` in the same directory. These use the Python standard library. The proof has two finite parts. The first enumerates equality patterns of field labels without any moment data. The second allows all tournament signs compatible with each pattern and tests supersets of the exact-history graphs, followed by exact linear equations on their cycles.

### All label coincidences

Choose any ordered source five-set. Each source-to-target permutation $\pi$ gives one edge by normalizing the marks destined for $\infty,0,1$ in that order. Keep all 120 representatives even when some give the same edge. The equality pattern identifies the actual field labels occurring among all 240 endpoints. The two parts of the graph still have separate vertices. Permuting the source marks changes the table only by composition on the right. The replay stores one representative per pattern by numbering each consecutive new label on first occurrence and taking the minimum code over these 120 source permutations.

For each omitted mark the six anharmonic values are the possible fourth coordinates. They have size six, three or two for ordinary, harmonic or equianharmonic parameters, respectively. See the [cross-ratio calculation](orbit.md#count-deletion-classes). When the five sets of values are disjoint, there is at most one deletion of either exceptional kind. Choose the harmonic deletion at position 4 if present and the equianharmonic one at position 3 if present. For the normalized remaining four marks in increasing source order, a permutation of the first three can place the harmonic coordinate at $-1$. This leaves a transposition fixing $-1$ and interchanging the two equianharmonic values, so the two choices can be made together. In this explanation one may regard the equianharmonic roots as named by their two orientations. The replay computes these four patterns symbolically by using disjoint alphabets and the three representative actions at $3,-1,30$ in $\mathbb F_{67}$. Only the six distinct values, the order-two stabilizer at $-1$, and the order-three stabilizer at $30$ enter.

Otherwise two deletions have the same set of anharmonic values. Normalize the three common marks to $\infty,0,1$. One of the two remaining labels is a nonidentity anharmonic image of the other. Conjugating by a permutation of the common triple gives either
$$
             c=t,\quad z=1-t,\qquad\text{or}\qquad c=t,\quad z=1/(1-t).
$$
This uses the two nonidentity conjugacy classes in $S_3$ and permits repetitions elsewhere.

Represent the marks by homogeneous pairs, for example $(1,1-t)$ for the last label in the second case. Write $[x,y]$ for the determinant of a pair of vectors. For an ordered quartet $(x,y,w,u)$ the normalized label has numerator $[u,y][w,x]$ and denominator $[u,x][w,y]$. These are polynomials of degree at most two. Every endpoint coincidence is therefore a vanishing test on an integer polynomial of degree at most four. Identical zero polynomials always give equality.

In `comparison_factors` the nonconstant comparisons are refined by repeated rational gcds into a list of pairwise coprime primitive integer factors. The replay checks each nonzero comparison has content one or two and the primitive part divides down to one by these factors. It checks the denominator $d$ in a Bezout identity $Uf+Vg=d$ with integer polynomial coefficients for each pair of distinct factors. The two lists have 19 and 27 factors. The only possible prime divisors of any denominator are $2,3,5,7,11,13,19$. Outside $7,11,19$ at most one factor can vanish for the allowed primes, since 3 has too few marks and 5 and 13 are excluded. Thus the comparison pattern is obtained either by keeping only identities or by including exactly the comparisons divisible by one selected factor. Factor division over the rationals suffices because the selected factor is primitive. If it divides a mark determinant, discard that case since marks would coincide. For the three exceptional primes simply try every $t$ and evaluate the comparisons directly. No integer factor is assumed to remain irreducible in the prime field. This gives 20 patterns after removing duplicate tables, including possible unrealizable cases.

### Supersets at fixed signs of the moments

Use the [transport formula](orbit.md#transport-with-the-diagonal-retained). For each of the 32 normalized skew sign matrices $T$ write $d_i$ for the diagonal corrections of the source, and $U$ for its unknown exact moment vector. For $f,b,l$ the three preimages of $\infty,0,1$ put
$$
  m=T_{fb}T_{fl}T_{bl},\quad r_f=1,\quad r_i=mT_{fi}\ (i\ne f),
  \quad s_i=r_i\prod_j r_j,\qquad
  W'_{\pi(i)}=s_i(U_i+(m-1)d_i).
$$
This determines the target skew signs $mr_i r_j T_{ij}$. Discard matrices assigning different signs relative to $0,1$ to any repeated field label or different full signs to repeated edges.

The goal is to put all representatives of an exact key inside one relaxed group. For a group using only one determinant character, try all signs $-1,0,1$ for the five entries inside the parentheses, the same across the sector. If $d=0$ both sectors work together. Otherwise exactly two corrections are nonzero, at $i,j$, each $\pm4$ by the sign calculation.

If an exact key occurs with both determinant characters then $U$ and $U-2d$ have equal squared norms. Writing $v_i=U_i/d_i,v_j=U_j/d_j$ gives
$$
        v_i+v_j=2,\qquad U_i-2d_i=-d_i U_j/d_j,\qquad U_j-2d_j=-d_j U_i/d_i.
$$
Hence the signs of $U$ again suffice to compute every target sign vector, using that signed swap for the nonsquare sector. At least one of $v_i,v_j$ is positive. They are integers because all moments are divisible by four. If both are positive, both equal one. This is impossible if an equianharmonic deletion occurs, as follows.

Indeed the equianharmonic parameter $t$ has order six for $p>3$, and $t-1=t^2$. Since $t^3=-1$, $\chi(t)=-1$ and the quartet has a nonzero correction, so it is one of $i,j$. Its ordinary sum is nonzero. Translating $X(X-1)(X-t)$ to remove the quadratic term gives $X^3+a$ with $a\ne0$, since $t^2-t+1=0$. Modulo $p$ the sum is minus the coefficient of $X^{p-1}$ in $(X^3+a)^{(p-1)/2}$, by the elementary power sums and Euler's criterion. This coefficient is nonzero since $3\mid p-1$ and the binomial coefficients in that row are nonzero modulo $p$. Transport changes the ordinary sum only by a sign. Thus the corresponding $U_i-d_i$ or $U_j-d_j$ cannot vanish. This is the only equianharmonic exclusion in the sign grouping.

Within each trial, all permutations in the chosen sector or sectors now predict the signs of their five restored moments. The sign at an endpoint's fixed triple must be the same whenever its label occurs, in either part. Group the edges by the five signs, keeping keys with both moving vectors nonzero. Equal occurrences of the same edge count just once. Any actual exact-history graph occurs as a subgraph of one of these relaxed graphs, including all its representatives in the chosen sector or sectors. For graphs with at least four edges the replay checks the edge count is at most the vertex count in every connected component. Smaller simple bipartite graphs are forests. This proves the pseudoforest assertion.

### Recover exact restrictions

In every relaxed component with equality, delete leaves to get its unique cycle. Any actual cycle contained in the component must be this entire cycle. Treat the entries of $U$ as five unknowns, using a sixth coordinate for constants. The replay imposes equality of the fixed triple moments whenever a left label repeats across the 120 permutations. It then imposes agreement of the five exact moments of **every** representative of every required cycle edge. These are linear equations over the integers. Repeated edges must agree even across determinant sectors.

The elimination in `span` cancels pivots by integer row operations. A pivot on the last coordinate gives inconsistency. If adjoining a row does not increase rank, its equation is forced. Exclude systems forcing either moving vector to vanish or an equianharmonic triple moment to equal four. Also exclude incompatible fixed residues modulo eight. Indeed all four triple moments are $-p-1\bmod8$ and the remaining moment is in the same class by the all-positive cell formula. The replay only needs to test forced constants from $-12$ through $12$ in steps of four.

For every remaining cycle `classify` verifies one row of the table by adjoining its equations. To test a possible tree attached to a cycle, if equal absolute moments are not already forced, impose each possible first edge out of the cycle in turn. In each consistent case still under consideration all absolute moments are then forced equal. Thus an actual attachment requires that equality.

The output counts 105 compatible tournament and pattern pairs and 64,982 distinct relaxed graphs of size at least four counted separately within each such pair. In the order $6a,6b,6c,6d,6e,6f,10,12$ the counts are $718,710,796,22,24,12,144,24$. Another 67 candidate cycles are excluded. These are counts of checks, not distinct realizations.

## Examples and limits

At 67 the orbit of $(31,43)$ contains the six directed edges between different members of $\{31,43,60\}$ and the two edges $(3,31),(31,3)$ in the same history $W=(-4,-4,-4,4,4)$. The last two are pendant edges. This gives a cyclic component with attachments, at equal absolute moments. The [ten-cycle at 743](../symmetry.md#when-the-ten-histories-agree) has alternating moments.

If a moving vector is zero the conclusion can fail. At 151 take $W=(0,0,0,0,8)$ and the following choices.

| $c$ | $z$ |
|---:|---|
| 12 | 33,62,69,83 |
| 89 | 21,33,36,57 |
| 96 | 33,99,116,131 |
| 119 | 21,36,57,62,69,83,99,116,131 |

These 21 edges span 14 vertices in one orbit. The full orbit at this history also contains $(119,56),(119,63),(119,140)$. Both examples can be checked using `key` and `canonical` in [boundary.py](boundary.py), converting the four triple counts to $8T+7-p$, the last entry to $G+1$, then reversing the order.

Multiple orbits can use the same label, and different cycles can overlap among orbits. The restriction to two contributing orbits per vertex in the minimum-degree consequence does not follow from the graph definition. In particular the implication from unsigned pruning to balance for all prime fields remains unresolved.
