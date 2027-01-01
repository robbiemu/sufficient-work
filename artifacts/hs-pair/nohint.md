# Finding a first block with both axes hidden

Let $t$ be dyadic and $d=t^2$. In physical order the raw sign table is
$$
 M[(y,a),(b,j)]=P_y[a,b]Q_b[y,j]
$$
up to arbitrary signs and permutations on both axes. All $2t$ factors are arbitrary sign Hadamards of order $t$. The input gives $t$ and a scalar sign oracle. Neither a group nor any of its representatives is supplied.

**Result.** Under the deterministic conditions below, a deterministic algorithm finds one complete column block in two batches of $\widetilde O(d)$ scalar probes. On these inputs the [full-pilot algorithm](../h-geometry/blocks.md) then gives both partitions and a final mask $s$ with $|(Ms)_i|=t$ for every physical row, the optimum for one flat input. A single flat input's own signs can be absorbed in the output mask.

The conditions hold with probability $1-\exp(-\Omega((\log t)^8))$ at large orders, uniformly over all choices of the factors and all fixed physical placements, under the following independent uniform permutations.

* Permute the rows and columns of each $P_y$.
* Permute the rows of each $Q_b$.

The physical group positions on **both axes** can be adversarial, fixed before the draws. No random signs are needed. Neither the execution nor the probe bounds use any coins. The [earlier unseeded algorithm](../h-geometry/unseeded.md) uses a common outer Walsh stage and only one random relative permutation. Here even the outer factors can all be different. We pay for this in the number of random permutations and the processing between probes.

The first search takes $t^{O(\log t)}$ time, the second $t^{O(\log\log t)}$. This is a probe result. It leaves the charged HS target and the arbitrary-wiring probe question open.

## Three tests on the hidden layout

At $t=1$ return the unique column block. For $t\ge2$ use
$$
 g=128\log_2 t,\quad H=g^{12},\quad k=H/(16g^2).
$$
At $t<2H^2$, a bounded range, use a full scan and finite search, returning a block of some compatible layout. For remaining orders take the first $tH$ physical rows $R$ and the first $tH$ physical columns $C$. Within each true row group let $T_y$ be its first $H$ physical occurrences. A projective signature identifies a sign string with its negative. Projective distance is the smaller Hamming distance over the two orientations.

1. On any $g$ rows of $R$ belonging to distinct groups, the columns of $C$ give more than $t$ projective signatures.
2. In each $P_y$, distinct columns have projective distance greater than $H/4$ on $T_y$.
3. For any distinct $y,z$ and $S\subseteq T_y$, $T\subseteq T_z$ of sizes at least $k$, more than $3t/4$ block labels $b$ have the following property. For each $b'\ne b$, the columns $b,b'$ have projective distance greater than a quarter of the restriction length on at least one of $P_y[S,:]$ and $P_z[T,:]$.

The algorithm need not evaluate these tests.

## First batch finds a small mixture

Read $R\times C$. Enumerate nonempty sets $L$ of at most $g$ rows of $R$ on which $C$ gives at most $t$ projective signatures. Normalize each column by its entry on one fixed row of $L$. A row of $R$ is eligible if its normalized entries are constant on each signature class. When at least $H$ rows are eligible, take the first $H$ as a candidate. Every candidate has at most $t$ projective signatures on $C$, since no eligible rows can split a class even when all are used together.

Retain a candidate $U$ ending as early as possible. To see it exists, let $p$ be the earliest physical position where any one group reaches $H$ occurrences. Then $p\le tH$. In that group, some $L\subseteq T_y$ of size at most $g$ separates all $t$ outer columns projectively. Indeed for any pair and either orientation the probability that $g$ independent uniform samples agree in that orientation is at most $(3/4)^g$ by test 2. Union over both orientations and all pairs, then remove repetitions. This $L$ gives at most one signature per represented block in $C$ and separates distinct blocks. All rows of its group are eligible, so $\max U\le p$.

This stopping rule means **all** positions of $U$ belong to the sets $T_y$, even if one physical group occupies almost the entire early part of the table. Test 1 implies $U$ meets fewer than $g$ groups, since restricting signatures cannot increase their number.

## Second batch isolates a true block

Read all $H$ rows of $U$ in full. Try the following trial partitions of the $d$ columns, in the given order.

1. First use the connected components of the graph joining columns at projective distance at most $H/8$ on $U$.
2. Then for every two nonempty subsets $L,L'$ of $U$ of size at most $g$ each, group the columns by their projective signatures **separately** on $L$ and on $L'$. Each restriction uses its own orientation.

Within a trial retain only cells of size exactly $t$. Require at least $t/2$ such cells. Partition the rows of $U$ by equality of their projective signatures on every retained cell, again allowing separate orientations. Require at most $g$ row classes. Accept the first trial meeting both requirements.

**Why a trial succeeds.** If a single group occupies at least $15H/16$ positions of $U$, test 2 ensures the first trial recovers exactly the column blocks. Columns in the same block have distance at most $H/16$ on $U$. Columns in different blocks have distance greater than $H/4-H/16$ even on the genuine positions alone. The projective row partition on one true column block is exactly the row groups restricted to $U$, by orthogonality in $Q_b$.

Otherwise two different groups supply sets $S,T$ in $U$ each of size at least $H/(16g)$. This follows by taking the largest group and then the largest remaining group. For each of the more than $3t/4$ labels in test 3 and every competitor, choose a distinguishing restriction from that test. Sample $g$ rows from each set as before. The probability of failure on any given designated pair is at most $2(3/4)^g$, so after a union bound there are choices $L\subseteq S$, $L'\subseteq T$ preserving every designated distinction. Because each set lies in one group, their joint partition is a union of whole column blocks in every cell. Every distinguished label gives a cell of size exactly $t$. All retained cells are true blocks, giving the required row count.

**Why a spurious trial cannot hurt.** In the second case take the two groups just identified in the proof. Each has at least $k$ positions in a single accepted row class by pigeonholing. The classes chosen for the two groups need not differ. Write $S_0,T_0$ for these two monochromatic subsets. On any retained column cell all the rows in $S_0$ agree projectively. Thus all physical columns of that cell restrict projectively identically to $S_0$. The same holds separately on $T_0$. If the cell contains a column from a label distinguished by test 3 for $S_0,T_0$, no other label can occur in it. Its size then forces it to be a whole true block. The retained cells cover at least half the table's columns, so there is at least one such cell.

Consequently each accepted row class is contained in a true group, since one true column block already distinguishes different groups. To finish, regroup the $d$ columns by projective equality on **every accepted row class separately**. These classes are pure, so whole blocks stay together. In the second case test 3 on $S_0,T_0$ guarantees cells of size $t$. In the first case test 2 on the dominant group gives the same conclusion, since its positions form one row class. Take any final cell of size $t$.

The two batches together have $dH^2+dH$ entries before removing repeats. Enumerate subsets lexicographically by short lists of physical positions. The first enumeration has at most $(tH+1)^g$ cases, the second at most $(H+1)^{2g}$, with polynomial overhead per case. Outside the conditions the algorithm may fail or give a wrong answer. After [pilot recovery](../h-geometry/blocks.md), assign distinct row groups to the column blocks and copy a representative on each. An output row receives zero from all other assignments by orthogonality of each $Q_b$, and $\pm t$ from its own assignment.

## Why the conditions hold

**Test 1.** Fix the $g$ physical rows in distinct groups, and condition on all outer factors. In each fixed $Q_b$ discard the columns whose full absolute mean exceeds $1/2$. At most four columns per block are lost since the sums of squares of the column means equal one. This discard is only for the proof.

Expose the random row permutations of the $Q_b$ one block at a time. Mark a block bad if some retained column of $C$ in it collides projectively with an earlier retained column, or two retained columns of $C$ in it collide. Within a block the ratio of two columns is balanced and the chance of a collision is at most $2^{1-g}$ by sampling without replacement. Against a fixed earlier signature, a retained column must realize a prescribed sign vector up to orientation at $g$ distinct positions. For either orientation the conditional probability at each draw is at most $3t/(4(t-g+1))\le4/5$. Physical row signs and the outer signs merely change the target pattern. There are at most $d^2$ comparisons at this block. Even given all earlier permutations the probability of a bad block is at most $2d^2(4/5)^g\le t^{-30}$.

If the test fails there must be at least $H-5$ bad blocks. At least $(H-4)t$ columns were retained, and the good blocks supply mutually different signatures, at most $t$ in all on a failure. Each bad block holds at most $t$ columns. A union bound over the choices of the rows and of $H-5$ bad blocks costs at most
$$
                  t^{2g}t^{-29(H-5)}.
$$

**Test 2 and sparse graphs for test 3.** With probability at least $1-4t^3\exp(-H\epsilon^2/2)$, all pairs of distinct outer columns on the corresponding $T_y$ have absolute mean product at most $\epsilon=1/(1024g^2)$. Each full product is balanced. Use the exponential bound for $H$ independent sign draws, conditioning on no repeated row index at a cost factor at most two since $H^2\le t/2$. This implies test 2.

For any subset $S$ in test 3, join block labels if their outer columns have projective distance at most $|S|/4$ on $S$. Its maximum degree is below $D=256g^2$. Indeed suppose $D$ neighbors can be oriented toward a center. Their sum $u$ on $T_y$ has squared norm at most $DH(1+D\epsilon)$ by the preceding event. Its pairing with the center restricted to $S$ is at least $D|S|/2$, so
$$
                  D^2 k/4\le\|u\|^2\le DH(1+D\epsilon),
$$
impossible as $Dk/(4H)=4$ and $D\epsilon=1/4$.

**Test 3.** Fix all internal row orders on which the preceding event holds. The independent column permutations of $P_y$ and $P_z$ put the two fixed sparse graphs in uniform relative order. If their intersection has at least $t/4$ nonisolated vertices, a maximal matching has at least $t/(8(D+1))$ edges since the endpoints and their neighbors cover those vertices. Take $r=\lfloor t/(16D)\rfloor$. For $r$ specified disjoint edges of the first graph, exposing images successively shows probability at most $(2D/t)^r$ that all occur in the second graph too. The failure probability for this fixed $S,T$ is therefore at most
$$
              \binom{tD}{r}(2D/t)^r
              \le (2\mathrm e D^2/r)^r .
$$
Union over at most $t^2 4^H$ choices is harmless since $D,H$ grow polylogarithmically. This proves the stated overall probability. None of the union bounds depends on which subsets the algorithm will choose using the signs.

## Example and boundary

At $t=4$ take three positions from one group and one from a second. On the three genuine rows, any two different outer columns disagree in at least one place projectively. Thus every column block is isolated using just those three positions. Adding the fourth position gives two signatures of multiplicity two in each block. Using separate orientations on the two true parts preserves all four blocks. This illustrates the trial rule only. The small-order branch uses a scan.

If all outer factors have the same column labeling and are Walsh, and the sampled rows in two groups belong to a common proper binary subspace of their local row coordinates, both restrictions identify each column with every translate by an element of its annihilator. The two graphs can have no isolated vertex. Also, an arbitrary late subset cut out of one true group can lie in a hyperplane even when its first $H$ positions are well separated. This explains why the end position matters.

The main remaining search is to find a small mixture from the corner without enumerating subsets. It would already help to find any $H$ rows in the indicated prefixes from fewer than $g$ groups.

The [finite replay](nohint.py), run as `python3 -B artifacts/hs-pair/nohint.py`, checks the separate orientations at $t=4,16$. Using one orientation gives 8 and 32 classes, while separate orientations give 4 and 16. These check the local mechanism only, without implementing the large-order searches.
