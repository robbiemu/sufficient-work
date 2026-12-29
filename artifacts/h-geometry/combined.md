# Combining the two ways to resolve collisions

What if no [frequent correction](scores.md) identifies a direction, [the observed periods](orbits.md) are far too large, and [the uniqueness test](unique.md) fails at **every** slot? The two score arguments fit together. The first gives a subspace of the hidden directions. The second recovers any distinctions still needed.

Use the [one-cut model](scattered.md#one-hidden-space-and-many-copies). Fix polynomial bounds $b,L\ge1$ in $n+1$ on unit-label multiplicity and **the number of slots with any one pattern at any one center** in the lists below. Both bounds are supplied. Then two deterministic batches suffice for exact recovery as a circuit in $d\,\mathrm{poly}(n+1)$ probes and work. As in [the dense result](dense.md), this gives [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) for arbitrary banks on this class.

## A large part of the hidden space

For each $c<n$ take the [same menu measurements](unique.md#give-each-observed-pattern-one-place), with $C=2^c$, $R=d/C$, $N=2C$ centers, $B$ of bias $\epsilon\le1/(64L^2)$, and $K=\max(1,C/T)$ with $T$ the least power of two at least $64L$. The pattern condition is for these $L_t$ at the true cut. Also collect the measurements for the [period argument](orbits.md#the-scattered-reads-and-their-weights) with $M_0=8Lb$ in **this same first batch**. At $c=n$ labels are distinct.

Give each pair of word and pattern capacity $J=64L^2$. At most $d/J$ pairs fill. Each blocks at most $L$ slots. A slot losing at least $K$ columns in the greedy assignment has more than $15N/16$ blocked words by menu coverage. Thus the fraction of such slots is at most $Ld/J$ divided by $15RN/16$, or $8L/(15J)$. This global count allows the slots matching a given slot to change with the word. The discarded fraction satisfies $\rho\le8L/(15J)+1/T\le1/(32L)$.

Follow [the squared-sum calculation](unique.md#bound-the-interference), now with $r_i(z)$ the signed sum of all weights from slot $i$ at $z$. We have $\mathbb E_z r_i(z)^2\le J/2$. Thus the average $D(q)$ of the individual squared contributions $b_i(t)=2\mathbb E_{e\in B}r_i(t+e)$ satisfies
$$
 D(q)\le 1+2\epsilon^2J\quad\text{always},\qquad
 D(q)\le\rho+2\epsilon^2J\quad(q\notin V).
$$
Compute $A(q)$ by grouping those contributions by pattern at each center and squaring the group sums with normalization $1/(RN)$. Use all occurrences, including repetitions. In each cell there are at most $LJ|B|$ occurrences, so the ordered-pair calculation is near-linear. Reject a cut guess exceeding this cell limit before counting pairs. By Cauchy,
$$
 A(q)\le L D(q)\le 2L,\qquad A(q)\le 1/16\quad(q\notin V).
$$

Individual scores inside $V$ can vanish. However each $b_i(t)$ on $V$ is a nonnegative amplitude times the character of slot $i$'s label restriction. Averaging over uniform $q\in V$ leaves **nonnegative** cross terms within each pattern. As in the individual lower bound,
$$
 \mathbb E_{q\in V} A(q)\ge\mathbb E_{q\in V}D(q)\ge 1-2\rho .
$$
At least $1/(8L)$ of the directions of $V$ must score at least $1/2$ since otherwise the average would be at most $1/2+2L/(8L)=3/4$. The span $W$ of all directions meeting this threshold lies in $V$ and $|V|/|W|\le8L$.

## Finishing without another round of feedback

Compute the periods $P_0$ of the label multiplicities. Put $P=P_0\cap W^\perp$. For the true guess this still contains $V^\perp$, and
$$
 |P|/C\le |V|/|W|\le8L .
$$
The [period proof](orbits.md#why-enough-directions-survive) works for any such subspace of periods. The multiplicity is constant on its cosets, each slot stays within one coset, and all Fourier calculations use $U=P^\perp$. With only the mandatory common lines for grouping, each unresolved group has at most $8Lb$ slots. Skip any guess failing the size checks. Apply the period calculation to the menus already measured for that purpose. The resulting bases and the [dense list request](dense.md#second-batch-and-recovery-with-a-given-cut-bound) are the single second batch.

## An example where every slot has a duplicate

In [the many-copy example](unique.md#many-copies-of-the-same-label) keep $n=2c$, use suffixes $j$ and take $k(j)$ to be $j$ with its last bit cleared. Set $g(p(e),j)=v(e)\cdot(j+k(j))$ on the unit images. The label of $(a,j)$ is now $p\cdot a+v\cdot k(j)$, so each occupied label occurs twice. The multiplicity periods form the occupied hyperplane. With only that information the unresolved group has all $R$ slots.

Pair suffix $j$ with $j+e_1$ where $e_1$ toggles the first bit. Use exactly the same $g$ within each pair. On prefixes other than zero and the unit images take independent fair values across pairs and prefixes except that the pair containing zero has $g=0$. Each pair has exactly the same correction, since $j+k(j)$ is also the same. The [same union bound](unique.md#many-copies-of-the-same-label) with the smaller required bias and the same number of distinct translates yields a choice with no pattern coincidences between different pairs at any center. Here $L=2$ and $b=2$. Every slot has a duplicate, yet each correction occurs on only $2C$ columns. The two measurements together handle this case. Large pattern classes beyond the polynomial bound are not covered by this argument.

## When the first span misses a needed bit

In the [finite replay](combined.py) take $c=4$ and $R=64$. Index bits from zero. On the eight suffixes $0,1,2,3,32,33,34,35$ use the low two bits of the key to store suffix bits 5 and 1 respectively, clearing the rest. Pair these exceptional suffixes by toggling bit 1. On the others clear bit 5 for the key and pair by toggling bit 0. Each correction still occurs on two slots. The code gives the full coordinate map and the values of $g$.

The full word menus and uniform $B$ make the two measured lists of rank-map images together distinguish all 32 correction types. Every slot contributes its full label mean at every center. For $q\in V$ with hidden suffix direction $v$, the two members of an ordinary pair contribute equal signs if bit 0 of $v$ vanishes and opposite signs otherwise. For an exceptional pair use bit 1 instead. There are 28 ordinary pairs and four exceptional pairs. The score is
$$
 A(q)=\tfrac74[v_0=0]+\tfrac14[v_1=0].
$$
Thus $W$ has size 32 and misses the first suffix bit. Of 512 repeated labels, 64 are unresolved on $W$, exactly the sixteen prefixes at each key from 0 through 3. Restricting the period group reduces its size from 512 to 32 and gives 16 groups of four slots. Two groups score four on row 19 while the other fourteen score zero there. Adjoining row 19 recovers the missing direction. The resulting six rows distinguish all pairs.

Run `python3 -B artifacts/h-geometry/combined.py`. The check uses the true cut, two fixture-specific rank maps and supplied unordered lists. The 54,220 first cells and 4,092 fresh cells exclude list recovery. Given those lists the first cells alone already distinguish all pairs. The failure is specific to keeping just $W$.

## Cost of an uncapped score

In the project's [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement) the cost of evaluating all scores can stay near-linear **even for crowded cells**. Suppose the cells contain lists of labels with repetitions, with $d\,\mathrm{poly}(n+1)$ occurrences in total. The following integers can be computed for all $q$ in that time bound.
$$
 Z(q)=\sum_a \left(\sum_\lambda h_{a\lambda}(-1)^{\lambda(q)}\right)^2
$$
Here $h_{a\lambda}$ is the multiplicity of the label in cell $a$. The global normalization of the score is applied afterwards.

Use the [power-sum interface](../kh-sprint-2026-12-19/h1/powers.md#interface) with the [transposed circuit construction](../kh-sprint-2026-12-19/h1/circuit.md#the-only-matrix-dependent-codes), the ordinary Walsh circuit, one bank row and degree two. Set both copies of $X^0$ to zero and both of $X^1$ to ones so each summand inside a subset is simply the Walsh sign. Split the nonempty cells into batches of at most $2d$ cells. For each ordered pair of bit positions $i,j$ give each cell two indicator subsets, one for the labels whose multiplicity has bit $i$ set and one for bit $j$. Multiply the returned sum of products by $2^{i+j}$ and add over positions and batches. This is exactly the square expansion. The multiplicities have $O(n+1)$ bits and each call lists at most twice the original number of occurrences. There are polynomially many calls in $n+1$. The large registers and arithmetic assumptions of the cited construction apply.

At width four, take cells $(0,0,1)$ and $(1,2,3,3)$. The scores in binary row order are $25,5,13,1$. For example at row 1 the signed sums are $1$ and $-2$. At row 3 the second sum vanishes. Evaluating a score this way removes a possible pair-count cost. It leaves the bounds on discards, interference and the index of $W$ in the main proof dependent on $L$.
