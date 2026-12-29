# Finding the labels from triple counts

This is a decoder for an exact Paley core with a marked border. It needs the prime $q\equiv3\bmod4$ and the template convention in [the row search](rigidity.md). The two permutations are unknown. Unknown row and column signs are allowed before dephasing. We charge the $2q+1$ border probes once. We use $d=q+1$ and the [project's exact-real arithmetic model](../../drafts/shared-signs-from-a-table-or-circuit-v3.tex).

**Finite guarantee.** At $q=31,127$ the decoder uses any eight whole core rows and finds their labels up to a common square-affine change. It can then recover the full table. [Probe bounds](probes.md) include this first step and separately bound the reads needed to finish. No search over column permutations is required.

**Growing orders.** We give a sufficient condition with explicit dependence on the number of surviving label choices. The initial lookup tables and the first round of filtering cost $\widetilde O(q)$ at every prime in scope. We have no uniform bound on the later branching that would give near-linear time for every such core.

## A table with only two rows of counts

Let $T(a,b,c)$ count columns positive on three distinct labeled rows. Write $Q$ for the nonzero squares in $\mathbb F_q$ and $D(j)=[j\in Q]$. Prepare
$$
   I_u(z)=T(0,u,z)=\sum_j D(j)D(j-u)D(j-z)
   \qquad (u=1,-1).
$$
The two cyclic correlations take two ordinary convolutions with the index $j$ of the last word negated modulo $q$, using a power-of-two padded transform and folding back. Dyadic roots only need half-angle square roots and multiplication. Prepare lists of $z\notin\{0,u\}$ by $I_u(z)$, sorted by count and then label.

To answer any triple query, let $u$ be 1 when $b-a$ is a square and $-1$ otherwise. Then $v=u/(b-a)$ is square and
$$
             T(a,b,c)= I_u\big(v(c-a)\big).
$$
All index arithmetic is modulo $q$. The field inverses can be made by exponentiation, and small remainders by doubling and comparisons in polylogarithmic work. Preparing the tables takes $\widetilde O(q)$ operations. A count lookup, including normalization, costs $\operatorname{polylog}q$. An explicit table of $q^3$ entries is unnecessary.

### A uniform bound on the first lists

Write $L$ for the maximum length of one count list at fixed $u$. Then
$$
      L=O\big(\sqrt q\log q(\log\log q)^2\big).
$$

At $q=3$ the lists have at most one element. Assume $q>3$. Let $\chi$ be the quadratic character with $\chi(0)=0$, and use $g(j)=\chi(j)-[j=0]$ for the core signs. On expanding the product of three positive indicators, each single and each pair of distinct sign rows sums to $-1$. Thus
$$
  8 I_u(z)=q-6+\sum_j g(j)g(j-u)g(j-z).
$$
The last sum differs from $\sum_j\chi(j(j-u)(j-z))$ by the sum of the three signed terms at $0,u,z$, an element of $\{-3,-1,1,3\}$. A fixed $I_u(z)$ therefore allows at most four point counts on the curves
$$
  E_z:\quad y^2=x(x-u)(x-z).
$$
Indeed each count is $q+1$ plus that character sum, including one point at infinity. The roots are distinct.

By [Hasse's theorem](https://math.mit.edu/classes/18.783/2019/LectureNotes8.pdf#page=1) these counts lie in the Hasse interval. Apply [Lenstra's Proposition 1.9(a), p. 657](https://pages.cs.wisc.edu/~cs812-1/Lenstra1987.pdf#page=10) to that set of at most four integers. The resulting bound on weighted isomorphism classes is $O(\sqrt q\log q(\log\log q)^2)$. Each class has weight at least $1/6$ for primes $q>3$ by [§§1.3–1.4](https://pages.cs.wisc.edu/~cs812-1/Lenstra1987.pdf#page=6). A translation removes the quadratic term of the cubic. In short form an isomorphism scales the abscissa, so in the original coordinates it is affine on the three roots. Fix a representative of a class from our list. The choices of which two of its roots go to $0,u$ give at most six affine maps, hence at most six values of $z$. This proves the list bound. The argument only counts possible labels. No elliptic curve operations are needed by the decoder.

## Search and its cost

For an observed panel of $k\ge4$ rows, collect all $\binom k3$ triple counts in $O(k^3q)$ time. Normalize the first two labels to $0,u$ and try both signs of $u$.

1. For each further position $r$ take its list of possible labels from the count with the first two anchors. Try each label $a$ of the third position.
2. For every later position $r$, filter its list against $a$. Delete $a$ itself and test the two triple counts involving $a$, $r$ and each one of the first two positions. This costs at most $2kL^2$ label trials across both normalizations. It is near-linear for polylogarithmic $k$ by the list bound.
3. Extend a prefix using only the filtered list for the new position. Reject any repetition or failure of a triple involving the new position and two earlier ones. This visits every possible normalized solution, by induction on the prefix. A panel whose labels are forced by its triple counts gives exactly one solution.

Define $\rho$ to be the largest multiplicity of the vector
$$
   \big(T(i,j,z),T(i,h,z),T(j,h,z)\big)
$$
over unused $z$, maximized over triples of distinct anchors $i,j,h$. Step 2 leaves at most $\rho$ choices per position for a fixed root. Let $t\ge3$ be such that **every** set of $t$ correct labels distinguishes all unused labels by their triple counts with every anchor pair. The [small clique search](completion.md#how-many-correct-labels-suffice) checks precisely this condition. It is a property of the template. Even an incorrect prefix of $t$ distinct template labels has at most one continuation for any given next vector of observed counts.

For $t\le k-1$ there are at most $2L\rho^{t-3}$ prefixes at any level, since branching stops at length $t$. Each prefix tries at most $\rho$ new labels and checks at most $\binom k2$ counts per trial. Thus for $k=\operatorname{polylog}q$ the whole search costs
$$
          \widetilde O\left(q+L\rho^{t-2}\right).
$$
The implementation needs neither $t$ nor $\rho$ in advance. They are used to bound its work. [The decoder replay](decode.py) and [profile check](profiles.py) compute them separately from the search, with no claim that measuring both parameters for an arbitrary template is near-linear.

### A sufficient condition for HS on a family of cores

Suppose a family admits a known polylogarithmic $k\ge5$ for which every ordered $k$-panel is identified up to the stated symmetry by triples. Then $t=k-2$ works. If two labels could be exchanged after $k-2$ anchors, all triples with just one of those labels would be preserved. All triples with both would also be preserved because the count is symmetric. This contradicts identification since at least two different anchor labels stay fixed. A smaller $t$ is allowed.

If also $\rho^{t-2}=\widetilde O(\sqrt q)$, we get a deterministic $\widetilde O(q)$ initial decoder. Now (1) in [the completion proof](completion.md) is injective because the full profiles determine the triple counts with anchor pairs. That proof gives both orders in another $\widetilde O(q)$ work even if no singleton exists. The sign-circuit theorem gives the exact HS peak in $\widetilde O(md)$ including all setup. This gives a reason to measure the **list sizes** as well as the panel size. Bounded $\rho$ and bounded $t$ would suffice even if $k$ grew logarithmically. We have not established these conditions for an infinite family. A large upper bound here need not imply a slow search.

## What the finite decoder actually does

The orientations are both tried. Permuting the three anchors does not change multiplicities, so when measuring $\rho$ one may order the first pair to have square difference and normalize to $0,1$. For both tested cores $\rho=5$. The table counts third-anchor choices among $q-2$ possibilities for each local maximum.

| $q$ | $L$ | Max 3 | Max 4 | Max 5 | Sharp $t$ | First size identifying all labels by triples |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 31 | 13 | 17 | 9 | 3 | 5 | 8 |
| 127 | 30 | 33 | 68 | 24 | 6 | 8 |

The [three-way enumeration](rigidity.md) proves uniqueness at eight rows. To see the actual search widths, take the two ambiguous seven-row seeds from that check and append label 2, or start with the minimum-singleton examples. The counts below include both normalizations.

| Physical row labels in order | Surviving prefixes of lengths 3, 4, 5, 6, 7, 8 |
| --- | --- |
| $0,1,2,3,4,9,10,20$ at 31 | 26, 48, 9, 1, 1, 1 |
| $0,1,2,3,19,43,87,111$ at 127 | 42, 12, 1, 1, 1, 1 |
| $0,1,8,19,107,25,94,2$ at 127 | 60, 126, 2, 2, 2, 1 |
| $0,126,119,108,20,102,33,2$ at 127 | 60, 96, 2, 2, 2, 1 |

Run `python3 -B artifacts/h-paley/decode.py` from the checkout root. It also checks every distinct ordered triple against direct intersections and validates the two [recovery procedures](probes.md) on the physical table, with the hidden labels reserved for checking. The Python replay uses bit masks for intersections, explicit template scores and ordinary list and dictionary access. Its finite checks and scalar-probe counts do not benchmark the circuit implementation.
