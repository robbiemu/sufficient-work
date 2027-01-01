# Recovering the actual table with scalar probes

Consider every raw $d\times d$ sign table formed by independently permuting the two axes of the Paley core, attaching its marked border, then independently changing row and column signs. Here $d=q+1$ is 32 or 128. Each probe returns one sign. The goal in this note is **exact table recovery**, allowing any compatible description. The obstruction below concerns this stronger task. A mask algorithm need not recover the table.

| Order | Information lower bound | Deterministic upper bound | Reads on the minimum-singleton example |
| ---: | ---: | ---: | ---: |
| 32 | 280 | 398 | 398 |
| 128 | 1,661 | 2,193 | 2,019 |

The upper bound charges each initial read including the border, for every pair of hidden orders and every choice of signs. It is a probe bound. The adaptive method can spend substantial computation between probes.

## Why a lower bound holds

The row and column permutations give $(q!)^2$ descriptions of the unsigned ordering of the dephased core. Its permutation automorphism group has order $\binom q2$. Indeed simultaneous square-affine changes preserve entries. Conversely an automorphism on any eight rows must agree there with such a map by [rigidity](rigidity.md). Fix two rows and vary the others to see that a single map works on all rows. The columns are distinct, forcing the same column action.

The $2q+1$ signs on the marked border are arbitrary. They determine all the sign factors up to simultaneously negating the left and right factors. Dephasing gives a unique core and conversely each border assignment and core give a unique table. Hence a deterministic binary tree for the tables needs at least
$$
   2^{2q+1}(q!)^2/\binom q2
$$
leaves. Taking the ceiling of the base-two logarithm gives the first column of bounds. For an already dephased input remove the $2q+1$ term from both bounds.

## Two ways to finish

Read the border and $k=8$ arbitrary core rows. Every further dephased sign now costs at most one new physical sign. Use [the triple decoder](decoder.md) to identify these rows in one frame. For each panel pattern we know the corresponding block of physical columns and block of template columns. Let $s$ be the number of singleton blocks. The [singleton calculation](singletons.md) and [unseen-row check](centered.md) imply that the $q-k$ remaining rows have distinct signatures on those $s$ columns.

* **Common columns.** Compute successive template columns from the singleton set minimizing the number of remaining row pairs with equal signatures. Use the same probes on all $q-k$ unseen rows. Match the resulting row labels. Repeat on the remaining tied columns, now choosing whole rows from the template. The same queries are made across all tied columns. This is the version amenable to [fast circuit scores](completion.md#if-many-columns-already-split-rows).
* **Adaptive groups.** Start with one group of all unseen rows. For a group whose $n$ physical positions have a known set of $n$ possible labels in bijection, choose the singleton column giving the most balanced split of the **template** labels. Query this column on $n-1$ of those positions. The template counts determine the last sign. Recurse independently on the two matched groups, stopping at singletons. Once the rows are known, apply the same procedure to each tied column block with all core rows available as tests.

At each stage a test exists when $n>1$, because some pair is distinct on the permitted coordinates. Induction preserves the true bijection between every pair of corresponding groups. In particular, a physical order used to break ties cannot change the sizes of the children. The following accounting is for the adaptive version.

## Bounding a decision tree without listing permutations

Suppose there are $s$ permitted core coordinates and every pair under consideration differs on at least $\delta$ of them. At a node with $n>1$ labels, let $t$ of the coordinates be already constant from previous tests on that path. We count only the initial constraints and the chosen tests. Other constant coordinates can stay in the pool. There are $s-t\ge\delta$ trials left. A test splitting off $a\le n/2$ labels separates $a(n-a)$ pairs. Choose a test maximizing this product.

Set $U=(s-t)a(n-a)$. Two restrictions on the chosen split are
$$
  U\ge\binom n2\delta,\qquad 4U\ge(s+1)n^2-dn. \tag{1}
$$
The first follows by summing pair distances. For the second, the sum of the $n$ template vectors has squared norm $dn$ by orthogonality. The $t$ used coordinates and the positive border consume $(t+1)n^2$, so $(t+1)n\le d$. At any remaining coordinate with sum $z$ the number of separated pairs is $(n^2-z^2)/4$. Summing over the $s-t$ available coordinates and bounding their total squared sums by $dn-(t+1)n^2$ proves (1) by averaging.

For fixed $d,s,\delta$ let $F(n,t)$ be zero at $n=1$. For $n>1$ discard states violating these necessary conditions. Over all splits $1\le a\le n/2$ satisfying (1) with two possible child states take
$$
 F(n,t)=n-1+\max_a\{F(a,t+1)+F(n-a,t+1)\}.
$$
An empty maximum means the state is impossible. Each child inherits the distance condition because every test on its path is constant there. Thus this relaxed recurrence bounds the total reads over both subtrees. A split admitted by the recurrence need not be realizable.

### Applying the bound to the two axes

For the rows begin with $F(q-8,0)$, using $s$ singleton columns and $\delta=\max(12,s-63)$ at $127$, or $\max(10,s-15)$ at $31$. The bound uses the [minimum unseen distances](centered.md) and the fact that a pair agrees on just $(q-1)/2$ core coordinates.

For the columns we can bound the largest possible tied block cheaply. Normalize any two members to labels 0 and 1 using a simultaneous square-affine map. Intersect the rows on which these agree with those on which a further column agrees with column 0. Keep all increasing column sets whose intersection has size at least eight. Losing this property cannot be repaired by adding columns. The surviving counts by block size starting at two are

* $1$ at $q=31$.
* $1,125,7750,142910,18720$ at $q=127$.

These are counts of sets whose columns can all be in one block. At $127$, columns $(0,1,2,3,10,46)$ agree on rows $(18,19,56,58,71,72,111,112)$. Seven columns cannot agree on eight rows.

For each initial column block of size $b>1$ use $F(b,8)$ with all $q$ coordinates permitted and distance $d/2$. The first eight row signs are constant on this block. For $b=2,\ldots,6$ at $127$, the upper costs are $1,3,5,8,11$. Maximize their sum over integer partitions of $q-s$ with these allowed part sizes. At $31$ only pairs occur. Add the row cost and $2q+1+8q$ initial signs. Finally maximize over $s$ from its sharp lower bound through $q$.

At $127$ the relaxation gives $1271+768+154=2193$, maximized at $s=43$. This is conservative. Its column term permits fourteen groups of six, while the 43-singleton example below has 42 pairs. At $31$ the relaxation gives $311+84+3=398$.

## Replay and examples

~~~sh
python3 -B artifacts/h-paley/decode.py
python3 -B artifacts/h-paley/probes.py
~~~

The [first replay](decode.py) supplies a scalar entry oracle with a cache. It independently shuffles the remaining physical row positions and the columns, and applies two sets of signs. Only the template, width, border positions and the oracle are available to recovery. Afterward the harness checks both recovered orders against the hidden answer under one map, checks the border factors and compares actual cache misses with the predicted count. The [second replay](probes.py) computes the displayed bounds with integers.

| First eight row labels | Common columns | Adaptive groups |
| --- | ---: | ---: |
| $0,1,2,3,4,9,10,20$ at 31 | 455 | 398 |
| $0,1,2,3,19,43,87,111$ at 127 | 2,713 | 2,019 |
| $0,1,8,19,107,25,94,2$ at 127 | 2,549 | 2,002 |
| $0,126,119,108,20,102,33,2$ at 127 | 2,428 | 2,003 |

These fixtures use seed 128. For example the second row of the table uses 1,271 initial signs, 706 more to label the unseen rows, and one per tied pair to find all columns. With seeds 0–31 and no fixed panel, the order-128 adaptive totals range from 1,989 through 2,006. These are examples. The upper guarantee comes from (1) and the exact searches. This finite calculation does not count arithmetic between reads, prove the optimal recovery cost, or give a lower bound on sign selection.

## Formal scope

The [Lean proof](../../lean/WalshSigns/Research/PaleySplit.lean) gives the energy constraint and the two split inequalities in (1) for any maximizing free coordinate. The [axiom check](../../lean/CheckPaleyAxioms.lean) covers the whole module. The existence and selection of a useful split, the input distances, the recurrence and the full read ledger are separate steps. See the [audit notes](verification.md#lean-check).
