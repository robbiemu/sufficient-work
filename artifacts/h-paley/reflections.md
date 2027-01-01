# Do the order-128 reflections persist at order 8192?

No reflection of the [two three-cycles](algebra.md#when-two-three-cycles-admit-a-reflection) survives at $q=8191$. Every candidate already changes at least one triple count. The search concerns the exact dephased Paley core, with one common permutation of all columns.

Take $H=\{1,h,h^2\}$ and $c\in\mathbb F_q^\times\setminus H$. Reflect the rows $sh^i,sch^i$ by $i\mapsto-i$, fixing row zero. Square scaling reduces $s$ to $1$ or $-1$. The table gives **all passing ratios**. On these inputs the first three tests and all seven tests of (3) gave identical lists.

| $q$ | Generator | $h$ | Ratios per sign | $s=1$ | $s=-1$ |
| ---: | ---: | ---: | ---: | --- | --- |
| 7 | 3 | 2 | 3 | 5 | 3 |
| 31 | 3 | 5 | 27 | 21 | 3 |
| 127 | 3 | 19 | 123 | 8, 16 | 8, 16 |
| 8191 | 17 | 90 | 8187 | none | none |

Swapping the two triples replaces $(s,c)$ by $(sc,c^{-1})$ before square scaling. At $127$, $8$ and $16$ are reciprocal squares, so each sign gives one example, as in the [seven-row classification](rigidity.md#a-seven-row-ambiguity). At $31$ the reciprocal ratios are nonsquares, so the two signs describe the same example. The other [order-32 seed](rigidity.md#counts-and-replay) illustrates why a search restricted to reflections cannot establish global rigidity. The table gives no growth bound on the number of rows needed.

## Why triples suffice to reject these candidates

Use $A_i,B_i,Z$ for the corresponding rows and $T$ for their common plus count. The sums for $P,Q,Z$ divided by eight are respectively
$$
\begin{aligned}
 &T(A_1,A_2,B_1)-T(A_1,A_2,B_2),\\
 &T(A_0,B_0,B_2)-T(A_0,B_0,B_1),\\
 &T(Z,A_0,B_1)-T(Z,A_0,B_2).
\end{aligned}
$$
Indeed repeated signs square to one, and in expanding a triple count all single and pair terms cancel in each difference. Simultaneous rotation preserves counts. For two $A$ rows and one $B$, rotate the missing $A$ index to zero. Reflection then exchanges the two nonzero choices of the $B$ index. The second comparison handles the exchanged roles, and the third handles one row from each triple and zero. All remaining triples stay in their rotation orbit. Thus these tests exactly check preservation of all 35 triple counts. The full histogram criterion still uses all seven sums.

For example, at $s=1,c=8$ the first comparison gives $14-14$ at $127$. At $8191$ it gives $T(90,8100,720)-T(90,8100,7463)=1001-1035$.

## Exact replay

Run `python3 artifacts/h-paley/reflections.py` from the checkout root with Python 3.10 or later. The [script](reflections.py) uses the standard library, fixed inputs and no randomness. It checks the generator orders and prints both lists for each sign.

For $n=q-1$ pack $f[k]+1$ and $g[-k\bmod n]+2$ from the [cyclic correlation](algebra.md#testing-every-ratio-at-once) in a byte-aligned base exceeding $8n$. Digits lie in $[0,2]$ and $[0,4]$, so ordinary integer multiplication has no carries between coefficients. Fold the product modulo $X^n-1$ and subtract $2\sum f+\sum g+2n$ per coefficient. Reversal must fix index zero. At $q=7,s=1,c=3$ the $P$ sum is $8(0-1)=-8$. Reversing the whole array would give zero.

The replay independently recomputes every signed sum by rotating a mask of nonsquares and zero, multiplying signs by XOR and counting negative bits. It also builds both seven-bit histograms directly by square membership for every ratio through $127$, and at $8191$ for $2,3,8,-1$ and any survivors of the triple tests. These cross-checks add work beyond the correlation algorithm.
