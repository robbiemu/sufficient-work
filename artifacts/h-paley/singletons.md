# Which columns can label the remaining rows?

Take the dephased Paley core $A_{rj}$, with indices modulo $q$ and a plus sign exactly when $j-r$ is a nonzero square. The positive border is excluded. On a panel $S$ of distinct rows let $J(S)$ consist of the columns whose sign patterns occur **once**. Given the labels of the panel rows, matching these patterns to the template identifies each column in $J(S)$ under any hidden column permutation.

At $q=127$, **every eight-row panel has at least 43 singleton columns. Every pair of core rows differs on at least eight of these columns.** Both bounds are sharp. Reading the singleton columns therefore identifies all remaining row labels by exact matching. Inferring the [panel labels](rigidity.md) from the unordered columns is a separate question.

## Witnesses and limits

For $S=\{0,1,2,3,19,43,87,111\}$ there are 43 patterns of multiplicity one and 42 of multiplicity two. Rows 1 and 2 differ on just the singleton columns $2,16,44,52,65,78,86,114$. This pair belongs to the panel. The minimum is over **all** pairs of distinct rows.

Even **seven labeled rows** always suffice for singleton matching at $q=127$. The minimum singleton count is 15 on $\{0,1,2,12,22,24,105\}$. The minimum distance is one, attained on a different panel. For $\{0,1,5,7,55,77,125\}$, rows 1 and 4 differ only at column 2 among the 22 singletons.

With six labeled rows $\{0,1,2,3,19,87\}$, the singleton columns are $1,47,55,68,73,89,101,111,114$. Unseen rows 6 and 34 agree on all nine. This failure concerns the singleton columns alone. The other groups may contain more information. Adding panel rows preserves every singleton, so the threshold for distinguishing the remaining rows from singleton columns alone, given labeled panels, is exactly seven. This finite calculation gives no complexity guarantee for unbounded orders.

## Exhaustion and weights

Both quantities are invariant under reordering the panel and under simultaneous maps $x\mapsto ax+b$ of rows and columns for a nonzero square $a$. These maps form a group $G$ of size $q(q-1)/2$. Since $-1$ is a nonsquare, each unordered pair can be sent to $\{0,1\}$ by exactly one such map. Orient the pair so its difference is a square, translate and rescale. Thus it suffices to count $k$-sets containing $0,1$. The [order-32 panel calculation](../h-circulant/permuted-core.md#eight-rows-determine-the-observed-labels-at-order-32) used ordered rows for a different identification question.

[The replay](singletons.cpp) reduces the search further. Give each unordered triple the least $t$ such that its orbit contains $T_t=\{0,1,t\}$. Compute the labels by applying all maps to each new $T_t$ in increasing order. Record $h_t$, the number of maps fixing $T_t$ as a set.

1. For each representative $T_t$, enumerate panels containing it in which no triple has label below $t$. Every panel can be moved into one of these searches by mapping a triple of least label to its representative. Every extra row is greater than $t$, since $\{0,1,u\}$ has label at most $u$.
2. Add rows in increasing order. Each candidate has passed the test against every pair of earlier rows. After appending $r$, filter the remaining candidates $u$ against the new triples $\{p,r,u\}$ for each previous row $p$. Track ties so each leaf gives the number $m$ of triples with label $t$ in that panel.
3. At each leaf count the $q$ column codes in $2^k$ bins. Let $s$ be the number of bins of size one. If $F$ leaves for a fixed $t,m,s$ were visited, add
   $$
   \frac{F\binom{k}{2}}{m h_t}
   $$
   to the frequency of $s$ among panels containing $0,1$.

To see the weight, let $N$ count **all** panels with these values of $t,m,s$. Counting incidences with their least-label triples gives $Nm=F|G|/h_t$. Counting incidences with arbitrary unordered pairs shows that $N\binom{k}{2}/|G|$ panels contain $0,1$. This yields the stated quotient even when the panel has symmetries. Every quotient must be integral, and the frequencies must sum to $\binom{q-2}{k-2}$. The program checks both. Column codes and bin sizes fit in one byte, and the frequencies and intermediate products fit in unsigned 64-bit integers for the displayed parameters.

For the distance test, precompute the set of columns on which each pair of rows differs and verify every such set has size $(q+1)/2$. Its intersection with $J(S)$ has size at least $s-(q-1)/2$. If this bound cannot improve the best observed distance, skip that panel. Otherwise take the minimum of the intersection sizes over **every** pair. No such pruning affects the frequencies.

## Replay

From the checkout root, compile once with C++17. Each run prints the nonzero frequencies as pairs of singleton count and number of panels containing $0,1$. The final lines give the total, search leaves, minima and witnesses. The optional distance check reports the number of leaves on which it tested the pair masks.

```sh
c++ -std=c++17 -O3 -Wall -Wextra -pedantic artifacts/h-paley/singletons.cpp -o /tmp/singletons
/tmp/singletons 31 distance
/tmp/singletons 127 distance
/tmp/singletons 127 seven
```

| $q$ | $k$ | Panels containing $0,1$ | Leaves | Leaves tested for distance | Min singletons | Min distance |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 31 | 8 | 475,020 | 98,312 | 3 | 25 | 10 |
| 127 | 8 | 4,690,625,500 | 298,929,743 | 1,734,148 | 43 | 8 |
| 127 | 7 | 234,531,275 | 16,156,704 | 15,841,955 | 15 | 1 |

Omit `distance` for just the eight-row distribution and singleton minimum. At $q=127$ the first three occupied bins have counts $43\mapsto36$, $44\mapsto84$, $53\mapsto28$, and the last has $117\mapsto336$.

For a quick, deterministic workload, `/tmp/singletons 127 sample` uses just the eight-row branches starting with $0,1,2,3$ or $0,1,2,4$. It reports **raw** frequencies among $\binom{123}{4}+\binom{122}{4}=17{,}862{,}020$ leaves. It omits the distance test. This fixed subset cannot establish the exhaustive lower bounds. Measure any timings separately from stdout.

Expected SHA-256 digests of stdout with LF line endings are given below. For example, run `/tmp/singletons 127 sample | shasum -a 256`.

| Arguments | SHA-256 |
| --- | --- |
| `31` | `83e9fd93bdbd40acadfceb2bd87b53a498ce072176d8927bdc9fba4c6bae0da6` |
| `31 distance` | `e8ea13322e10e39877ad06e5133b7aa142989e5bb83032eafba6612234cf0ffd` |
| `127 sample` | `657ff0e9704e30ac6021633be2cc808304a93b9595b17cb046b4c6731e62b082` |
| `127` | `47d3d20b09e9c3bb1c6667c75b4cae70842e95dc3f6eda51cdf2ee216d532d25` |
| `127 distance` | `5a34a03e4c691782035a74028f7adea748eec0cc837c79e4359ef61851aaedc8` |
| `127 seven` | `4e7116ac9f6f19aacef3a9b5b066809e5a8061285b5a8a39059c29ad344419b0` |

### Direct checks without orbit reduction

The standard-library Python snippet checks the three order-128 witnesses and the six-row failure, then enumerates every order-32 panel containing $0,1$.

```python
from collections import Counter
from itertools import combinations

def core(q):
    squares = {i*i % q for i in range(1,q)}
    return [[(j-r) % q in squares for j in range(q)] for r in range(q)]

def check_witness(A, rows, i, j):
    patterns = list(zip(*(A[r] for r in rows)))
    h = Counter(patterns)
    J = [c for c, p in enumerate(patterns) if h[p] == 1]
    return len(J), [c for c in J if A[i][c] != A[j][c]]

A = core(127)
print(check_witness(A, [0,1,2,3,19,43,87,111], 1, 2))
print(check_witness(A, [0,1,2,12,22,24,105], 4, 9))
print(check_witness(A, [0,1,5,7,55,77,125], 1, 4))
print(check_witness(A, [0,1,2,3,19,87], 6, 34))

B = core(31)
freq = Counter()
for extra in combinations(range(2,31), 6):
    h = Counter(zip(B[0], B[1], *(B[r] for r in extra)))
    freq[sum(v == 1 for v in h.values())] += 1
print(sorted(freq.items()))
```

Expected output gives each singleton count and the differing singleton columns for the specified pair, followed by the order-32 frequency table.

```text
(43, [2, 16, 44, 52, 65, 78, 86, 114])
(15, [21, 121])
(22, [2])
(9, [])
[(25, 532), (27, 16044), (29, 146496), (31, 311948)]
```
