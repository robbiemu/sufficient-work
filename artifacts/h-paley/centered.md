# How far apart are the unseen rows?

Use the dephased Paley core with $A_{rj}=+1$ exactly when $j-r$ is a nonzero square modulo $q$. A correctly labeled panel $S$ of $k$ rows, read without errors, identifies the columns $J$ whose patterns occur once under the common hidden column permutation. Only rows **outside** $S$ still need labels.

At $q=127$ the sharp minimum Hamming distance on $J$ between two such rows is **12 for eight anchors and 2 for seven**. The [all-pair minima](singletons.md) of 8 and 1 include pairs involving anchors. At eight anchors, nearest matching to the unused template rows works even with $e$ wrong and $u$ missing signs per new row on $J$ if $2e+u<12$. Indeed two compatible labels could differ in at most $2e+u$ positions. This allows errors only after the singleton columns have been identified.

## Sharp examples

Each panel below simultaneously attains the minimum singleton count and the minimum unseen distance for its parameters. The last column lists all singleton columns distinguishing the indicated unseen pair.

| $q$ | Panel | Singletons | Pair | Differences |
| ---: | --- | ---: | --- | --- |
| 31 | 0,1,2,3,4,9,10,20 | 25 | 19,27 | 0,1,2,3,7,10,12,14,20,27 |
| 127 | 0,1,2,18,30,120 | 2 | 3,4 | none |
| 127 | 0,1,2,12,22,24,105 | 15 | 4,9 | 21,121 |
| 127 | 0,1,2,3,19,43,87,111 | 43 | 16,92 | 0,1,3,7,20,39,44,57,59,97,101,111 |

For example, deleting columns 21 and 121 in the seven-row case makes rows 4 and 9 indistinguishable on the remaining singletons. With six anchors even perfect singleton reads can fail. [Counts on larger blocks](completion.md) can still help. All claims here assume panel labels are given. [Finding those labels](rigidity.md) is a separate problem.

## Fewer reads with exact signs

At $q=127$ and $k=8$ we can preselect **at most 34** singleton columns to distinguish all 119 remaining rows. Use the [greedy split](completion.md#if-many-columns-already-split-rows) on unused template rows only. With $s=|J|$, each pair differs on at least $\max(12,s-63)$ columns since it agrees on only 63 in the whole core. After $t$ choices, every unresolved pair still differs on at least that many of the $s-t$ remaining columns. For $0\le t<34$ the lower bound $\max(12,s-63)/(s-t)$ on the fraction of disagreements is smallest at $s=75$, giving $12/(75-t)$.

Choosing the column separating the most unresolved pairs does at least as well as the average. Thus their number after $t$ choices is at most $P_t$, where
$$
P_0=\binom{119}{2}=7021,\qquad P_{t+1}=\left\lfloor P_t\frac{63-t}{75-t}\right\rfloor.
$$
Iteration gives $P_{30},\ldots,P_{34}=5,3,2,1,0$. This is a sufficient read count. It gives no optimality or growing-order guarantee.

## Exhaustion by centered moments

Simultaneous maps $x\mapsto ax+b$ with $a$ a nonzero square preserve signs and carry the unseen rows to the unseen rows. Write $H$ for the square subgroup and $h=(q-1)/2$ for its order. Both primes are $3\bmod 4$, so $-1$ is a nonsquare and $h$ is odd.

1. Translate each panel by $-\sum_{r\in S}r/k$ in the field. This uniquely centers its sum at zero since $k$ is invertible. Each centered panel accounts for $q$ translates.
2. On a centered panel let $M=\sum_{r\in S} r^2$. Scaling by $a\in H$ multiplies $M$ by $a^2$. Squaring permutes $H$, so every nonzero $M$ can be sent to exactly one of $1,-1$ by a unique allowed multiplier. A normalized panel with nonzero moment thus represents $h$ centered panels. For $M=0$ enumerate every centered panel with weight one, retaining any symmetries.
3. Enumerate increasing prefixes of length $k-2$. For each target $M=-1,0,1$, the prefix fixes the sum $v$ and sum of squares $w$ of the final two labels. Their product is $(v^2-w)/2$, so at most one unordered pair works. The [program](centered.cpp) tabulates all distinct pairs, checks uniqueness and appends only increasing endings above the prefix.

Two bitmaps record the patterns seen once or more and twice or more. Their difference gives the singleton count $s$. Every row pair agrees on exactly $h$ core columns, checked directly. Thus distance is at least $s-h$. Whenever improvement is possible the replay compares every pair of unused rows on $J$. It also checks the witnesses directly by comparing columns on the panel.

For each $s$, multiply the weighted centered count by $q$ to count all panels. To compare with [the triple search](singletons.cpp), multiply this result by $\binom{k}{2}/\binom{q}{2}$. This counts panels containing $0,1$ by double counting incidences with unordered pairs, since one orientation of any pair has square difference and can be sent to $(0,1)$. The replay checks divisibility and the total $\binom qk$. Counts and intermediate products fit in 64 bits.

## Three orbits at 43 singletons

At $q=127$ put $D=\{0,1,2,4,8,16,32,64\}$ and let $W$ be the eight-row panel in the last example. The program computes each stabilizer by testing all $127\cdot63$ allowed affine maps.

| Representative | Stabilizer order | Panels containing $0,1$ | All-pair distance | Unseen distance |
| --- | ---: | ---: | ---: | ---: |
| $D$ | 7 | 4 | 13 | 13 |
| $3D$ | 7 | 4 | 12 | 12 |
| $W$ | 1 | 28 | 8 | 12 |

Each representative has 43 singletons. The three all-pair distances separate the orbits. A stabilizer of order $b$ gives $127\cdot63/b$ panels, hence $\binom82/b$ containing $0,1$. Their sum of 36 exhausts the frequency at 43. In particular the two panels related by the nonsquare multiplier 3 have different distances.

## Replay

Run from the checkout root. No input files or random seed are needed. Standard output lists nonzero frequencies for panels containing $0,1$ as in [singletons.md](singletons.md). The three shared histograms agree byte for byte. Standard error gives leaf counts in moment order $-1,0,1$, minima and witness differences.

```sh
c++ -std=c++17 -O3 -Wall -Wextra -pedantic artifacts/h-paley/centered.cpp -o /tmp/centered
/tmp/centered 31 8
/tmp/centered 127 6
/tmp/centered 127 7
/tmp/centered 127 8
```

| $q$ | $k$ | $-1$ | $0$ | $1$ | Min singletons | Min unseen distance |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 31 | 8 | 8,209 | 8,235 | 8,207 | 25 | 10 |
| 127 | 6 | 320,521 | 320,838 | 320,478 | 2 | 0 |
| 127 | 7 | 5,540,037 | 5,540,406 | 5,540,176 | 15 | 2 |
| 127 | 8 | 83,101,635 | 83,103,129 | 83,101,607 | 43 | 12 |

For a runtime estimate, one sequential replay on arm64 macOS with Apple Clang 21.0.0 took about 0.1, 0.1, 64 and 72 seconds respectively, excluding compilation.
