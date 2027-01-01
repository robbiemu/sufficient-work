# How many pairs must a single ratio handle?

For each [positive triple list](ratio-levels.md) $A_t$ separately, orient its unordered pairs in square order. Each pair has three possible destinations, indexed by which of the three ratios we use and by the ratio's field value. **Capacity** is the number of pairs allowed at one destination. We want to minimize the number of unassigned pairs. The answer is an input to a sufficient condition for decoding. The matching computation itself is not part of the decoder.

## What the exact check does

For capacity $D$, **peeling** takes any destination with at most $D$ remaining pairs and gives it all of them. Those pairs disappear and the destination is never used again. Every destination still incident to a surviving pair therefore has its entire capacity free. Any maximum assignment on the surviving graph extends by all the peeled pairs, and no assignment on the original graph can cover more. At higher capacities the pairs already peeled can stay assigned.

For the **optimum**, run bipartite matching between surviving pairs and $D$ copies of each destination. The program uses shortest augmenting paths in batches, then checks the assignment against every original pair and capacity. The last unsuccessful alternating search gives a set $S$ of pairs, with $N(S)$ their distinct destinations. For every nonempty residual the program also checks
$$
                 |S|-D|N(S)|=\text{number unassigned}.
$$
No assignment can do better, even with the removed pairs available. This double check requires no assumption on the speed of the matching algorithm. The proof of [the sufficient test](ratio-levels.md#count-small-generating-sets-first) needs only existence of an assignment.

## Results

The first capacity clearing **every** list at a prime has the following distribution over $7\le p<50000$, $p\equiv3\bmod4$. There are 2582 primes, 184,802 nonempty lists and 845,399,127 pairs. The two edgeless primes are 7 and 11.

| Method | 0 | 1 | 2 | 3 | First needing more than one |
|---|---:|---:|---:|---:|---:|
| Peeling | 2 | 749 | 1790 | 41 | 191 |
| Optimum | 2 | 1289 | 1291 | 0 | 1031 |

The largest initial degree at one destination is **24**, at 43391. Even there two places per destination suffice. The next table lists selected fields. Residual counts sum over lists at capacity one. The two capacities in the last columns require zero residual at every list.

| $p$ | Lists | Largest list | Pairs | Peak degree | Left by peeling | Left at optimum | Peel capacity | Optimal capacity |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 31 | 3 | 3 | 5 | 2 | 0 | 0 | 1 | 1 |
| 127 | 5 | 8 | 86 | 3 | 0 | 0 | 1 | 1 |
| 191 | 7 | 13 | 160 | 6 | 26 | 0 | 2 | 1 |
| 1031 | 17 | 35 | 2533 | 8 | 440 | 3 | 2 | 2 |
| 4091 | 32 | 69 | 20576 | 9 | 0 | 0 | 1 | 1 |
| 8191 | 45 | 84 | 53325 | 8 | 0 | 0 | 1 | 1 |
| 131071 | 181 | 417 | 3622342 | 14 | 202499 | 0 | 2 | 1 |
| 524287 | 363 | 1152 | 29344715 | 19 | 2516374 | 544518 | 3 | 2 |

* At 191, $t=0$ gives 13 labels and 78 pairs. Peeling leaves 26. A [78-digit witness](ratio-levels.py) chooses one of the three ratios for each pair in lexicographic order and uses every chosen destination only once.
* At 1031 the same level gives 35 labels. Put $U=\{12,40,45,48,54,160,529,730,751,947\}$ and $V=\{23,98,242,540,576,764,994\}$. Exactly 30 pairs have all three ratios in $U\times V\times U$. They have only $10+7+10=27$ destinations. Three pairs must be left out, and the matching attains this bound.
* At 131071 only $0,\pm32,\pm40$ leave pairs after peeling at one. All admit capacity one.
* At 524287 only $t=\pm232$ need capacity two. Each has 662,976 pairs. Peeling leaves 649,864 at one and 541,975 at two. The first residual uses only 377,605 destinations. Its deficit of 272,259 per level is exact.

These small optimal capacities **cannot** be extrapolated to an absolute constant, even allowing a sublinear residual per list. See [the class number bound](classes.md). That bound also explains why the largest lists need not occur at zero.

## Replay

Use [ratios.cpp](ratios.cpp) with [panel.hpp](panel.hpp) and C++17. In this directory the following commands use one local CPU process at a time.

~~~sh
work=$(mktemp -d)
c++ -std=c++17 -O3 -Wall -Wextra -pedantic ratios.cpp -o "$work/ratios"
"$work/ratios" --match --details 1031
"$work/ratios" --match --details 31 127 191 4091 8191 131071 524287 > "$work/match-huge"
"$work/ratios" --match --sweep 7 50000 > "$work/match-small"
python3 -B classes.py "$work/match-huge"
python3 -B ratio-levels.py
~~~

* `level` and `owner` give $p,t$, list size and largest initial degree, then residuals at capacities zero through the first success, for peeling and matching respectively.
* `hall` gives $p,t,D,|S|,|N(S)|$ and the optimal residual.
* `ratio` and `match` summarize one field by $p$, number of lists, longest list, peak degree, capacity clearing all lists and the first level requiring it. Then come the summed residuals starting at zero, stopping **before** the successful capacity. For no edges the level field is zero and there are no residual columns.

See [digests](digests.txt) and the independent [verification](verification.md). The [combined replay](replay.py) includes the detailed runs and adds the sweep with `--survey`.
