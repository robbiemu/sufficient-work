# Four squares in the six-cycle branch

Take the two local conditions of [the Klein classification](orbits/klein.md#statement), a nonuniform unsigned key with both moving vectors nonzero and minimum degree four in both parts. [The reduction](orbits/many.md#the-exact-remaining-test-on-four-labels) gives the following test for a surviving family using at most five projective orbits. The condition is on a transitive set of four distinct nonzero squares. In transitive order scale its source to 1 by a square scaling, giving a unique tuple $(1,a,b,c)$. For every pair $i,j$ and triple $i,j,k$ of the four points one needs
$$
 T(0,i,j)=t,\qquad T(i,j,k)=h,\qquad Q(0,i,j,k)=-h,              \tag{1}
$$
where $T,Q$ are the restored row product sums on triples and quartets. Require $(t,h)\ne(0,0)$, twelve distinct directed ratios, and four distinct projective orbits of the five-sets $\{\infty,0,i,j,k\}$. A realization gives 48 edges by direct construction. Here is [the cyclic version](cyclic.md#the-other-sign-of-the-test).

## Enumeration

[The program](faces.cpp) tests through the distinct-ratio requirement. It would print any remaining candidates for an orbit check. The counts have the following meaning.

1. **Pairs.** Start with $a,b$ in one [positive list](classes.md), oriented by $b-a$ square. These enforce the two levels on $0,1,a$ and $0,1,b$.
2. **Lines.** Require $b/a$ on the same level, enforcing $T(0,a,b)=t$.
3. **Faces.** Compute $h=T(1,a,b)$ from the level at $(b-1)/(a-1)$. Require $Q(0,1,a,b)=-h$, adding one for the border to [the fourth lookup](panel.hpp).
4. **Forks.** At one $a$ join two outgoing choices $b,c$ having the same $h$, ordered with $c-b$ square.
5. **Thirds.** Require the third face through 1, using $b,c$. This is the last pair check on $t$.
6. **Exact.** Check the opposite face, scaling by $1/a$. This finishes (1).
7. **Nontrivial.** Remove $t=h=0$.
8. **Unique.** Require twelve distinct directed ratios.

The first three stages count normalized three-sets and the remaining stages count normalized four-sets. Every difference required by the transitive order is imposed once. No quotient by inversion or projective equivalence is taken. The number of normalized four-sets is at most $\binom{(p-3)/4}{3}$, within the unsigned 64-bit counters on the tested range.

| Primes $p\equiv3\bmod4$ | Fields | Pairs | Lines | Faces | Forks | Thirds | Exact | Nontrivial | Unique |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $7\le p<100000$ | 4807 | 4487178458 | 54444708 | 887906 | 1425 | 78 | 75 | 20 | 0 |
| $100000\le p<200000$ | 4198 | 19465207307 | 152498418 | 1502966 | 702 | 17 | 17 | 1 | 0 |
| Combined | 9005 | 23952385765 | 206943126 | 2390872 | 2127 | 95 | 92 | 21 | 0 |
| $p=131071$ in the second interval | 1 | 3622342 | 28125 | 291 | 0 | 0 | 0 | 0 | 0 |
| $p=524287$ separately | 1 | 29344715 | 120003 | 609 | 0 | 0 | 0 | 0 | 0 |

At 1471 the tuple $(1,302,152,304)$ has all twelve ratios distinct and passes the first three faces with $t=h=0$. The remaining triple and quartet give 32 and 0. At 26111 and 119039 ten **balanced** tuples in total meet the twelve-ratio test. They use only two or three orbits. Balance cannot be silently included among the negative results.

## The nonzero solutions

In each of the 21 fields with a nontrivial solution there is precisely one normalized tuple. This explains a common feature of the failures. Reciprocal reversal
$$
                 (1,a,b,c)\longmapsto (1,c/b,c/a,c)
$$
preserves the order and (1). Indeed inversion reverses differences of squares up to square factors. Pair levels are unchanged by interchanging the two points and scaling. For a triple of squares, inversion exchanges its triple moment and the negative of the quartet with zero, by the [transport formula](orbits/orbit.md#transport-with-the-diagonal-retained) with zero corrections in transitive order. Hence a unique solution must have $c=ab$. This repeats directed ratios, for example $a/1=c/b$.

At 239 the tuple $(1,50,110,3)$ has $t=0,h=8$. It is a geometric progression and gives 6 ratios and 18 edges. At 130411 the tuple $(1,32471,96227,69768)$ has $t=188,h=-380$ and gives 8 ratios and 24 edges. Eleven of the 21 tuples are of the first kind, ten of the second. All 21 use two orbits and give 24 distinct normalized five-row lists with identical histograms within each example. The 48-list condition remains open outside the searched range.

## Replay

The [95 tuples](faces.txt) give $p,a,b,c,t,h$ after the third face, from an independently instrumented replay. [Physical row checks](faces.py) reconstruct every product, the canonical projective orbits, the normalized lists and their complete moment vectors. In this directory run

~~~sh
python3 -B faces.py
work=$(mktemp -d)
c++ -std=c++17 -Wall -Wextra -pedantic -O3 faces.cpp -o "$work/faces"
"$work/faces" 31 127 191 659 1031 4091 8191 131071 524287
"$work/faces" --sweep 7 100000 > "$work/faces-100"
"$work/faces" --sweep 100000 200000 > "$work/faces-200"
cat "$work/faces-100" "$work/faces-200" | python3 -B faces.py --survey
~~~

The [combined replay](replay.py) checks the nine targets and the stored tuples. Its `--survey` option repeats both complete sweeps, checking coverage, totals and [digests](digests.txt). These results leave the general degree-pruning implication open.
