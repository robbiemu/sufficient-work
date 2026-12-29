# Count only pairs with further common marks

This sharpens [the single-ratio bound](moments.md) by testing the existence of further common marks **one at a time**. The test does not require the further marks to be mutually compatible. It uses only signs and four-mark data in the marked prime promise. As there, assume every ordered panel of $k$ distinct finite rows is identified by its full histogram up to square-affine change, $7\le k\le8$ and $k\le p$.

## A smaller quantity

Take the [positive list](classes.md) $A_t$ and an oriented pair $x,y\in A_t$ with $\chi(y-x)=1$. Call $b'$ a witness if it is outside $\{\infty,0,1,x,y\}$, has the same skew sign to $x$ and $y$, and
$$
 W(i,j,b',x)=W(i,j,b',y)
 \qquad\text{for each }\{i,j\}\subset\{\infty,0,1\}.
$$
In particular this tests the fourth product when neither common mark of the pair is infinity. Count **distinct** such witnesses. Put
$$
 d_{t,j}(r)=\#\{(x,y)\text{ as above}:y/x=r,\ \text{at least }j\text{ witnesses}\},
 \qquad Q_{h,j}=\max_t\sum_r d_{t,j}(r)^h.
$$
At $j=0$ the moments are half the raw ones by orientation. For the initial label search it suffices to pay
$$
 \begin{array}{c|l}
 k&\text{work}\\\hline
 7&\widetilde O(p+Q_{3,2})\\
 8&\widetilde O(p+Q_{3,2}+Q_{4,3}).
 \end{array}                                                     \tag{1}
$$
Only the actual levels and their negatives are needed in each maximum. No computation of the witness relation by the decoder is required. The uniform bounds on these quantities are open.

Indeed the collision counted by $B_s$ has $s+1$ common marks including the border. For every transitive common triple, its normalization orders the children as a positive pair with the same signs to each of the other $s-2$ common marks. All three displayed tests hold for each other mark by the common through-four history. Under [signed transport](border.md#changing-which-row-plays-infinity) the row multipliers on the children coincide because their signs to the new pole agree.

The involution $f(x)=x/(x-1)$ with child swap takes this test to itself at level $-t$, with $\lambda,\nu$ exchanged. The determinant is nonsquare, so this last statement needs care. It permutes the three common marks $\infty,0,1$, with the old 1 becoming infinity, and sends $b'$ to $f(b')$. In the [full transport formula](orbits/orbit.md#transport-with-the-diagonal-retained), corresponding moments have identical diagonal corrections because the children have identical signs to the three other positions. The pole multipliers on the children also agree. Hence moment equalities and sign equalities survive. The inverse is the same operation.

Apply [the minimum-entropy argument](moments.md#the-entropy-argument) with all common marks as seeds and no assignments. The number of seeds is $s+1$, the exponent is $s-1$ and the two outer degrees now have exactly the stated restriction. This gives $B_4\le Q_{3,2}$ and $B_5\le Q_{4,3}$ for the fixed sign guesses and named positions, hence (1). One can likewise restrict to these pairs before applying partial ownership, using the same witness threshold for all seed sizes within a fixed $B_s$.

## Enumeration on a ratio

Scale by $x^{-1}$, keeping $\infty,0$ and sending the disputed pair to $1,r$. Write $a=1/x$, $c=1/y=a/r$. Then $a$ has signs $(+,-)$ to the fixed values $0,1$ in the convention $(\chi(a),\chi(a-1))$, as does $c$. Both have lookup $8I+7-p=t$. Conversely every such pair $a,c$ in the same list with $r=a/c$ and $\chi(r-1)=1$ gives one oriented pair by inversion.

Write $b=b'/x$ and $d=b/r$. The sign and moment on $\infty,0,b$ require $b,d$ to be in the same bin indexed by
$$
                   (\chi(b),\chi(b-1),I(b)).
$$
Here $b,d\notin\{0,1\}$, and $b\ne a$. Conversely these bin tests and the following two comparisons are sufficient.
$$
 I\left(\frac{b-a}{1-a}\right)=I\left(\frac{b-a}{r-a}\right),\qquad
 W(0,1,a,b)=W(0,1,c,d).
$$
Indeed $1-a,r-a,r$ are squares. Normalize the triple using the first two differences and compare the quartet after division by $r$. The [selected-level implementation](support.cpp) uses the original triple frames, and [the all-level implementation](supported.cpp) uses these divisions. The fourth lookup in [panel.hpp](panel.hpp) drops the border, a common additive constant.

## Combining with whole-configuration separation

A dyadic target equivalent up to logarithms to $Q_{h,j}=\widetilde O(p)$ is
$$
            |\{r:d_{t,j}(r)\ge u\}|=\widetilde O(p/u^h)
$$
for each level and every power of two $u\ge1$. Sum over dyadic ranges for one direction, and use the moment bound for the other.

An alternative is to count only $h$-sets of different $a$ at each ratio for which **all** four-subsets of $\{\infty,0,1,r\}$ and these $h$ additional labels are [separated through level $N$](../joint-search/whole.md#strengthened-reduction). That is, form all $\binom{4+h}4$ slots on the union. Denote the number of such sets by $Z_{t,j}(r)$ for the chosen $h,N$. By the pole count there, each successful partial choice bars at most $D=O_h(N^2)$ further labels, including repeats. This applies to the witness-filtered set just as to any other set of distinct candidates. Thus
$$
 d_{t,j}(r)^h\le (2D)^h+2^h h!Z_{t,j}(r).
$$
For any polylogarithmic cutoff $N$, the new target is therefore equivalent up to logarithms to bounding $\sum_r Z_{t,j}(r)$ by $\widetilde O(p)$ uniformly in $t$. The reverse bound uses $h!Z\le d^h$. The $h$ labels that give a moment need not arise together in a real collision. Only the individual support test is necessary here.

## What the filter removes

The first four columns after the prime sum **oriented pairs over all levels** with at least the stated number of witnesses. Each peak concerns a single ratio within a level. The final two columns maximize the power sum **on one level at a time**.

| $p$ | $j=0$ | $j=1$ | $j=2$ | $j=3$ | Peak at 2 | Peak at 3 | $Q_{3,2}$ | $Q_{4,3}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 31 | 5 | 5 | 5 | 0 | 1 | 0 | 3 | 0 |
| 127 | 86 | 58 | 34 | 10 | 2 | 1 | 16 | 3 |
| 191 | 160 | 126 | 84 | 38 | 4 | 3 | 232 | 150 |
| 1031 | 2533 | 1607 | 621 | 169 | 5 | 4 | 439 | 347 |
| 4091 | 20576 | 9096 | 2540 | 542 | 4 | 2 | 645 | 97 |
| 8191 | 53325 | 16856 | 3040 | 364 | 3 | 2 | 303 | 46 |
| 131071 | 3622342 | 350421 | 18789 | 735 | 2 | 1 | 434 | 18 |
| 524287 | 29344715 | 1504943 | 41489 | 812 | 2 | 1 | 915 | 14 |

At 524287 the raw oriented maxima are 27604242 and 210486758. Even **summing** the filtered third and fourth moments over all levels gives only 41747 and 812. The corresponding sums at 131071 are 19119 and 735. The maximum filtered third moment there occurs at $t=32$, while $t=40$ gives 419. These maxima can occur on different levels from the unfiltered maxima.

For a small failure of sufficiency, at $p=31,t=0$ the pair $(2,20)$ admits exactly 21 and 27 individually. Together they require $W(\infty,21,27,2)=W(\infty,21,27,20)$, which fails with 0 and $-8$. See [the cyclic check](cyclic.py).

The [dyadic check](tails.py) separates this improvement from a modular test. At $p=524287,t=232$ the least oriented ratio attaining the peak on that level is 161750 with 17 pairs. Of the 2380 four-subsets of the 17 corresponding labels, **2342** have 70 different invariants. The four labels 1259, 25495, 36791 and 98037 even pass separation through degree three. Yet none of the 17 pairs has **one** witness. Likewise at $p=131071,t=40,r=75371$, 296 of the 330 four-subsets pass distinctness and none of the 11 pairs has a witness. These are sets entering a moment estimate. They need not be simultaneous full-profile collisions.

## Replay

Each line of [the all-level table](supported.txt) contains $p,t,|A_t|$, the total number of witnesses counted with their respective pairs, then four consecutive groups for $j=0,1,2,3$. Each group contains the pair count, maximum degree, least ratio attaining that positive maximum (zero for no pairs), sum of cubes and sum of fourth powers. In the two programs the level size is checked at most 4096. Since at most $4096^2/2$ pairs contribute on a level with degree at most 4096, even the fourth power sum is at most $2^{59}$. Witness contributions are bounded by the pair count times $p$.

The [replay](replay.py) checks the digest, rebuilds the first six fields, checks nine selected levels including the two largest fields in the other implementation and checks every raw moment against [both orientations](moments.md). The [reader](supported.py) rebuilds the first three fields from physical row products. Use `--full` for the large dyadic examples, `--survey` to repeat the full witness census. No speed bound on either census is part of (1).
