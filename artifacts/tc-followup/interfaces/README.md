# How much of the answer comes from identifying the winning tiles?

On the constructed [fixed public bank](../reviews/price/review.md), a reader returning **only the optimal first loss** at every rational second-loss ceiling determines the full list of *paired* tile values up to relabeling. A reader returning **only a winning mask** can recover every labeled second-task cost. It also reveals the complete order of the first gains when these are distinct. The two services discard different information.

| Output besides infeasibility | Class | Necessary bits | Sufficient bits |
|---|---|---:|---:|
| One mask and its exact first loss | Whole bank | 15,928 | 15,928 |
| Exact first loss alone | Whole bank | 15,558 | 15,559 |
| One mask alone | Whole bank | 8,340 | 15,717 |
| One mask alone | Unknown lexicographic priority | 8,334 | 8,334 |
| One mask alone | Public lexicographic priority | 7,964 | 7,964 |

The first row is the [earlier result](../codec/README.md). The label cost in the second comparison is either 369 or 370 bits. Prices alone still cost most of the payload on this family. Only the last two rows restrict how first-task preferences can vary. These are mathematical storage bounds on a constructed BF16 bank. No empirical percentage of trained projections satisfying the numerical gain conditions is claimed. [Plan](../plans/interfaces.md) · [Implementation](values.py) · [Integer comparisons and controls](check.txt)

## Contracts

Use exactly the weights and public encoded W4 and A8 banks of the [normal-scale construction](../normal-bits/construction.md). The supplied BF16 weights and activations have nonzero magnitudes respectively in $[2^{-12},2)$ and $[2^{-14},16)$. The weights are fixed. The unknowns are the two original activation batches consistent with that bank, including nearest-even ties at cell endpoints. Shape 4,864 by 896, $g=76$ tiles, 32 columns per task. Each tile can switch from /8 to /7 on the shared weight. Activations use /127. The [grid, clipping and identity transforms](../../tc-overnight/plans/shared.md) are fixed. A packet serves every ceiling including equality without source access. Charge fixed-length bits or the maximum length of a prefix-free code. Supply all public data to the reader.

Write the two exact losses for a switched set $S$ as
$$
              (f_0-\sum_{i\in S}a_i,\ b_0+\sum_{i\in S}p_i).
$$
The first gain $a_i$ is the first /8 minus /7 loss. Second price $p_i$ is the second /7 minus /8 loss. On the **whole** bank each exceeds $L=80{,}192{,}465$ and each within-source range is below $R=1{,}277{,}318$ by the [public calculation](../reviews/price-challenge/capacity.py). For either list $z$ with mean $\bar z$, any $j$-set has
$$
       \left|\sum_{i\in S}z_i-j\bar z\right|
       \le j(g-j)R/g\le gR/4 < L/2 .
$$
Subtract the outside mean from the inside mean and multiply by $j(g-j)/g$. This proves strict separation by count simultaneously in *both* coordinates. Every optimum has largest affordable cardinality. Just before any new count becomes affordable, **every** mask at the preceding count is affordable.

## Inverting a value-only service

Search the public $2^{-88}$ loss grid for the first feasible budget $b_0$. Read $f_0$ there. At a ceiling above all second losses read $f_g$. Then $(f_0-f_g)/g=\bar a$. For any feasible ceiling, the nearest integer to $(f_0-f)/\bar a$ is the optimal switch count by the strict bound. This also works when the service never reveals a count. Use binary search for the least ceiling $\beta_j$ attaining each count. The [138-bit range argument](../reviews/price-challenge/ties.md) applies to each search.

At $\beta_j$ the service buys the $j$ cheapest tiles and within the last equal-price group takes the largest first gains. Hence $(\beta_j-\beta_{j-1}, f_{j-1}-f_j)$ lists all the pairs $(p_i,a_i)$ in increasing price and decreasing gain within ties. This determines every attainable loss pair. Permuting the paired tile values leaves the service unchanged. Supplying masks too would recover the labels even through ties by [subtracting the final masks of consecutive runs](../reviews/price-challenge/ties.md).

Write $N_1,N_2$ for the separate [lower counts](../reviews/price/counts.py) with the [prefix correction at length 511](../reviews/price-challenge/review.md), and $U_1,U_2$ for the separate [codec radices](../codec/codec.py). The two source batches may be chosen independently. At most $g!$ labeled tables can produce one value function. Thus at least $N_1N_2/g!>2^{15557}$ different addresses are required. This argument uses a finite set of ceiling queries and permits arbitrary optimal ties. A zero-error random code with a sure cap cannot improve it.

### Efficient upper index without labels

The code takes each task's **all-/7 loss** and its signed changes to /8. In the notation above these are $(f_0-\sum a_i,a)$ and $(b_0+\sum p_i,-p)$. Sort the second task's signed gains (the negatives of the prices) and apply the same permutation to the first. Sort equal second gains by first gain. The [first-task coder](../codec/README.md) works as before. Modify the second to rank nondecreasing vectors with repeats. Each vector is assigned to its first containing cube $s$ and written $s+r_i$, with digits bounded by $T=n-1$. When $s>0$ force the last digit to $T$. Use the same positive rational mass from the same affine expressions, now summed only over sorted words. Its value is linear in $1,s,\sum r_i,\min r_i$. Prefix floors again allocate enough addresses for all aligned baselines.

Within a prefix, allow $h$ remaining free nondecreasing digits from $a$ to $T$, and append the fixed $T$ if required. The number is $W=\binom{T-a+h}h$. Their free digit sum over all words is $h(a+T)W/2$ by reflection. Before any digit is fixed the sum of their minima is
$$
                  aW+\binom{T-a+h}{h+1}
$$
by summing the positive tails. The formula gives $T$ also for $h=0$ with a forced final digit. After fixing the first digit just use it for the minimum. Subtract two tails to obtain the prefix mass before the next digit. [Ranking and unranking](values.py) use the same bin search and cumulative rounding as the labeled index. The product of the first radix and the sorted second radix is below $2^{15559}$, with no division by an assumed orbit size in this upper bound. The rare repeated gains are included. The logical code uses 15,559 bits. Byte packing with one pad bit takes 1,945 bytes.

## Inverting a choice-only service

The mask supplies the count directly. Find the same thresholds $\beta_j$, recovering the entire sorted price list. At each end of an equal-price run, the mask is the unique set of all tiles up through that price. Consecutive run-end differences assign **every second price to its label**. Now we can request the largest second loss over all $j$-sets. It admits every such set and no larger one. Every returned mask maximizes the sum of first gains among $j$-sets. Distinct first gains thus reveal their permutation. Equal first gains can leave the ordering undetermined. A constant first-loss offset is invisible.

For a checkable restricted class, order the first gains $a_1<\dots<a_g$. Require that among equal-size sets the one containing the largest differing index always wins. For each $j$ and $1\le h\le\lfloor j/2\rfloor$ test
$$
                 a_j+\sum_{i=1}^{h-1}a_i>\sum_{i=j-h}^{j-1}a_i.
$$
This is necessary and sufficient by canceling the common part and comparing the worst disjoint sides. Call this class lexicographic priority. It includes a common baseline plus any strictly superincreasing sequence of increments. The private first gains can realize increments $1,2,\ldots,2^{75}$ in powers of two on the $2^{-83}$ grid, under any label permutation. All fit in the [private alphabet](../reviews/price/lower.md). The [replay](check.py) constructs such a full-size example.

If priority is public, $N_2$ inputs are distinguishable and $U_2$ addresses suffice. If private, the two counts multiply by $76!$. Their respective ceilings are exactly 7,964 and 8,334 bits. To serve, sort the second prices to determine the count, then scan in decreasing priority. Include each tile if it leaves enough budget for the cheapest possible completion of that count. This takes $O(g^2)$ arithmetic operations with a sorted remaining list, after decoding. To check the condition at setup, sorted prefix sums take $O(g^2)$ comparisons including the tests. A service promising the restricted contract can omit the first-task baseline and magnitudes.

### Same two rankings, different decisions

On the whole bank the two orders alone cease to suffice even with every $p_i$ known. Choose distinct first gains and order positions from lowest to highest. In any four consecutive positions, denote the tiles by $1,2,3,4$ locally. Suppose $p_1$ is cheapest and $p_4$ dearest in that window, with distinct prices. Take all higher positions $H$ and allow
$$
       b_0+\sum_{i\in H}p_i+\max(p_1+p_4,p_2+p_3).
$$
The answer is $H$ plus either 14 or 23. No larger set is affordable. Omitting a tile of $H$ is worse than taking $H$ plus 23, even ignoring the budget. With all of $H$, pairs 24 and 34 are too expensive. Earlier positions cannot improve on both affordable choices. For unequal tested gaps the switch between 14 and 23 reveals whether $a_4-a_3>a_2-a_1$ or the reverse. At equality either mask is legal, as with consecutive first increments and prices. The lower-bound construction uses distinct gaps. For the first four positions use consecutive second prices, in increasing order. First increments $(0,1,2,4)$ and $(0,2,3,4)$ give opposite forced decisions even with identical strictly increasing gain order. The first passes every lexicographic test on this four-tile window. The second fails at $j=4,h=2$.

Each favorable window tests two gaps at distance two in the ordered gap sequence. These edges form a forest, so any set of outcomes can be realized simultaneously by ranking the $g-1$ gaps in a topological order and taking their sizes to be $1,\ldots,g-1$ gain ticks. All the partial sums again fit the private alphabet. For a fixed second input among the $N_2$ with distinct prices and uniform permutation $\pi$ of first preferences, the expected number $F(\pi)$ of favorable windows is $(g-3)/12$. Each window needs the first and last prices to be the specified extremes. This uses no independence between windows. Since any oracle identifies the first permutation, at least
$$
 N_2\sum_\pi 2^{F(\pi)}
 \ \ge\ N_2\,g!\,2^{(g-3)/12}>2^{8339}
$$
answers must be distinguished. For sufficiency, retain the second table and the $g$ first gains after subtracting their minimum, measured in gain ticks. The [public private-range bound](../reviews/price/upper.md) puts the digits in $0,\ldots,n-1$ with some zero. There are $n^g-(n-1)^g$ such words. Together with $U_2$ this takes at most 15,717 bits. Cardinality is determined first, making the common shift irrelevant. The general choice-only gap remains substantial.

## Costs and verification

Direct construction evaluates the exact reference and both decoded alternatives on both batches. An encoder with a trusted public priority promise and choice-only requests can omit the entire first batch. To verify that promise it must buy the first gains or equivalent evidence. The permutation and priority checks come after this work. The sorted price index adds at most $O(\log(1+C)+g\log(1+n))$ prefix evaluations with binomial coefficients of order at most $g+1$ and polynomial bit complexity. $C$ is the maximum normalized common shift. The value-only decoder reconstructs an unlabeled loss table and can enumerate $2^g$ masks to optimize, or retain a pruned frontier. The choice-only upper bound can use the same search after resolving cardinality. No search speedup follows from storage. The inversions in the lower bounds use repeated rational queries to a packet and are unnecessary for normal service.

Run from the repository root with Python 3.11, assertions on.

~~~sh
set -e
x=artifacts/tc-followup/interfaces
shasum -a 256 -c "$x/inputs.sha256"
(cd "$x" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/check.py" | cmp - "$x/check.txt"
~~~

The [replay](check.txt) inverts all 6,561 four-tile value curves in a small grid, checks the ordered code on small complete examples, tests a repeated-price full bank, counts all seven-tile order and window outcomes and constructs two full-shape mask counterexamples. It uses exact integer comparisons for the large bit counts. For a trained-model comparison, see the [separate plan for serving decisions](../plans/serving.md). A practical next question is how much a coarser budget or loss tolerance changes this answer.
