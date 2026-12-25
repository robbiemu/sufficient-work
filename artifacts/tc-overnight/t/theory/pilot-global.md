# A sharp 57-inversion cutoff after twelve row deletions

Fix two population orders on 64 IDs before the uniform 32-ID draw, with
the same tie priority as in final scoring. Let $X$ count sampled
disagreements. **If deleting at most twelve IDs leaves at most two
population disagreements, a bad order has**
$$
 \Pr(X\le57)\le
 \frac{91221158388108425}{1832624140942590534}
 <0.04978.
$$
Bad means at least 505 disagreements, equivalently Kendall $\tau<1/2$.
The [58-inversion obstruction](pilot-cover.md) already has a nine-row
cover, so 57 is the largest valid count cutoff for this class. The
fraction above is an upper bound. The exact worst risk at 57 and the
unrestricted cutoff remain open.

This is a population hypothesis. A pilot that finds twelve deletions in
its sample cannot infer the hypothesis. Per fixed bad order, risk is
over the random sample. The [pre-ranking extension principle](prehead.md)
also applies under the stated deletion hypothesis. Every permitted
restriction with $X\le57$ extends by appending unprobed IDs in identical
order. Consequently 57 is also the largest population inversion promise
admitting probability-one coverage with this risk limit in that oracle.

## A graph with 187 missing pairs

Regard disagreements as edges. Mark twelve IDs witnessing the hypothesis,
padding if necessary, and call the other 52 ordinary. Discard all ordinary
edges and any additional edges needed to leave 503. This can only enlarge
the pass event. The resulting graph has
$\binom{64}2-\binom{52}2-503=187$ missing pairs touching the marked IDs.
The proof works for all such simple graphs.

Choose the three marked IDs having the fewest ordinary neighbors. Call
them auxiliary and denote their ordinary degrees by $b\le c\le d$.
The other nine marked IDs are the core. Each core row has at most
$L=52-d$ missing ordinary neighbors. Write $g$ for the number of missing
pairs among the three auxiliary IDs. The missing pairs touching the
core have budget
$$
 T=187-(156-b-c-d)-g.
$$
The [integer replay](pilot_global.cpp) first uses the larger budget with
$g$ subtracted as zero while allowing all three auxiliary pairs to be
missing. If this bound reaches 0.0475, the replay separates all eight
patterns of those pairs and uses the corresponding $T$. The preliminary
budget can be at most $9L+\binom{12}2$, which leaves 17,746 triples.

Suppose the sample takes $r$ core rows, a particular set of $k$ auxiliary
rows and $n=32-r-k$ ordinary rows. We charge all samples with $r\le1$,
giving $\binom{55}{32}+9\binom{55}{31}$. A sample with at least ten marked
IDs has at least $320-55-187=78$ edges. Thus it remains to consider
$r\ge2$ and $r+k\le9$.

For fixed marked selections let $m$ count the missing pairs between
selected marked IDs. For ordinary row $i$, let $p_i$ count missing
incidences to the selected core and $q_i$ count actual edges to the
selected auxiliary rows. Write
$$
 A=\sum_i p_i,\quad D=\sum_i q_i,\quad
 Z=\sum_{i\text{ sampled ordinary}}(p_i-q_i),\quad
 t=32r-\binom{r+1}2+\binom k2-57.
$$
There are $32r-\binom{r+1}2$ sample pairs touching the core. Counting
the additional auxiliary pairs gives the pass condition $Z+m\ge t$.

## Bounding the ordinary choices

For any integer $s$ from 1 through 12, a passing ordinary sample
contributes at least one to $(Z+m-t+s)_+/s$, where $x_+=\max(0,x)$.
We need a convex upper bound on the sum over ordinary samples. The
positive weights are at most $r$ and the negative magnitudes at most $k$.
We have $A\le rL$ and $D\le k(52-L)$.

For an upper bound fill the first $A/r$ positions with weights $r$ and
the last $D/k$ positions with weights $-k$, interpolating linearly between
the two nearest integer lengths in each variable. For $k=0$ use no
negative weights. To justify this, split each vector of bounded weights
with fixed sum into convex combinations of vectors having at most one
partial coordinate. Two partial coordinates can always be varied in
opposite directions up to a boundary. Then round the partial coordinates
to either endpoint with their original means. Convexity of the sum of
hinges bounds the initial value by the average. For each rounded pair
of lengths the two supports fit disjointly. If they overlap, move a
negative weight from an overlapping site to an empty site. Pair samples
that differ only in which site is selected. Their two values of $Z$ have
unchanged sum and increased spread, so the move can only increase the
hinge sum. Samples taking both sites or neither are unchanged.

For integer lengths $i,j$ the resulting hinge sum is
$$
 \sum_{x,y}\binom ix\binom jy\binom{52-i-j}{n-x-y}
       (rx-ky+m-t+s)_+.
$$
Impossible binomial coefficients are zero. Denote its interpolation by
$H_s(A,m)$ for fixed $D,r,k$. It is increasing and convex separately in
$A,m$. Its increments in $A$ are nondecreasing in $m$. Indeed, adding
one more positive site increases a hinge by an amount nondecreasing in
the starting sum and in $m$. To compare successive increments, use
exchangeability to add the same new site to both nested supports. This
proves the claims at integer lengths and hence after interpolation.
At half-integer $m$ averaging the adjacent integer hinge sums is exact,
since all breakpoints in $m$ are integers at rounded lengths.

## Exactly two core rows

For a core pair let $e$ indicate its missing edge and let $x,y,z$ in
$\{0,1,2\}$ count its missing incidences to the three auxiliary IDs in
order. For each of the eight possible auxiliary selections, $D$ is the
sum of selected auxiliary degrees and $m$ is $e$ plus the corresponding
entries of $(x,y,z)$ and the missing pairs inside that selection.

Use the smallest upper count from the hinges divided by $s$, capped by
the total number of ordinary choices. For $A\le15,D\le10$ or
$k=0,A\le30$, the replay instead uses a direct bound. Enumerate every
multiset of 52 integer weights in $[-k,2]$ whose positive and negative
totals are $A-v,D-v$ for $0\le v\le\min(A,D)$. This permits every
possible cancellation in the weights $p_i-q_i$. Count passing selections
by the number taken of each weight and maximize separately for each
required threshold. The thresholds $t-m$ range from $-3$ to 7.

Sum the eight upper counts for that core pair. For each cost
$a=A+x+y+z+8e$ take the maximum of these sums over feasible values,
allowing $0\le A\le\min(T,2L)$ and all choices of the other four
entries. Call this maximum $f(a)$, using zero for empty classes.
Over all 36 pairs the total cost is at most $8T$. Each missing core to
ordinary or core to auxiliary incidence appears eight times. Each
missing core pair contributes eight once.

The replay finds a nondecreasing affine majorant of $f$, checking it
at every integer cost, or uses the constant maximum. Sum the majorant
over the 36 pairs using their cost budget. This gives the bound in
`two`, with no need to choose a common optimizing overlap across pairs.

## Three or more core rows

Fix $r$ and the selected auxiliary set. Let $w$ be the number of missing
pairs inside that auxiliary set. Write $u_0$ for the total number of
missing marked pairs touching the core, including pairs with unselected
rows. For each core row $i$ let $a_i$ count its missing ordinary neighbors,
$l_i$ its missing neighbors in the core and $v_i$ its missing incidences
to selected auxiliary rows. Define
$$
 y_i=\min(l_i,r-1)+2v_i,\qquad M=r-1+2k.
$$
Then $0\le a_i\le L$, $0\le y_i\le M$, $\sum a_i\le T-u_0$ and
$\sum y_i\le 2u_0$. For any core selection $J$ of size $r$,
$$
 A=\sum_{i\in J}a_i,\qquad m\le w+\tfrac12\sum_{i\in J}y_i.
$$
Every missing selected core pair is counted at both endpoints before
halving. A selected core row has at most $r-1$ selected core partners,
so the truncation is safe.

It suffices to enumerate $0\le u\le\min(T,\lceil9M/2\rceil)$ and use
the bounds $\sum a_i\le T-u$, $\sum y_i\le2u$. Indeed take
$u=\min(u_0,\lceil9M/2\rceil)$. The bound on $\sum y_i$ uses all nine
rows even though only $r$ are drawn.

For each $u$ and each radius $s$ we must upper-bound
$$
 \sum_{|J|=r} H_s\left(\sum_{i\in J}a_i,
                      w+\tfrac12\sum_{i\in J} y_i\right).
$$
First fill both budgets as far as their caps permit. The maximum is
attained by filling both nine-entry vectors greedily from the same end.
To see this, hold one vector fixed. The expression is convex in the
other, so all but at most one entry can be pushed to a boundary by the
two-coordinate argument above. Do this for each vector. If two rows
are oppositely ordered in the two vectors, swap their $y$ values. Pair
subsets taking exactly one of the two. The increasing-increment property
of $H_s$ shows that attaching the larger $y$ to the larger $a$ cannot
decrease the sum. Sorting proves the claimed bound.

The replay evaluates the concentrated vectors on every core subset,
divides by $s$, minimizes over the twelve radii, maximizes over $u$ and
caps by the total sample count for the class. The quick zero checks use
$A\le\min(rL,T-u)$ and $m-w\le\min(u,\binom r2+rk)$. Summing over
all marked selections completes the proof.

## Checks and scope

Run from this directory with a C++17 compiler supporting 128-bit
integers. The [transcript](pilot_global.txt) gives the expected output.

```sh
tmpdir=$(mktemp -d)
clang++ -std=c++17 -O2 -Wall -Wextra pilot_global.cpp -o "$tmpdir/pilot_global"
"$tmpdir/pilot_global"
```

The largest upper count occurs at $(b,c,d)=(16,16,16)$. Twenty times
that count is below the denominator by 8,200,973,180,422,034. The replay
uses integer arithmetic, rounding upper counts upward. Each unscaled
hinge sum is at most $69\binom{52}{26}$ since even all $n$ ordinary
weights equal to $r$ and all marked pairs missing give hinge argument
at most $57+12$. Interpolation multiplies by at most
$r\max(k,1)\le18$. The replay uses 128-bit arithmetic for the subsequent
weighted sums and cross products.

For the direct check take three core rows and one specified auxiliary
row. Every core row misses the first ten ordinary IDs. The auxiliary
row has edges to ordinary IDs 10, 11 and 12. Its nine pairs with the
core are missing, as are the eight core pairs touching the first core
row. The other core pairs are present. A core triple containing the
first row has $m=5$. If the sample takes ordinary IDs 1 through 10 and
misses 11 and 12, then $Z=29$, giving $Z+m=34\ge33$. A triple omitting
the first row has $m=3$ and fails with those same ordinary choices.
Enumerating subsets of the twelve active ordinary IDs and counting
completions on the other forty gives 8,143,660,543,200 passes, below
the corresponding class bound of 124,370,623,104,000.

This calculation is offline. The pilot still uses 32 probes and the
ordinary sampled inversion count. No model outcomes enter the proof.
An unrestricted counterexample at 57 would have to leave at least
three disagreements after every twelve deletions and evade the
[degree projection bound](pilot-projection.md). Whether such orders
can exceed 5% is the remaining question.
