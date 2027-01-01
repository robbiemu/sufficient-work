# Certificates at one table from the observation graph

Let $A$ be a raw sign Hadamard of order $d$ and $r=A\mathbf1$. Write $\tau(A)$ for the fewest addresses whose values in $A$ force this particular $r$ among **all** sign Hadamards of order $d$. In the [question from the structural review](../../records/f7f2ff04-d770-4f10-913e-695d0d24f6ff.md), this is the minimum integral hitting size. A deterministic tree computing the row sums must use at least $\tau(A)$ probes on this path. A certificate can use the entire known table in choosing the addresses. Its existence does not pay for finding them.

We first give two exact regimes with cheap certificates. We then study alternatives obtained by signed permutations of rows alone. Their minimum certificate cost can be expressed by an ordered list of restrictions on physical rows. At a typical column signing of Walsh it is
$$
                    (1/2+o(1))d\log_2 d .
$$
The lower bound applies to $\tau(A)$ itself. The upper bound here concerns just the stated alternatives. A different signed column pattern on exactly the same Walsh matrix can give $\tau(A)=d$. This is a fixed-table distinction within one orbit. The [template result](../hs-transcripts/templates.md) gives a near-linear **adaptive** identification tree when that orbit is promised. None of these bounds demonstrates the super-near-linear gap needed against [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

## Counting tree components

If $k$ entries of $r$ are nonzero, then
$$
                      d+k-1\ \le\ \tau(A)\ \le\ kd.                \tag{1}
$$
For the upper bound, read those $k$ rows. The squared norm of every possible output is $d^2$, so the other rows must have zero sum.

Make a bipartite graph on $2d$ vertices with the observed cells as edges. Every column is incident to an edge by the option to negate it. Every nonzero-sum row has an edge for the same reason. Suppose the observations are a certificate. For any consistent sign Hadamard $B$ and any component with row set $I$ and column set $J$,
$$
                        B1_J=1_I\odot r .                         \tag{2}
$$
Indeed simultaneously negating those rows and columns preserves all observations. Both tables must have the same output $r$.

Fewer than $d+k-1$ observations give at least $d-k+2$ tree components, counting isolated vertices, since only a tree has fewer edges than vertices in a connected component. At least two of the trees contain no zero-sum row. Both have edges. Take two such trees.

* If either tree has a row leaf $i$, exchange this row with any row of the other tree. Restore the one edge at $i$ by a row sign. In the second tree one can restore every observation by row and column signs, assigning successive signs outwards from a root. This leaves the columns of the first tree unchanged in sign. The new row at $i$ sums to zero over those columns by (2) for $A$, contradicting (2) for the new table.
* Otherwise each tree has a column leaf. Exchange a leaf from each, choosing its sign to restore its sole observation. For the first component this replaces one summand in (2) by a signed copy of a different orthogonal column, which is impossible.

This proves (1) using only signed permutations. A constant row gives equality at $d$. For $d\ge4$ a row with exactly one minus gives equality at $2d-1$. Indeed every other row sums to twice its entry in that exceptional column, by orthogonality. Reading the row and column suffices and all $d$ sums are nonzero. For example at $d=4$, Walsh in binary order costs four and the all-ones matrix minus twice the identity costs seven. The fractional hitting number is exactly $d$ at every center. Put weight $1/d$ on each address by [minimum change size](masks.md#from-short-descriptions-to-paths), and use the $d$ disjoint column flips for the reverse inequality.

## A list that is equivalent to a certificate

Now restrict the alternatives to $B$ obtained from $A$ by any signed row permutation. Let $\tau_{\rm row}(A)$ denote the resulting minimum. A rule chooses a nonempty set $T$ of column positions and a sign pattern $z$ on $T$. It sees the set
$$
   F=\{i:A_{i,T}=\epsilon_i z,\ \epsilon_i\in\{-1,1\}\}.
$$
At this rule assign **every** row in $F$ not assigned by a previous rule. Require $r_i=\epsilon_i a$ on all newly assigned rows for some scalar $a$ common to this rule. The cost is $|T|$ times the number of new rows. Charge zero for leaving a final set of rows of sum zero unassigned.

**Equality.** The minimum total cost of such a list equals $\tau_{\rm row}(A)$.

For one direction, at every new row read the entries in the rule. Every signed permutation matching these observations must send the new positions to sources inside $F$. The earlier rows have already used up all earlier sources by induction. Thus the new rows permute among themselves with the forced relative signs and their outputs agree. The leftover positions use only zero-sum rows.

Conversely, for a certificate put an arc $i\to j$ if some signing of row $j$ matches the observations at $i$. Keep the sign that works, or both on an unobserved row. Every arc inside a strongly connected component is on a simple directed cycle, allowing a loop. Using that cycle and leaving other rows fixed is a valid alternative. Thus within the component, on each arc with valid sign $\eta$, $r_i=\eta r_j$. Process components in an order with destinations before sources between distinct components. If a component contains an unobserved row, leave that entire component unassigned. Within each other component, process the rows from fewest observations to most. When reaching an unassigned observed row $i$, use its observed pattern for a rule. All new rows are in the same component, their relative signs work, and each has at least as many observations as $i$. Hence the cost cannot exceed the certificate size. An unobserved row has arcs with both signs to all rows. Its component is last, and all rows there sum to zero by the cycle test, so they may be left to the end. This proves equality.

There is a second version for signed column permutations alone. Each column must be observed. Use the rule on columns, requiring a **single orientation** on all new columns. Indeed $A$ is invertible, so a signed column permutation gives the same sum vector exactly when it is unsigned. The same cycles and list construction apply with the requirement that every internal arc have positive sign.

## Compressing the cheap rows

Fix any raw sign Hadamard $F$ and let $A=F\operatorname{diag}(\sigma)$ for independent fair signs $\sigma$. For $q\ge1$ let $D_q$ be the binary dimension spanned by the indicators of the sets $F_0$ of rows of $F$ matching some pattern up to sign on at most $q$ nonempty column tests. These sets, and their orientations up to an overall sign, are unchanged as a collection by signing columns.

**Typical cost.** If $D_q(q+1)\log(2d)=o(d)$ along a sequence of tables, then with probability tending to one, in **every** row-sum certificate for $A$ against signed row permutations, all but $o(d)$ rows individually cost more than $q$ observations. In particular $\tau(A)\ge (1-o(1))d(q+1)$. No row labels have to be hidden by the experiment. The alternatives are permutations of the displayed rows after the signing.

To prove it, take the list just constructed from any certificate. Drop every rule with more than $q$ tests, reading the remaining rules as predictions with the same scalar and orientation on their whole sets, using the first applicable rule and default zero. Every row of cost at most $q$ is still predicted correctly. In fact its first assigning rule cost at most its observed count per row, and the final unassigned rows are outside the sets of all the rules. For the counting, translate a retained pattern on $A$ to one on $F$ by absorbing its restricted column signs.

Each retained rule adds a fresh row. Its indicator is independent of its predecessors over $\mathbb F_2$, by evaluation at this row. Thus there are at most $D_q$ retained rules. Each can be specified by the column indices, the pattern and an integer scalar in $[-d,d]$, in $O((q+1)\log(2d))$ bits. There are just $\exp(o(d))$ possible prediction vectors, decided by $F,q$ before choosing $\sigma$.

### Why even agreement on a fraction is rare

For any fixed real vector $u$ and constant $0<\delta<1$, the chance of $F\sigma$ agreeing with $u$ on at least $\delta d$ rows is $\exp(-\Omega_\delta(d))$. Here is a direct argument to handle dependence between rows.

Put $\epsilon=\delta/32$. A single sum of $d$ fair signs has maximum point mass at most $2/\sqrt d$ by the central binomial bound, with spacing two. Hence for large $d$ the expected number of discrepancies of size at most $\epsilon\sqrt d$ from $u$ is at most $\delta d/8$. By Markov at least half the sign words lie in the set $\mathcal G$ with at most $\delta d/2$ such near agreements. A word $\sigma$ with $\delta d$ exact agreements must be at Hamming distance at least $\delta\epsilon^2d/8$ from $\mathcal G$. Indeed for any $\pi\in\mathcal G$,
$$
        4d\operatorname{Ham}(\sigma,\pi)
        =\|F(\sigma-\pi)\|^2\ge(\delta d/2)\epsilon^2 d .
$$
The distance to $\mathcal G$ changes by at most one per bit. Expose independent signs successively. The conditional mean increments have ranges of length at most one, so either tail at distance $u_0$ from the mean has probability at most $\exp(-2u_0^2/d)$ by the exponential moment bound. Since the distance is zero with probability at least half, its mean is at most $\sqrt{d\ln 2/2}$. This gives the asserted tail and a union bound over prediction vectors proves the result, taking $\delta$ arbitrarily small.

The lower bound also holds against **unsigned** row permutations. In that case use the dimension condition on the span of exact pattern indicators including the empty pattern. The patterns are directed, with a rule demanding exact equality on its tests. The empty pattern matches the whole table. Each internal cycle preserves sums without signs. The proof is unchanged with these indicators and a common scalar at each rule, including the last empty pattern if needed.

## Walsh and other label sets

If the binary signs of columns of $F$ as functions of the row label in $\mathbb F_2^b$ are affine, a pattern of size $q$ up to sign is an intersection of $q-1$ affine equations, comparing with the first position. Its binary indicator is their product in match-bit form. Reducing squares on binary inputs gives
$$
           D_q\le\sum_{i=0}^{q-1}\binom bi .
$$
For exact patterns the upper limit is $q$. The same reasoning works with any bound on the dimension of the corresponding product space, for instance on a restricted set of labels. This uses the [binary polynomial representation](../kh-sprint-2026-12-19/h1/tensor.md) for restrictions in an ordered list.

For Walsh $d=2^b$ take $q=\lfloor b/2-\sqrt{3b\ln b}\rfloor$. The binomial tail is at most $d b^{-6}$, sufficient even for exact patterns. For the converse put the row labels in decreasing Hamming weight. On row $x$ read column zero and the unit columns at its ones. Any compatible source has a label containing those ones and only $x$ remains available at this step. Column zero fixes the sign. This costs $d+bd/2$ for a **known reference** and signed row permutations. For unsigned permutations omit column zero. This proves the asserted matching leading term and shows the loss relative to the fractional optimum for typical Walsh signings.

There is an independent Walsh proof of the lower bound. Split binary labels into a prefix and a suffix ranging over $L$ and $n=d/L$ values respectively, with $L$ the next power of two above $b^2$. For each fixed prefix, the $n$ sums as a vector are raw Walsh of order $n$ applied to independent sums of $L$ signs, by summing over the input prefix first. Any prescribed values on $h$ rows therefore have probability at most $(2/\sqrt L)^h$, by conditioning on all but $h$ independent pivot columns. In each such slice apply the list bound to exact patterns on the suffix, taking $q$ by the same formula at $\log_2 n$. The number of vectors to try is $\exp(o(n))$. Even allowing $2^n$ choices of the rows and all $L$ slices, the probability of predicting $\delta n$ sums on one slice tends to zero. This proves the same asymptotic statement by ordinary row permutations alone.

A boundary for this argument is the rank of the indicators. Once $q>b/2+O(\sqrt b)$ in Walsh, the space of exact pattern indicators already contains a positive fraction of $d$ independent vectors. Indeed testing any set of unit columns for ones realizes its multilinear monomial and the monomials are independent on the cube. Also, random column signs matter. In unsigned Walsh the zero row carries all the output energy, and (1) applies with $k=1$.
