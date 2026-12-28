# A 32-row Kendall pilot that allows local inversions and a displaced row

Before computing any other head scores, take a uniform sample of 32 distinct
IDs from 64. Each probe gives the head and full key. Use the same fixed ID
priority to break ties as in the two population rankings. Count the sampled
discordant pairs $X$, and for each sampled ID count how many of those pairs
contain it. Let $D$ be the largest of the 32 counts.

**Approve if $D\le5$ or $X-D\le4$.** The second condition says removing
one sampled row leaves at most four disagreements. Abstain otherwise.

For every pair of fixed total orders with population Kendall $\tau<1/2$,
the probability of approval is at most

$$
 \frac{89928547421271608}{1832624140942590534} < 0.049071 .
$$

This is a separate prospective rule. Choose the rule before looking at the
pilot. The guarantee does not cover accepting the union with the
[registered 48-inversion test](../../plans/selection-supplement.md#two-more-single-task-kendall-gates).
It bounds risk on each bad order. Error among approvals can be one.

## What it buys

The new rule can pass with **80** sampled inversions. Reverse two disjoint
blocks of six, and in each of the next two blocks of ten exchange the two
halves as intact groups. Every row then has degree five. The handshake
identity gives $2X\le32\cdot5$ in this branch, and the other branch has
$X\le31+4$. One displaced row plus four adjacent swaps among the remaining
rows also passes. A fifth such swap fails if the displaced row crosses all
31 others.

Start from the increasing order in both examples. The table gives exact
sampling probabilities rounded to ten decimal places.

| Second order | Population inversions | New pass probability | 48-inversion pass probability |
| --- | ---: | ---: | ---: |
| Reverse each of eight successive blocks of eight | 224 | 0.7944934061 | 0.0003145654 |
| Exchange an initial pair and the next 24 rows as intact blocks | 48 | 0.7541109437 | 1 |

In the first example let $z_i$ count the sampled rows of block $i$.
Then $X=48+\frac12\sum_i(z_i-4)^2$. The earlier rule needs exactly four
per block. The new one needs at most six, since seven in one block leave
at least 15 inversions after any single deletion. In the second example
the new rule fails precisely when both initial rows and at least six of
the next 24 are sampled.

For the [pre-ranking oracle](prehead.md#information-and-an-extension-principle),
suppose approval with probability one is required whenever the population
itself satisfies the displayed rule, using population counts. Every
restriction inherits that property. Every passing restriction extends to
such a population by appending the unseen rows in the same order to both
lists. Thus the rule is minimax for this promise by the extension principle,
even among adaptive rules capped at 32. The displayed risk is an upper
bound on that minimax value.

For clarity, in the comparison model one can uniformly relabel any fixed
bad pair and pad a rule to 32 probes. The positions it discovers are
uniform without replacement, even adaptively. Every observed restriction
extending to the promise forces approval almost surely. Averaging over
relabelings gives some fixed bad panel costing at least that extension
probability. For numerical replies the same argument needs sufficiently
free unseen rows to realize each extension with the observed replies
unchanged, as in [the oracle construction](prehead.md#information-and-an-extension-principle).
The upper bound only needs fixed total orders.

**A boundary.** For the promise of population maximum degree at most $k$
alone, five is feasible and seven is impossible. To see the latter, put
the last four IDs first in descending order, then reverse six successive
blocks of ten among the other 60. The four moved rows are universal in the
discordance graph, giving $246+270=516$ inversions. If the sample omits
them and takes at most eight from each block, its largest degree is at most
seven. The probability of that event is

$$
 \frac{[z^{32}]\left(\sum_{i=0}^8\binom{10}{i}z^i\right)^6}{\binom{64}{32}}
 = \frac{565750599880365}{10717100239430354} > 0.05278 .
$$

Appending unseen rows as above shows why no 32-probe adaptive rule in this
oracle can have the required power at $k=7$ and 5% risk. The question at
$k=6$ remains open.

## Proof of the risk bound

Use the graph of discordant pairs. Write $m$ for its population edge
count. Then $\tau=1-2m/\binom{64}{2}$, so a bad order has at least 505
edges. Both $D$ and $X-D=\min_v e(S\setminus\{v\})$ can only decrease
under deleting edges from a sampled graph on $S$. We can delete down to
505 edges and work with all simple graphs.

Let $P(n,m)$ bound the number of passing 32-subsets of any graph on $n$
vertices with $m$ edges. For $32\le n\le64$ and $m\le505$, fix a vertex
$v$ of maximum population degree $d$. It suffices to consider

$$
 \max\Big(\lceil 2m/n\rceil,m-\binom{n-1}{2}\Big)
 \le d\le\min(m,n-1).
$$

For each $d$, take the minimum of the following three upper bounds and
$L=\binom n{32}$. Set $P(n,m)$ to the maximum of those minima. These
bounds use $d$ for the proof only. The pilot never observes it.

### Separate samples according to whether they contain the vertex

Let $H(n,m)$ denote the [convex hinge recursion](pilot_kendall.md#an-upper-bound-on-subgraphs-with-few-inversions)
at sample size 31 and radius 14. Thus $H$ bounds the sum of $(14-e(U))_+$
over all 31-subsets $U$. Each $U$ with at most four edges contributes at
least ten.

Briefly, shift edges from a later vertex to an earlier one wherever the
new edge is absent, leaving their mutual edge alone. On sets containing
exactly one of the vertices, pair the two choices. The two edge counts
retain their sum and become weakly farther apart, so the convex hinge
sum cannot decrease. The other sets keep their edge counts. Each nonempty
shift decreases the sum of edge endpoint indices. At termination the last
vertex is isolated or the first is universal. Indeed any edge at the last
vertex forces the first and last adjacent and then every edge at the first.
For a general sample size $j$ and radius $r$, remove the indicated vertex.
On omission retain $j,r$. On inclusion use $j-1$ with radius $r$ for an
isolated vertex or $r-j+1$ for a universal one. In both branches subtract
the removed degree from the population edge count. Add the two bounds,
then take the larger total among feasible vertex types. Empty graphs,
samples smaller than two, whole-population samples and nonpositive radii
give the immediate hinge sums.

Samples omitting $v$ contribute at most $P(n-1,m-d)$, taken to be zero
when $n=32$. If $v$ is sampled with at most five neighbors, count every
such sample. If it has at least six sampled neighbors, a pass requires
deleting $v$ itself to leave at most four edges. Deleting anyone else
would leave at least five of its edges. This proves the first bound

$$
 P(n-1,m-d)+\sum_{h=0}^5 A_d(h)
       + \left\lfloor\frac{H(n-1,m-d)}{10}\right\rfloor,
 \qquad A_d(h)=\binom dh\binom{n-1-d}{31-h}.
$$

The two counts for samples containing $v$ may overlap. The first drops
all constraints on the residual graph. The second drops the constraint
on the number of sampled neighbors.

### Exploit the degree bound when no row has many population errors

Write $C_i=\binom{n-i}{32-i}$. The sum of $X$ over all samples is
$U=m C_2$. Write $2m=ad+b$ with $0\le b<d$, taking $a=b=0$ when $d=0$.
The number of ordered pairs of distinct incident edges is
$\sum_w d_w(d_w-1)\le W=ad(d-1)+b(b-1)$. Indeed transferring one unit
from a smaller positive degree to a larger degree below $d$ increases
this convex sum. The relaxed degree list need not be graphical.
An incident pair requires three sampled vertices, a disjoint pair four,
so the sum of $X^2$ is at most

$$
 V=U+m(m-1)C_4+W(C_3-C_4).
$$

Let $p$ count passing samples. Cauchy–Schwarz applied to the centered
values of $X$ and the centered pass indicator gives

$$
 2\sum_{S\text{ passing}} X(S)
 \ge \frac{2pU-2\sqrt{(LV-U^2)p(L-p)}}{L}.
$$

There are two upper bounds $s p+t$ on the left. First use $s=160,t=0$.
Next take $s=128$ and $t=n\max_{0\le i<n} A_i(5)$. In fact when $D\le5$,
the degree sum is at most $32\cdot4$ plus the number of sampled vertices
of sampled degree exactly five. A fixed vertex of population degree $i$
has that sampled degree in $A_i(5)$ samples. The other branch of the rule
has degree sum at most 70, so the second bound holds there too.

Each choice gives an integer upper bound on $p$ by taking the greatest
integer in $[0,L]$ satisfying

$$
 (2U-sL)p-tL\le2\sqrt{(LV-U^2)p(L-p)}.
$$

If $L$ fails, the endpoint is the floor of the larger root after squaring.
The left side is then increasing, and the upper root is on its nonnegative
part. The replay uses integer square roots and checks the endpoint and
its successor. The recursion gives $P(64,505)=89928547421271608$.

## Costs and verification

Computing the rule directly takes $\binom{32}2$ pair comparisons on the
two restricted rankings and 32 counters. Alternatively, sweeping in head
order with full ranks and a prefix-sum tree in both directions counts
each row's earlier and later inversions in $O(b\log b)$ time and $O(b)$
storage for $b$ probes. The pilot needs 32 full candidate probes supplying
both keys plus the query. On approval finish the remaining heads. On
abstention reuse the probes and finish the remaining full scores. As in
[the pre-ranking model](prehead.md#charges-and-checks), changing a key
when regrouping batches would invalidate the fixed-order assumption.

The offline table for $N$ rows, edge limit $M$, pilot size $b$ and
hinge radius $R$ takes $O(NMbR+N^2(M+b))$ integer operations and
$O(MbR+N)$ integers of working space, counting a square root as one
operation for these parameters.

Run `python3.11 -B pilot_degree.py` here and compare with
[the transcript](pilot_degree.txt). The [exact replay](pilot_degree.py)
checks the recurrence against all 32,768 six-vertex graphs with five
probes, degree cutoff three and one residual edge. It tabulates the
64-row bound and checks the examples. The tabulation is offline. No
gradient outcomes or sample priorities enter it.
