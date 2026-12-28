# Six is the sharp maximum degree for the 32-row Kendall pilot

Draw a uniform 32-subset of 64 IDs before scoring the remaining candidates.
Each probe supplies its head and full key. Both population orders must be
fixed before the draw, with the same ID tie priority as in final scoring.
Count how many sampled discordant pairs touch each sampled row.

**Approve Kendall $\tau\ge 1/2$ if every count is at most six.**
Otherwise abstain. On every fixed pair of orders with $\tau<1/2$, approval
has probability strictly below $1/20$. Increasing six to seven breaks
that guarantee. This settles the [maximum degree question](pilot-degree.md)
for this pilot. The exact maximum probability at six remains unknown.

The pilot can approve **96 sampled inversions**. In each of four successive
blocks of eight sampled IDs, group the rows into consecutive pairs.
Reverse the order of the four pairs, keeping each pair intact. Every row
then disagrees with six others, attaining $2X\le 32\cdot6$ for the
sampled inversion count $X$. As a population example, reverse eight
successive blocks of eight. All 224 inversions are within blocks.
The pilot approves when it misses at least one ID in each block, with
probability about $0.9810$.

A single row crossing all 31 others in the sample fails, even when the
remaining rows agree. This is a separate rule from the [earlier pilot
allowing one displaced row](pilot-degree.md) and the [registered count
test](../../plans/selection-supplement.md#two-more-single-task-kendall-gates).
Combining their approvals needs its own risk analysis. The unrestricted
[57-inversion question](pilot-cover.md) stays open. Risk here is over
the pilot draw on each bad order. The error fraction among approvals
can be one.

## Reduction and the large degree case

Make a graph of discordant pairs. With $m$ edges the population coefficient
is $1-2m/\binom{64}{2}$, so a bad graph has at least 505 edges. Dropping
edges preserves every passing sample. We prove the bound for all simple
graphs, which permits deleting edges down to the specified count.

Use the following induction for a uniform 32-subset on $n$ vertices.
The claim in row $n$ is an upper bound $\alpha_n$ on the pass probability
when there are at least $m_n=505-\binom{64}{2}+\binom n2$ edges.
Start at $n=59$ with $\alpha_{59}=1$.

| $n$ | $m_n$ | $D$ | $\alpha_n$ | Bound for degree above $D$, rounded | Pair inequalities |
|---:|---:|---:|---:|---:|---:|
| 60 | 259 | 16 | 0.750 | 0.509633 | 1,785 |
| 61 | 319 | 19 | 0.370 | 0.365652 | 2,870 |
| 62 | 380 | 21 | 0.184 | 0.182072 | 3,795 |
| 63 | 442 | 22 | 0.094 | 0.092541 | 4,324 |
| 64 | 505 | 22 | 0.050 | 0.049706 | 4,324 |

After deleting excess edges, take a vertex of degree above $D$ if one
exists. Samples omitting it see a graph with at least
$m_n-(n-1)=m_{n-1}$ edges. Passing samples containing it must include
at most six out of any $D+1$ of its neighbors. Thus, with $L=\binom n{32}$,
the pass probability in this case is at most
$$
 \frac{\alpha_{n-1}\binom{n-1}{32}
 +\sum_{x=0}^6\binom{D+1}x\binom{n-2-D}{31-x}}{L}.
$$
The [integer replay](pilot_six.py) checks this is strictly below
$\alpha_n$ for each row.

## Why a bound on degrees helps

In the remaining case every population degree is at most $D$. Many
sampled vertices can violate the rule together. Their dependence can be
accounted for using just the degrees of two vertices, whether they are
adjacent, and how many neighbors they share.

Assign a vertex $v$ of degree $i$ a score $Y_v$ of zero when omitted
and $W_i(x)$ when selected with $x$ sampled neighbors. The tables $W_i$
are zero through six and positive thereafter. The pilot only tests for
a violation. The weights and the population degrees are used in the proof.
For $n=60,61$ each violation scores 100. For the larger populations the
scores vary with both degrees.

Write $Y=\sum_vY_v$, $\mu=\mathbb E Y$ and
$a=\alpha_n/(1-\alpha_n)$. For a positive number $T$, we will verify
$$
 \operatorname{Var}(Y)-2aT\mu+aT^2<0. \tag{1}
$$
Then $\mu>0$ and
$\operatorname{Var}(Y)<a\mu^2$ by $(\mu-T)^2\ge0$.
Cauchy–Schwarz applied to $Y\mathbf1_{Y\ne0}$ gives
$\Pr(Y=0)\le\operatorname{Var}(Y)/(\mu^2+\operatorname{Var}(Y))<\alpha_n$.
A passing sample has $Y=0$.

### Pair moments

For a vertex of degree $i$, the probability of selection with $x$
sampled neighbors is
$\binom ix\binom{n-1-i}{31-x}/L$. Weight by $W_i(x)$ and $W_i(x)^2$
to obtain its first and second moments. Write
$$
 A_i=\operatorname{Var}(Y_v)-2aT\mathbb E Y_v+aT^2/n.
$$

For two distinct vertices of degrees $i,j$, let $e$ indicate adjacency
and $c$ count common neighbors. There are $u=i-e-c$ and $v=j-e-c$
private neighbors. The mean product of their scores is
$$
 \frac1L\sum_{x,y,z}
 \binom cx\binom uy\binom vz
 \binom{n-2-c-u-v}{30-x-y-z}
 W_i(e+x+y) W_j(e+x+z).
$$
The sum takes $x,y,z$ from zero through $c,u,v$ respectively. Impossible
binomial choices contribute zero. This counts samples containing both
vertices, the only ones with a possible nonzero product. Subtract the
product of their means to get $C_{ijec}$, their covariance.

For example, take five vertices and select four, temporarily scoring
one for a selected vertex with three sampled neighbors. Let the first
vertex be universal and the second adjacent only to the first, third
and fourth. Their individual chances to score are $4/5$ and $1/5$. To
score together they must both be present with their two common neighbors,
which happens with probability $1/5$. The covariance $1/25$ would be
lost by treating the two scores as independent.

### A finite certificate of (1)

The [replay](pilot_six.py) supplies $W_i$, $T$, a scalar $\gamma$ and
three lists $f,g,h$ for each row. For $m=m_n$ define
$$
 R(i,j)= f_i((n-1)e-i)
        +g_i(n-1)(c-e(j-1))
        +h_i((n-1)j-(2m-i)).
$$
All three terms sum to zero when fixing the first vertex and running
through all other vertices. Its adjacency indicators sum to $i$.
Its counts of common neighbors sum to the number of length-two walks
starting there and ending elsewhere, namely the sum of $j-1$ over its
neighbors of degree $j$. The other $n-1$ vertices have degree sum $2m-i$.

The replay checks
$$
 10000\big(A_i+A_j+2(n-1)C_{ijec}\big)
 < \gamma\big(n(i+j)-4m\big)+R(i,j)+R(j,i) \tag{2}
$$
for every $0\le i\le j\le D$, $e\in\{0,1\}$ and $0\le c\le i-e$.
These ranges include every possible pair. Summing over all unordered
pairs, the right side vanishes by the identities above and the degree
sum $2m$. The left side is $10000(n-1)$ times the expression in (1).
This proves the induction.

The certificate was found by varying the violation scores and using
linear optimization for the coefficients on the right of (2). Only the
listed integers enter the proof. In the code, $r=1000\alpha_n$.
Each check clears denominators by $n(1000-r)L^2$. The minimum resulting
slack is positive in all five rows.

## Why seven fails, including adaptive probes

Use the [four universal rows example](pilot-degree.md). Move the last
four rows to the front in descending order. Reverse each of six successive
blocks of ten among the other 60 rows. This makes $246+270=516$ inversions.
A sample has maximum degree at most seven exactly when it omits all four
universal rows and takes at most eight from each block. Its probability is
$$
 \frac{[z^{32}]\left(\sum_{i=0}^8\binom{10}i z^i\right)^6}
      {\binom{64}{32}}
 =\frac{565750599880365}{10717100239430354}>\frac1{20}.
$$

Consider the promise of probability-one approval when the population
maximum degree is at most $k$. Every sample from such a population
inherits the promise. Every sample satisfying it extends to such a
population by appending the unseen IDs in identical order to both lists.
By the [pre-ranking extension principle](prehead.md#information-and-an-extension-principle),
the uniform rule is minimax for that promise. Indeed uniformly relabeling
the bad pair makes even a padded adaptive procedure discover uniform
positions without replacement. Every extendible history forces approval
almost surely. Some fixed relabeling costs at least that much risk.
For numerical replies the lower bound uses the free score domains there
so the extension preserves the observed keys. Thus six is also the
largest feasible $k$ for this promise at 32 probes and 5% risk in that
oracle.

## Work and checks

The pilot needs the validation query and 32 full probes supplying both
keys. Count discordances with 32 counters and $\binom{32}{2}$ pair tests,
or use the [two sweeps](pilot-degree.md#costs-and-verification) for
$O(b\log b)$ work and $O(b)$ storage on $b$ probes. On approval finish
the other heads. On abstention reuse the probes and finish the other
full scores. Keys must remain consistent across batches.

Run `python3.11 -B pilot_six.py` here and compare with
[the transcript](pilot_six.txt). The offline check uses only standard
Python. It verifies all 17,098 inequalities and the large degree bounds,
compares the moment formulas and zero-sum identity with direct enumeration
on every five-vertex graph using four probes and a smaller threshold,
and checks the examples. No model outcomes enter the construction.
