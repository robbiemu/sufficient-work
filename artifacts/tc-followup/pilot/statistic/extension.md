# Four through nine missing pairs touching seven rows

Use [the same pilot](seven.md) and write $z$ for the number of missing
pairs touching the seven marked vertices, $4\le z\le9$. After trimming
ordinary edges to reach 505, there are $m=85+z$ ordinary edges.
By the [previous deletion bounds](../../../tc-overnight/reviews/pilot57/review.md)
we can focus on graphs where deleting any two ordinary vertices leaves
at least 32 ordinary edges, and deleting any five leaves at least three.
For these graphs the [replay](extension.py) bounds the risk by
$6844964983669090484/137384293115594188125<0.049824$.
The two previous bounds are each below $0.04984$.

## One marked row

For a marked row with $a$ missing ordinary incidences, the conditional
failure probability is at least $\Pr(R>26+a)$ for the ordinary count $R$
in a uniform 31-subset. Use the [quartic calculation](seven.md) with 26
replaced by $26+a$ in the pointwise check and atom subtraction. The
collision proof applies to any atom. Lower-bound this tail after dropping
one ordinary edge if $m$ is even. The replay uses zero when the table
lacks an entry. To bound $U$ in this table, at maximum degree $d$ use
$$
 W\le\min\{m(d-1),\binom d2+2(m-d)+\binom{m-d}2\}.
$$
The second expression groups pairs of edges according to how many
touch a fixed maximum-degree vertex. Each remaining edge meets at most
two of that vertex's edges.

For $z=8,9$ improve the $a=0$ bound. Remove an ordinary vertex of
maximum degree $d$, then a vertex of maximum remaining degree $e$.
Try all $\lceil2(m-d)/56\rceil\le e\le\min(d,m-d-32)$.
Use the larger of two lower bounds for each $e$, then the smallest
over $e$.

1. Count draws including the first vertex. On the other 56 there are
   $m-d$ edges, degree cap $e$ and a set of $d$ neighbors.
2. Separate draws by which of these two vertices appear, ignoring
   draws omitting both. On the other 55 there are $m-d-e$ edges and
   degree cap $e$. Retain $d-1$ and $e$ ordinary neighbors for the two
   vertices respectively, ignoring any edge between them.

In each case let $n$ be the remainder size, $b$ its edge count, $k$ the
number sampled there and $a_i$ the sizes of the retained neighbor sets
of the selected fixed vertices. Add their sampled incidences to the
induced count, giving $Y$ with mean
$\mu=bp_2+(k/n)\sum_i a_i$, where $p_j=\binom{k}j/\binom{n}j$.
Use $\Pr(Y>26)\ge(\mu-26)_+^2/(V+(\mu-26)_+^2)$ for variance upper
bound $V$, taking zero if $\mu\le26$. Weight by
$\binom nk/\binom{57}{31}$.

Here are details of the variance calculation in `with_rows`. Bound the
sum of squared degrees by $S(b,e)$ using $S(0,e)=0$ and
$$
 S(b,e)=\min\left\{2be,
 \max_{1\le r\le\min(b,e)}
 (S(b-r,r)+r^2+r+2\min(2(b-r),r(r-1),b-r+\binom r2))\right\}.
$$
Indeed remove a maximum-degree vertex of degree $r$. The last minimum
bounds the sum of remaining degrees at its neighbors by total degree,
individual caps or counting edges inside the neighbor set a second time.
With $D=S(b,e)-4b^2/n$, $f=k(n-k)/(n(n-1))$ use
$$
\begin{aligned}
V={}&bp_2+b(b-1)p_4+(p_3-p_4)(S(b,e)-2b)-(bp_2)^2\\
 &+f\sum_{i,j}(\min(a_i,a_j)-a_i a_j/n)
 +2f\frac{k-1}{n-2}\sum_i
 \min\{\sqrt{D a_i(1-a_i/n)},2b(1-a_i/n),a_i(e-2b/n)\}.
\end{aligned}
$$
The first line counts pairs of edges by intersection. The next sum
bounds neighbor-set overlaps. For each covariance the centered total
degree on the neighbor set is multiplied by $p_2-p_3=f(k-1)/(n-2)$.
Bound this centered sum using Cauchy–Schwarz, total degree or the degree
cap. The replay rounds the square root upward.

## Two marked rows

For a marked pair with missing indicator $f$, let $b$ be their number
of common missing ordinary neighbors and $a$ the number missing exactly
one incidence. A draw with $i,j$ from the two classes of weights one
and two respectively passes if its 30 ordinary vertices have at most
$t=i+2j+f-4$ edges. Skip negative $t$.

Take $l=\max(1,i+j-2-\mathbf1_{z=9})$, $k=30-l$. Sample a uniform
$k$-set conditional on having at most $i,j,30-i-j$ vertices respectively
from these two classes and the remaining class. Add vertices uniformly
within each class to reach the specified counts. Symmetry gives the
required uniform conditional 30-set. Its number of edges can only
increase. Hence the conditional pass probability is bounded by the
unrestricted number of $k$-sets with at most $t$ edges divided by the
number of $k$-sets satisfying these three caps. Cap the ratio at one
and average over $i,j$ by hypergeometric counts. Maximize over the
possible overlaps separately for each pair.

The numerator uses `exact_degree` starting with 57 vertices, $m$ edges
and the same maximum degree $d$ used for the one-row bound. On $n$
vertices and $b$ edges with degree cap $r$, a direct upper count follows
from Cantelli using mean $bp_2$ and the first line of the variance formula
with $S-2b$ replaced by $\min(b(b-1),2b(r-1))$. Charge all if the mean
is at most $t$. Round counts down.

When the exact maximum degree is $r$ and $n>51$, also split on one
maximum-degree vertex and take the smaller bound. If omitted, recurse
with $n-1,b-r$ and maximize over feasible remaining degrees up to $r$.
Enforce the two deletion lower bounds above for all prefixes through
two and five deletions. If included with $u$ sampled neighbors there
are $\binom ru$ neighbor choices. Delete the vertex and all $r$ neighbors,
losing at most $r^2$ edges. On the other $n-1-r$ vertices keep
$\max(0,b-r^2)$ edges and apply the direct bound on $k-1-u$ vertices
at threshold $t-u$. Sum over $0\le u\le\min(r,k-1,t)$.

## Assembly

Try all nonincreasing lists of seven missing ordinary counts with sum
at most $z$. Their deficit from $z$ gives the number of missing marked
pairs. First charge each marked pair at $f=0$, then apply the largest
increases from $f=1$ in that number of places. Weight one-row and
two-row contributions by $\binom{57}{31}$ and $\binom{57}{30}$,
respectively. Add $\binom{57}{32}$ for zero marked rows and divide by
$\binom{64}{32}$. Three or more marked rows give at least $90-z>57$.
Maximize over lists and $d$. Run `python3.11 -B extension.py` and compare
with [extension.txt](extension.txt).
