# From a common peak guarantee to exact lists and sharp ramp costs

A deterministic [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
selector must pass on every table giving the same answers to its
scalar probes. We charge all such reads, including preprocessing, and
allow free computation. We use only alternatives obtained by permuting
columns, with optional column signs. There are two conclusions.

* On one flat input at **any fixed raw sign Hadamard** of order $n$,
  a certificate guaranteeing peak $T=\sqrt{2n\ln(4n)}$ for a particular
  sign word can be extended with $O(T\log^3 n)$ more reads to force its
  **exact** product under these alternatives. On Walsh with **unsigned**
  column permutations this identifies the certificate cost with that
  of an exact affine decision list up to an additive $o(n)$.
* At $n=2^m$, take the positive ramp $x_i=1+i/n$ on the
  [Walsh promise](../kh-sprint-2026-12-19/h1/permutations.md) with
  known row labels and an unknown zero-fixing column permutation.
  Every correct deterministic selector needs
  $$
                 \frac n4(m-\log_2 m)-O(n)
  $$
  probes **on every permutation**. This lower bound applies also to a
  selector for arbitrary supplied sign Hadamards on those inputs.
  On the identity run the minimum cost under the promise is therefore
  $n(m-\log_2 m)/4+O(n)$ by the
  [matching upper bound](../kh-sprint-2026-12-19/h1/identity.md#upper-bound).
  This sharpens the [identity estimate](../../records/42002f91-5953-48b1-9b9a-dda21eefa128.md)
  and extends the lower bound to every run. Typical permutations have
  the larger leading term $nm$ by the earlier permutation proof.

The first assertion is about adding addresses with knowledge of the
reference table. The second needs no advice for the selector. Neither
settles the unrestricted near-linear time criterion.

## A weight on every vertex, usable on all cycles

Number the columns of a reference raw sign Hadamard $A$ in their
physical order. For a fixed probe transcript at $A$, draw an arc
$i\to j$ with sign $\eta$ when $\eta A_{\cdot,j}$ agrees with all
probes at $i$. Use only $\eta=1$ in the unsigned case. Permit loops
and parallel arcs. A prescribed fixed column may be omitted from the
graph with its contribution kept constant. Every permutation along
allowed arcs gives a compatible table.

Let $a_i$ be the output sign times the input amplitude at site $i$.
Suppose all compatible row scores lie in $[-T,T]$. There are nonnegative
weights $w_i$ with
$$
       \sum_i w_i\le 2T,\qquad
       \sum_{i\in C}w_i\ \ge\
       \max_{(i\to j,\eta)\in C}|\eta a_i-a_j|                         \tag{1}
$$
for **every** directed simple cycle $C$. This is a simultaneous form of
the [disjoint-cycle inequality](../kh-sprint-2026-12-19/h1/identity.md#a-disjoint-cycle-bound).

For each row $t$ and each $\epsilon=\pm1$, maximize the matching score
with edge costs $c_{ij\eta}=\epsilon\eta a_i A_{t,j}$. Take
[assignment potentials](../kh-sprint-2026-12-19/h1/permutations.md#2-the-common-mask-gives-potentials-on-allowed-edges)
$u_i,v_j$ with $u_i+v_j\ge c_{ij\eta}$, tight on a maximizing perfect
matching. The argument there works for parallel edges by keeping the
largest cost. Put $d_i^\epsilon(t)=u_i+v_i-c_{ii,+}$, the nonnegative
slack at the reference assignment. Summed over $i$ and both signs,
this is the range of the row score, at most $2T$.

On a cycle the potentials have the same sum as on its reference loops.
Consequently
$$
       \epsilon\sum_{(i\to j,\eta)\in C}(\eta a_i-a_j) A_{t,j}
            \ \le\ \sum_{i\in C}d_i^\epsilon(t).
$$
Take $w_i=\mathbb E_t[d_i^+(t)+d_i^-(t)]$ for a uniform row. The
cycle weight dominates the mean absolute change. Multiplication by
any target column and averaging extracts its coefficient, by column
orthogonality and distinct targets on a simple cycle. This proves (1).

## Cutting cycles with small total weight

Consider any finite directed graph with some arcs marked. Suppose
nonnegative vertex weights have sum $P$ and every simple cycle using
a marked arc has weight at least one. We can hit all such cycles with
$$
                       O(P\log^2(2+P))
$$
vertices. If the vertices are ordered and every arc has distance at
most $b\ge1$ in this order, the bound is also
$$
                       O(P\log^2(2+b)).                             \tag{2}
$$

First delete vertices of weight at least $1/8$, at cost at most $8P$.
Work separately on strongly connected components. A component needing
work contains a marked arc $u\to v$ and has weight $p\ge1$. For one
direction start at $v$ and follow the arcs. For the other start at
$u$ and follow reversed arcs. In both directions let $d(x)$ be the
minimum path weight to $x$, **excluding** $x$.

The two balls $d(x)\le 1/3$ are disjoint. An intersection would give
a walk from $v$ to $u$ of weight at most $2/3+w_x<1$, including both
endpoints. Erasing repeated segments and closing with $u\to v$ would
contradict the marked cycle condition. Use the direction with ball
weight at most $p/2$. Write
$$
 V(r)=\sum_x\min(w_x,\max(0,r-d(x))),\qquad
 D(r)=\{x:d(x)\le r<d(x)+w_x\}.
$$
For $1/6\le r\le1/3$ we have $r\le V(r)\le p$. Indeed a path to the
opposite endpoint exists and that endpoint has distance at least
$1-w_{\rm end}$. Along this path the intervals $[d(x),d(x)+w_x]$
cover $[0,1/3]$, since the next distance is at most the current
interval's right endpoint. Their portions in $[0,r]$ give the lower
bound. Also $V'(r)=|D(r)|$ almost everywhere. Integrating $V'/V$
gives a radius there with
$$
              |D(r)|\le 6\ln(6p)\,V(r).
$$
Delete $D(r)$. In the chosen direction no arc goes from
$\{x:d(x)+w_x\le r\}$ to a vertex of distance greater than $r$.
Recurse separately on the two surviving parts, again splitting into
strongly connected components. The first part contains the start,
and the opposite endpoint is outside the ball, so recursion progresses.

Charge this deletion to the weights in $d(x)\le r$. Each charged vertex
that survives enters a component of weight at most half the current
one. Since components of weight below one need no work, each vertex
is charged $O(\log(2+P))$ times, at rate $O(\log(2+P))$ per unit
weight. This proves the first bound.

For (2), take integer $b$ and after the heavy deletions split the order
greedily into consecutive intervals, ending one whenever its weight
reaches $b$. Their weights are at most $b+1/8$. At every interval
except the last, delete the last $b$ vertices. This costs at most $P$
in vertices, since each such interval has weight at least $b$. No arc
can cross a cut between surviving vertices. Apply the first bound in
each interval and sum. This dependence on the distance bound will
allow a convergent sum over scales.

## Exact products for a flat input

Take $a_i=z_i\in\{\pm1\}$, absorbing the normalization of the flat
input into $T=\sqrt{2n\ln(4n)}$. Mark arcs with $\eta z_i\ne z_j$.
Weights $w_i/2$ from (1) satisfy the marked cycle condition and have
sum at most $T$. Hit all marked cycles as above. At each hit vertex
fix the reference column, including its sign, with $O(\log n)$ more
probes. Indeed any other candidate among the $2n$ signed columns
differs on at least half the rows. Sampling $\lceil\log_2(2n)\rceil+1$
rows independently has positive probability of separating the
reference from every other candidate. We may choose the rows with
full knowledge of $A$.

Every remaining compatible permutation decomposes into cycles with
$\eta z_i=z_j$ on each arc. Reindexing gives precisely the original
product $Az$. This proves the claimed $O(T\log^3 n)$ extension. More
generally the number of possible products on the **original** transcript
is at most $2^{O(T\log^3 n)}$. Use each compatible table in turn as
reference. Its hit vertices and the signed columns there, specified by
their indices and signs in the original table, determine its product
among compatible tables by the same argument.

At Walsh $W_{t,i}=(-1)^{t\cdot i}$ with unsigned alternatives, fix any
word $z$ passing on $W$. Let $L(z)$ be the minimum over ordered lists
of signed affine flats that assign every site its correct sign by the
first containing flat. Charge that flat's codimension once for every
site first assigned there. If $Q(z)$ is the minimum certificate size
for peak $T$ with that word, then
$$
                 Q(z)\le L(z)\le Q(z)+O(T\log^3 n).
$$
Indeed $L(z)$ is precisely the minimum certificate size for forcing
$Wz$ exactly. In one direction probe defining linear forms at each
assigned site. Inducting through the list, compatible permutations
preserve each new group as all earlier labels are used up. Conversely
an exact certificate allows no directed cycle with a sign change, by
invertibility of $W$. Choose a sink strongly connected component and
a vertex of minimum probe count there. Its allowed flat assigns only
sites of the same sign among remaining vertices, since every internal
arc lies on a cycle. Its codimension is at most every new site's probe
count. Delete the newly assigned sites and repeat. This is the
[ordered restriction argument](../hs-structure/certificates.md#a-list-that-is-equivalent-to-a-certificate)
with variable costs.

The [width question](oneflat.md#a-criterion-for-the-next-logarithm)
remains open. A list of width $o(m)$ correct on $n-o(n)$ sites could
still be completed exactly at cost $o(nm)$ by prefixing the exceptional
singletons. The [typical permutation bound](../kh-sprint-2026-12-19/h1/flat.md)
also allows exceptional individual tables.

### Why extra addresses can be necessary

For even $m$ take $z_{(u,v)}=(-1)^{u\cdot v}$ on two equal halves
of the binary label. Its Walsh coefficients all have magnitude
$\sqrt n$ in raw units, by summing over $v$ first. Take
$k=\lfloor(T-\sqrt n)/4\rfloor$. Leave all positive sites and $k$
negative sites unprobed, fixing every other label by all $m$ unit rows.
Every compatible unsigned permutation changes at most $2k$ labels'
signs, so every peak is at most $\sqrt n+4k\le T$. There are at least
$\binom{n/2+k}{k}=2^{\Omega(T\log n)}$ distinct products, by choosing
the negative positions among the free sites.

For large orders fewer than $km/4$ added addresses leave a free
negative site with fewer than $m/4$ tests. Its allowed flat has size
at least $n^{3/4}$ and at least $(n^{3/4}-\sqrt n)/2$ positive sites.
The latter follows by expanding the flat indicator as an average of
signed characters. This number exceeds $km/4$, so some such positive
site is untouched. Swapping the two sites changes the product.
Thus forcing exactness on this transcript costs $\Omega(T\log n)$
additional addresses.

## The ramp on every Walsh permutation

Use the notation of the opening claim. On a reference permutation
$\pi$, the columns are labelled $y_i=\pi(i)\in\mathbb F_2^m$.
The scores use $a_i=z_i(1+i/n)$ and
$T=\sqrt{2\ln(4n)}\,\|x\|_2=O(\sqrt{nm})$. Omit column zero, remove
loops, and keep only unsigned arcs. Regardless of the output signs,
$$
                  |a_i-a_j|\ge |i-j|/n.
$$
Set $h=\lfloor(m-\log_2 m)/2\rfloor$ and $L=2^h$. We show that one
can add $O(n)$ probes so that, on each of $n/L$ affine slices of $L$
labels, all remaining nonloop arcs within the slice form an acyclic
graph. These probes are for a lower-bound argument and may depend on
the full reference permutation. In particular $TL=O(n)$.

### Choosing the slices and controlling crowded sites

Partition label space into cosets of a uniformly random $h$-dimensional
linear subspace. Distinct sites share a slice with probability
$(L-1)/(n-1)$, by linear symmetry. Measure the distance of an arc
in physical order by
$$
                       \rho(i,j)=L|i-j|/n .
$$
For a fixed site the expected number of other sites in its slice with
$\rho<r$ is at most $2r$, since fewer than or equal to $2rn/L$
other sites are that close.

We can exclude any specified $M\ge1$ other labels from site $i$
by adding at most $1+\lceil\log_2 M\rceil$ probes there. Independent
uniform Walsh rows miss a given alternative on all those tests with
probability at most $1/(2M)$, so a separating choice exists.

First exclude every same-slice neighbor of distance below one, using
at most one probe per such neighbor. Also, for $0\le j<h$, let
$M_{ij}$ count all other sites in the slice at distance below $2^{j+1}$
from $i$, and put $b_j=2^{3j+3}$. Wherever $M_{ij}>b_j$, exclude
all those neighbors by the logarithmic bound. The expected total
cost of these steps is $O(n)$. Indeed the first step costs at most
$2n$ in expectation. For the others use
$$
 \mathbb E\big[1_{\{M_{ij}>b_j\}}(2+\log_2\max(1,M_{ij}))\big]
 \le \frac{2+\log_2 b_j}{b_j}\,\mathbb E M_{ij}
 \le \frac{2+\log_2 b_j}{b_j}\,2^{j+2}.
$$
The first inequality uses the decreasing ratio $(2+\log_2 x)/x$
on $x\ge1$. This bound sums to a constant over $j$. Fix a partition
with cost $O(n)$ and impose all these exclusions. In each slice
ordered by physical index, every surviving arc of distance below
$2^{j+1}$ now has rank difference at most $b_j$. Indeed its source
has at most $b_j$ such neighbors, including every intervening site.

### Eliminate cycles by increasing distance

At the start of stage $j$, every surviving nontrivial cycle within a
slice has some arc of distance at least $2^j$. This holds at $j=0$
by construction. Temporarily keep only arcs of distance below
$2^{j+1}$ within slices. On this graph mark every arc. Each cycle
has weight at least $2^j/L$ by (1) and the induction hypothesis.
Thus the weights $Lw_i/2^j$ have total at most $2TL/2^j$ and meet
the unit cycle condition. By (2), summed over the slices, we can hit
all these cycles with
$$
                  O\big(TL(j+1)^2/2^j\big)
$$
vertices. At each hit vertex eliminate all outgoing arcs in this
temporary graph by adding $O(j+1)$ probes, since at most $b_j$
other labels need excluding. These probes may remove longer arcs too.
Every remaining cycle must use an arc of distance at least $2^{j+1}$, as required
for stage $j+1$.

The total number of added probes at these stages is
$O(TL\sum_{j\ge0}(j+1)^3/2^j)=O(n)$. After stage $h-1$ no cycle
remains within a slice, since $\rho<L$. The distance cutoff matters
here. Fixing the complete label at each hit vertex of the first stage
could charge $m$ probes each when the bound on their number is of
order $n$.

### Rank and a small example

In each slice use affine coordinates on its $h$ free bits. The
indicator of allowed labels at site $i$ is a product over its $q_i$
probes, including the added probes, of binary affine factors
$1+t\cdot(y+y_i)$ in the candidate label $y$. Thus it has degree at
most $q_i$. Evaluating at the remaining labels in that slice gives
a triangular matrix with diagonal one in topological order. Only
zero has been omitted. On a slice with $s$ sites, the number with
$q_i\le k$ is therefore at most $\sum_{p=0}^k\binom hp$, by linear
independence and the squarefree monomial count. As in the
[identity rank argument](../kh-sprint-2026-12-19/h1/identity.md#rank-in-each-slice),
summing the complementary counts over $0\le k<h$ gives a cost of
at least $hs-h2^{h-1}$ in the slice. Summing over all slices yields
$n h/2-h$. Subtracting $O(n)$ added probes proves the claim.

For an illustration of the stages take $n=16$ and $L=4$ solely
for this example. With identity labels use the slice $1,5,9,13$.
Suppose probes there leave all its internal arcs. Distances are
$1,2,3$. At stage zero the two middle sites hit every cycle of
distance below two. Querying the bit of value four at each middle
site excludes its neighbors at distance one. The cycle exchanging
$1$ and $9$ survives. At stage one, querying the bit of value eight
at all four sites kills every remaining cycle, since every remaining
cycle has an arc crossing the two halves. This is why it suffices to
remove just the short outgoing arcs at each stage.

The ramp supplies separation even across equal signs. With constant
amplitudes, equality of signs can give zero coefficient change across
arbitrarily distant sites. Whether the exact list cost for every
low-peak Walsh word must be $\Omega(nm)$ remains a distinct question.
