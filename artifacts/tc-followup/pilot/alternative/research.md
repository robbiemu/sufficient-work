# A sufficient cutoff of 49 for the uniform Kendall pilot

Take two fixed total orders on 64 IDs and draw a uniform 32-subset.
Let $X$ count the disagreements sampled. If there are at least 505
population disagreements, then
$$
\Pr(X\le 49)\le 49988089/10^9<1/20 .
$$
The bound applies to every simple graph on 64 vertices with at least
505 edges. Drop edges to reach 505, which can only increase the pass
probability. The [pre-ranking extension argument](../../../tc-overnight/t/theory/prehead.md)
gives the corresponding probability-one coverage guarantee for the
promise of at most 49 population inversions. The earlier
[48 rule](../../../tc-overnight/plans/selection-supplement.md#two-more-single-task-kendall-gates)
uses the same probes. This is an offline calculation. No outcomes or
registered decisions entered the choice.

## Subtract the slack on low counts

For a graph on $n$ vertices with $m$ edges write $H(n,m,j,r)$ for an
upper bound on the mean of $(r-X)_+$ over $j$-subsets. Use the
[graph shift recursion](../../../tc-overnight/t/theory/pilot_kendall.md#an-upper-bound-on-subgraphs-with-few-inversions).
Shifting two outside neighbor lists to their union and intersection
increases the spread on paired samples containing just one of the
vertices. It preserves the sum. Thus it preserves or increases the
mean hinge. Shifting toward smaller indices terminates with an isolated
or a universal vertex. Delete that vertex and average the two branches
with inclusion probability $j/n$. On inclusion reduce $j$ by one and
reduce $r$ by the included edge count, zero or $j-1$. In both branches
subtract the vertex degree from $m$. Take the larger feasible average.
The replay rounds means upward in units of $10^{-9}$.

For $t=49$, the pointwise inequality
$$
(61-t)\mathbf1_{X\le t} \le (61-X)_+-(t-X)_+
$$
allows a correction to $H(64,505,32,61)\le0.646650366$.
Write the degrees in decreasing order and let $S_h$ be the sum of
the first $h$. Mark those vertices. Let $e$ be their internal edge count
and put $b=64-h$. Given $k$ marked selections, the conditional mean is
$$
\mu_k=505D+(A-D)S_h+(C-2A+D)e,
\qquad
(A,C,D)=\left(\frac{k(32-k)}{hb},
\frac{\binom{k}{2}}{\binom h2},
\frac{\binom{32-k}{2}}{\binom b2}\right).
$$
Indeed, there are $e,S_h-2e,505-S_h+e$ marked, crossing and ordinary
edges. For $2\le h\le32$ upper-bound each mean by maximizing separately
over
$$
\max(0,S_h-505,\lceil(S_h-hb)/2\rceil)
\le e\le\min(\binom h2,\lfloor S_h/2\rfloor).
$$
Jensen's inequality now lower-bounds the subtracted hinge by the
hypergeometric average of $(t-\mu_k^{\rm upper})_+$. For each $h$,
start $S_h$ at $\min(63h,505+\binom h2,1010)$ and test descending
integers until the first one whose risk bound exceeds 5%. No
monotonicity assumption enters. The largest upper risk on the excluded
values is $0.049988089$.

For the remaining profiles put $W=\sum d_i^2$. The first six degree
sum satisfies
$$
S_6+\sum_{i>6}(6-d_i)_+\le 6\cdot63
$$
by counting the internal and crossing incidences of those six rows.
Maximize
$$
W+21\left(378-S_6-\sum_{i>6}(6-d_i)_+\right)
$$
over decreasing integer lists obeying the surviving prefix caps and
degree sum 1010. The added term is nonnegative for every graph.
The replay keeps the best partial score by length, degree sum and last
degree, taking the maximum over preceding degrees at least as large.
It finds **$W\le33780$**.

## Delete one uniform row

At any subsequent population size $n$ use $W$ for its current sum of
squared degrees. Delete one uniform vertex with degree $d$ and neighbor
degree sum $a$. The next graph has
$$
m'=m-d,\qquad W'=W-d^2+d-2a.
$$
The surviving neighbors each lose one degree. Averaging over the deleted
vertex gives
$$
\mathbb E d=2m/n,\qquad \mathbb E d^2=\mathbb E a=W/n .
$$
After continuing to 32 vertices the remaining set is uniform. We use a
table of piecewise affine upper bounds on the conditional pass probability
as a function of $W$, separately at each $n,m$. A whole graph with
$m\le t$ has bound one. If $m>t+\binom n2-\binom{32}2$ the bound is
zero. These cover all cases at $n=32$.

The lower endpoint for $W$ is the value at the integer degree list as
equal as possible. For an upper endpoint compute $T(n,m,j)$, the maximum
of $W$ plus twice the top $j$ degree sum. The same shifts as above
can only increase this objective. The two changed degrees have fixed
sum and spread out, and the sum of the largest $j$ cannot decrease.
Deleting an isolate leaves $T(n-1,m,\min(j,n-1))$. Deleting a universal
vertex gives the branch
$$
T(n-1,m-n+1,(j-1)_+)+n(n-1)+4(m-n+1)
 +2\mathbf1_{j>0}(n+j-2).
$$
The last term accounts for the universal degree and the $j-1$ increments.
Take the larger feasible branch. Use $T(n,m,0)$ as the upper endpoint.
Any specified degree $d$ also implies $W\le T(n-1,m-d,d)+d^2+d$
by adding that vertex back to a graph on $n-1$ rows.

Divide this interval into 16 cells. On a cell $[l,h]$ keep every
possible $d$ and a range $[A_d,B_d]$ for $a$. Put $b=n-1-d$,
$u=2m-d$. Use
$$
\max(d,m-\binom b2,u-b(n-2))\le a\le
\min(d(n-1),m+\binom d2,u)
$$
since $a=m+e(\text{neighbors})-e(\text{nonneighbors})$. Also
$$
((n-1)a-du)^2\le db\left((n-1)(h-d^2)-u^2\right)
$$
by Cauchy–Schwarz on the two degree groups. When either group is
empty the left side vanishes. Discard degrees ruled out by these tests
or by the parent and child ranges of squared-degree sums.

## Certifying an entire cell

Let $V_z$ be the child bound at $n-1,z=m-d$, extended constantly outside
its domain. Its extension is used only to majorize on larger rectangles.
Choose any coefficients $q,r$. For each remaining $d$, find an affine
majorant $G_d(w)$ on $[l,h]$ such that
$$
G_d(w)\ge V_z(w-d^2+d-2a)-ra-qd^2
\quad(A_d\le a\le B_d).
$$
First take endpoint maxima at $w=l,h$ by checking $a=A_d,B_d$ and all
crossings of child knots. Interpolate. Add the largest positive deficit
to both endpoints, checking every crossing of a child knot with
$a=A_d,B_d$. These suffice because the parallel knot lines split the
rectangle into polygons on each of which the difference is affine.
Every polygon vertex is on a rectangle side. This also covers a
degenerate rectangle.

At each endpoint $w$ take the upper concave hull of the points
$(d,G_d(w))$ at mean degree $2m/n$ and add $(q+r)w/n$. These two
numbers interpolate to a valid upper bound on the whole cell.
Indeed, use the actual degree histogram to average the affine functions
$G_d$. Its mean degree is fixed and its correction at the actual
$W$ follows from the two second-moment identities above. On any cell
the replay can also use the constant bound
$\min(1,\min_{t<r\le96} H(n,m,32,r)/(r-t))$.
At shared endpoints store the larger incident value and round up.
Raising endpoints preserves the affine bounds. At $n=64,m=505$ the
maximum through $W=33780$ is $0.049863973$.

The floating-point search in `Fit` suggests coefficients by solving a
relaxed moment problem at the midpoint. Only the rounded integers enter
the certificate. `Cell` checks the integer square root of its bound.
The replay uses grid coordinates multiplied by 16, with probabilities
and both coefficients scaled by $10^9$. Coordinates fit in $16\cdot
64\cdot63^2$. The coefficient magnitudes are checked through $10^8$.
Child table entries lie in $[0,2\cdot10^9]$ by the fallback to a
constant bound. The weighted Jensen numerator uses signed 128-bit
integers, including its final scale factor. The cell interpolations and
degree hulls fit signed 64-bit integers.

## Example, boundary and replay

With the increasing order on IDs 0 through 63, use the second order
$22,21,23,20,19,\ldots,7,24,\ldots,56,6,\ldots,0,57,\ldots,63$.
The first seven IDs invert each other and the next 50. Within the
next 50 there is a 17-clique missing two edges. This gives
$21+350+134=505$ and $W=32384$. Deleting ID 0 with $d=56$ and $a=954$
gives 449 edges and $W'=27396$. The [example](example.py) counts
19,826,746,449,921,285 passes out of 1,832,624,140,942,590,534 samples.

The unrestricted 16-cell table alone reaches $0.052266603$.
The high-degree prefix argument and the table are both used.
The [58 obstruction](../../../tc-overnight/t/theory/pilot-cover.md)
still leaves 50 through 57 open. Could enforcing consistency between
the degree histograms of two successive deletions improve the bound?

Run here and compare with [verify.txt](verify.txt) and [example.txt](example.txt).

```sh
tmpdir=$(mktemp -d)
clang++ -std=c++17 -O3 -Wall -Wextra verify.cpp -o "$tmpdir/verify"
"$tmpdir/verify"
python3.11 -B example.py
```

The replay checks $T$ on all 32,768 six-vertex graphs. For each
nonconstant degree-square interval it also checks the one-step bound
on an uneven test table against the exact mean of all vertex deletions.
Independent review is pending.
