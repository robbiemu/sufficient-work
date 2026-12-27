# A sufficient cutoff of 51 for the uniform Kendall pilot

For **every fixed simple graph on 64 vertices with at least 505 edges**,
let $X$ count edges induced by a uniform 32-subset. Then

$$
\Pr(X\le51)\le 49907093/10^9<1/20.
$$

Discarding edges down to 505 can only increase this probability.
Consequently, for two fixed total orders with a common tie priority,
the 32-probe count rule at 51 controls the risk on every panel with
Kendall $\tau<1/2$. The [pre-ranking extension argument](../../../tc-overnight/t/theory/prehead.md)
gives probability-one coverage of all panels with at most 51 population
inversions. The [obstruction at 58](../../../tc-overnight/t/theory/pilot-cover.md)
still leaves the unrestricted optimum between 51 and 57 inclusive.

The [replay](verify.cpp) uses the [49 proof](../alternative/research.md)
with cutoff $t=51$, one additional estimate for seven rows, and a tighter
bound for the distribution of the removed degree at every deletion.
The [shared source](../alternative/verify.cpp) has SHA-256
`cf4b6246eab87c8c8d6724a2de655effa7de25f5c5026747a76b6a7b4267a6a1`.
All computations are offline. No pilot outcomes or registered decisions
enter the argument.

## Restrict the degree sums

Write $S_j$ for the sum of the largest $j$ degrees, $W=\sum_i d_i^2$.
Use the [conditional hinge correction](../alternative/research.md#subtract-the-slack-on-low-counts)
at radius 61, subtracting a lower bound for $\mathbb E(51-X)_+$.
The resulting upper risk on the excluded prefix sums is $0.049907093$.

If $S_7\ge432$, mark the first seven vertices. The 420 possible pairs
touching these vertices are missing at most $7\cdot63-S_7\le9$ edges.
Call the missing count $z$. Two or more sampled marked vertices already
give at least $61-z\ge52$ edges.

Given one marked selection, the marked vertex is uniform and independent
of the 31 ordinary selections. Let $D$ count its missing neighbors among
all 57 ordinary vertices, and let $R$ count the ordinary sampled edges.
A pass requires $R-D\le20$. Write $m=85+z$ for the number of ordinary
population edges, $p_i=\binom{31}i/\binom{57}i$ and $w$ for the sum of
squared ordinary degrees. Then

$$
\begin{aligned}
\mathbb E(R-D)&\ge m p_2-z/7\ge 99/4,\\
\operatorname{Var}(R)&=m p_2-(m p_2)^2
 +(w-2m)p_3+(m(m-1)-w+2m)p_4\le317 .
\end{aligned}
$$

The mean uses $p_2>1/7$. Count ordered pairs of incident and disjoint
edges for the variance. The replay checks the upper bound for all ten
values of $m$ using the [squared-degree maximum](../alternative/research.md#delete-one-uniform-row)
$w\le T(57,m,0)$. Since $\operatorname{Var}(D)\le z^2/7$, independence
gives $\operatorname{Var}(R-D)<329$. Cantelli's inequality bounds the
conditional pass probability by $329/(329+(19/4)^2)<17/18$. Including
the zero-marked case gives an upper risk

$$
\frac{\binom{57}{32}+7(17/18)\binom{57}{31}}{\binom{64}{32}}
<0.049504492.
$$

In the remaining profiles impose $S_7\le431$ as well as the hinge caps.
For $j=7,11$ the quantity
$B_j=63j-S_j-\sum_{i>j}(j-d_i)_+$ is nonnegative by counting internal
and crossing incidences. The same prefix dynamic program now maximizes
$W+13B_7+10B_{11}$. It gives **$W\le34757$**.

## Keep the number of high-degree vertices integral

Use the [16-cell deletion recursion](../alternative/research.md#certifying-an-entire-cell).
At population size $n$ and edge count $m$, each cell gives affine
majorants for the removed degrees $d$ allowed in that cell. At one
endpoint write $v(d)$ for their values before adding the moment
correction. We need to upper-bound $\sum_i v(d_i)/n$ for the actual
graph. The same histogram applies at both endpoints of the cell.
Write $[l,h]$ for the cell rounded inward to integer values of $W$.

First take the ordinary upper concave hull at mean $2m/n$. If this
mean lies strictly between two consecutive hull degrees $x,y$, also
split the allowed degrees at five integers, keeping the smallest bound.
The integers are $x+1,y$, and the integer parts of
$(x+y+1)/2,(3x+y+3)/4,(x+3y+1)/4$. Any split is valid.

For split $p$, put degrees at least $p$ in the high group. Let
$[a,b]$ and $[c,z]$ be the degree ranges of the high and low groups.
Enumerate the number $t$ of high vertices from 0 to $n$. Write $j=n-t$,
$T=2m$, and let $s$ be the high degree sum. Use

$$
\max(ta,T-jz)\le s\le\min(tb,T-jc,m+\binom t2),
\qquad
(ns-tT)^2\le tj(nh-T^2).
$$

The first upper bound on incidences uses the internal pairs of the
high group. The square bound is Cauchy–Schwarz for the high indicator
and degrees, both centered. The replay needs only the upper root.

A further linear restriction follows from $l\le W$. A high degree
satisfies $d^2\le(a+b)d-ab$. A low vertex with $r$ neighbors in the low
group satisfies $d^2\le td+zr$ since $d-r\le t$ and $d\le z$.
There are at most $m-s+\binom t2$ edges within the low group. Thus

$$
l\le (a+b-t-2z)s+T(t+z)+2z\binom t2-tab .
$$

Round these restrictions on $s$ inward. For the two upper concave
hulls $F,G$ on the separate groups, the sum of scores is at most

$$
t F(s/t)+jG((T-s)/j)
$$

with an empty group contributing zero. Maximize this piecewise affine
expression over the surviving interval by checking its endpoints and
the knots of both terms. Maximize over all $t$ and divide by $n$.
The replay rounds upward. Taking different splits at the two endpoints
is safe because each endpoint bounds the corresponding average for
every graph in the cell. The certificate then uses the same moment
correction, hinge fallback and interpolation as the 49 proof.

The final grid through $W=34757$ gives an upper risk $0.049840056$.
For the full range of $W$ the same grid reaches $0.051886836$.
The separate prefix and seven-row bounds are needed for this certificate.

## One row at the boundary

Use the [505-edge example](../alternative/research.md#example-boundary-and-replay)
with IDs starting at zero. Take row 0, rows 7 through 13, rows 24
through 46, and row 57. Row 0 contributes 30 edges and the seven
rows 7 through 13 form a clique, giving 51. Replacing 57 with 47
adds one edge to row 0 and crosses the cutoff. The [example](example.py)
counts 20,516,311,351,281,501 passing subsets out of
1,832,624,140,942,590,534.

Run here and compare with [verify.txt](verify.txt) and [example.txt](example.txt).

```sh
tmpdir=$(mktemp -d)
clang++ -std=c++17 -O3 -Wall -Wextra verify.cpp -o "$tmpdir/verify"
"$tmpdir/verify"
python3.11 -B example.py
```

The replay repeats the six-vertex checks from the shared source.
It also checks the new degree bound at all five possible splits on all
32,736 six-vertex graphs with nonconstant squared-degree intervals,
using signed test scores. The same integer ranges apply to the cell
enclosures. The split sums add at most 64 vertex scores and multiply by
degree differences at most 63 in signed 64-bit arithmetic. The seven-row
fractions use signed 128-bit integers. Independent review is pending.

Can sharper restrictions on the two degree sums, or a better lower
bound for the subtracted hinge, push the cutoff past 51?
