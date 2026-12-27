# Seven marked rows with at most three missing pairs

For any fixed simple graph on 64 vertices with at least 505 edges, suppose
at most three of the 420 pairs touching some seven vertices are missing.
A uniform 32-subset induces at most 57 edges with probability at most
$4113686817047/82343477056500 < 0.049958$. This removes the ordinary
degree cap in the [seven-row calculation](../../../tc-overnight/t/theory/pilot-swap.md).
The [pre-ranking pilot](../../../tc-overnight/t/theory/prehead.md) still
needs 32 probes. The hypothesis concerns the population. The unrestricted
57 question remains open.

Drop ordinary edges to reach 505, keeping the marked incidences. The
ordinary graph on $N=57$ vertices has $m=85+z$ edges for $0\le z\le3$
missing pairs. Two sampled marked vertices already contribute at least
$61-z>57$. With one sampled marked vertex, at least $7-z$ choices of
that vertex give 31 certain edges to the ordinary sample. If $R$ counts
ordinary edges in a uniform 31-subset, the pilot risk is at most

$$
\frac{\binom{57}{32}+\binom{57}{31}(7-(7-z)\Pr(R\ge27))}
{\binom{64}{32}} .
$$

| $m$ | Lower bound for $\Pr(R\ge27)$ rounded down | Upper risk rounded up |
| ---: | ---: | ---: |
| 85 | 0.045847 | 0.049958 |
| 86 | 0.055016 | 0.049897 |
| 87 | 0.064721 | 0.049940 |
| 88 | 0.086525 | 0.049790 |

## Bounding one atom

Write $d_i$ for ordinary degrees, $x_i=d_i-3$, $\ell=\sum x_i=2m-171$,
$U=\sum x_i^2$ and $W=\sum\binom{d_i}2=(U+10m-9N)/2$.
Draw 29 ordinary vertices and add two distinct outside vertices. Let $p_j$
be the fraction of the 28 candidates with $j$ edges to the first 29.
Ignoring the edge between the added vertices, hitting 26 requires the
two counts to sum to a fixed integer $b$. Its conditional probability
is at most $(28/27)\sum_j p_j p_{b-j}\le (28/27)\sum_j p_j^2$.
Count the added edge separately at unconditional cost $m/\binom N2$.
The last square sum times $28/27$ is $1/27$ plus a collision probability
for two distinct candidates.

Given distinct candidates of degrees $a,b$, let $h$ be their common
neighbor count plus their adjacency indicator. Their exclusive neighbor
counts are $i=a-h,j=b-h$ on the other 55 vertices. The collision probability
and a verified majorant are

$$
\frac{\sum_v\binom iv\binom jv\binom{55-i-j}{29-2v}}{\binom{55}{29}}
\le \frac{310-48(a+b-6)+29((a-3)^2+(b-3)^2)+270h}{1000}.
$$

Sum over all pairs. Since $\sum h=W+m$, this gives the affine bound
$\Pr(R=26)\le A_m(U)$ in `atom` of [seven.py](seven.py).

## Quartic lower bound

Use a quartic $P$ vanishing at $r,r+1,t$ and equal to one at $s,s+1$.
For each parameter row the replay verifies $P(26)\ge0$ and
$P(j)\le\mathbf1_{j\ge27}$ at every other possible integer. Hence

$$
\Pr(R\ge27)\ge \mathbb E P(R)-P(26) A_m(U).
$$

The expectation uses the statistics below. All pair sums run over ordinary
edges unless indicated. Put $y_i=d_i-1$.

* $S=\sum\binom{d_i}3$, $A=\sum\binom{d_i}4$, $B=\sum y_i y_j$.
* $F=\sum(\binom{y_i}2y_j+\binom{y_j}2y_i)$ and
  $L=\sum_i\sum_{\{j,k\}\subset N(i)} y_j y_k$.
* $T,C$ count triangles and four-cycles, allowing chords.
  $H$ counts triangles with an extra edge to a fourth vertex.

In [moments.py](moments.py), `counts` gives the numbers $n_{j,v}$ of
$j$-edge subsets spanning $v$ vertices through $j=4$. Each formula is
affine in $1,W,S,A,B,F,L,T,H,C,\binom W2$ at fixed $m$.
The replay proves these identities by checking all 24,158 graphs with
at most four edges on eight vertices. Indeed both sides are polynomials
of degree at most four in the edge indicators, including the factors
of $m$. Reduce repeated powers by idempotence. Every coefficient is
determined by the values on subsets of its at most four edges, and these
use at most eight vertices. Adding isolates changes neither side.
Newton expansion gives

$$
\mathbb E P(R)=\sum_{j,v} \Delta^j P(0)n_{j,v}\binom{31}v/\binom Nv .
$$

Write $a_B$ and similarly for the coefficients of the statistics in
this expansion. The replay checks $a_C,a_L<0$ and $a_F,a_H\ge0$.
Since $B-3T$ counts three-edge paths and each four-cycle supplies four,
use $C\le(B-3T)/4$, $0\le T\le W/3$ and $H\ge0$.
Set $g=a_B+a_C/4$, $D=\sum d_i x_i=U+3\ell$ and $J=\sum x_i x_j$.
Expanding gives

$$
\begin{aligned}
S&=N+11\ell/6+U+\sum x_i^3/6,\\
B&=4m+2D+J,\\
F&\ge4m+4D+3J,\\
L&\le4W+4D+4J+\sum (y_i x_j^2+y_j x_i^2)/2 .
\end{aligned}
$$

The omitted term in $F$ is the last sum in the bound for $L$. For $L$
use $2x_jx_k\le x_j^2+x_k^2$ on each neighbor pair.

Put $\eta=(g+4a_L+3a_F)/(-a_L)$, $w_i=x_i(x_i+1)$ and
$b_i=(a_S x_i^3/6+a_A\binom{d_i}4)/(-a_L)$.
For each row of constants $\gamma,\delta$ the replay checks every
possible endpoint degree pair against

$$
\frac{y_i x_j^2+y_j x_i^2}{2}-\eta x_i x_j
\le v_i+v_j+\delta w_i w_j,\qquad
v_i=\frac{b_i+\gamma x_i^2+\delta w_i^2/2}{d_i}.
$$

The numerator is nonnegative for isolates. Summing costs at most
$\sum b_i+\gamma U+\delta(U+\ell)^2/2$ because all $w_i$ are
nonnegative and sum to $U+\ell$. This cancels the $b_i$ terms from
$S,A$ in the lower bound. The result in `bound` is quadratic in $U$.
The triangle correction $\min(0,(a_T-3a_C/4)W/3)$ is linear on the
whole interval. Check concavity at the midpoint and evaluate both
endpoints in each row. The intervals cover $|\ell|\le U\le
2\binom m2-10m+9N$ by integrality and $W\le\binom m2$.

## Example and boundary

Use the increasing order on IDs 0 through 63. Begin the other order with
$63,62,61,60,0,59,58,57$, then reverse eight consecutive blocks of five
and eight of two on IDs 1 through 56. Only three marked pairs are missing,
all incident to 0. The ordinary graph has $8\cdot10+8=88$ edges.
For a sample with $r$ marked rows, $j$ from $57,58,59$, and indicator
$i$ of including 0, the marked contribution is
$32r-\binom{r+1}2-ij$. A block contributing $k$ rows adds $\binom k2$
edges. Exact counting gives 64,119,516,605,033,659 passes out of
1,832,624,140,942,590,534. Nine deletions leave at least
$88-9\cdot4=52$ ordinary edges, beyond the
[residual bound](../../../tc-overnight/t/theory/pilot-residual.md).
The [projection](../../../tc-overnight/t/theory/pilot-projection.md)
has $V=277583/16$, with signed edge sum $-193522$.

Four missing incidences can reduce the two-row contribution to 57.
The [extension](extension.md) treats the resulting joint event. Run `python3.11 -B seven.py` here and
compare with [seven.txt](seven.txt). The calculations use no observed
model outcomes.
