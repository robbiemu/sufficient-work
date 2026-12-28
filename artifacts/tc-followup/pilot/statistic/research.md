# Six universal vertices suffice for the 57-inversion pilot

Fix a simple graph on 64 vertices with at least 505 edges, before
drawing a uniform 32-subset. Its induced edge count $X$ satisfies
$$
 \Pr(X\le57)\le \frac{674801}{13496250}<0.04999915
$$
if **six vertices are universal** or **seven vertices touch at least
411 edges**. This covers inversion graphs for Kendall $\tau<1/2$ under
either population condition. It keeps the [pre-ranking pilot](../../../tc-overnight/t/theory/prehead.md)
and its 32 probes unchanged. The unrestricted cutoff remains open.

The argument uses three calculations. First trim edges to 505, preserving
the designated incidences. Use the [reviewed deletion bounds](../../../tc-overnight/reviews/pilot57/review.md)
whenever nine deletions can leave at most 31 edges or twelve can leave
at most two. Seven vertices touch at most 420 pairs. With at most three
missing pairs, use [the quartic and atom proof](seven.md). With four
through nine missing, use [the extension](extension.md).

It remains to consider six universal vertices. They touch 363 edges.
The 58 ordinary vertices have $m=142$ remaining edges. An ordinary
degree at least 48 brings the seven-row total to at least 411, so assume
all ordinary degrees are at most 47. Charge every sample with zero
universal vertices. Two already contribute 61 edges. With exactly one,
let $R$ count ordinary edges on a uniform 31-subset. The rest of this
note proves $\Pr(R\le26)\le4411/10000$, giving the advertised bound by
$$
 \frac{\binom{58}{32}+6\binom{58}{31}(4411/10000)}{\binom{64}{32}} .
$$

## A convex correction to a square

For any $t>0$ define
$$
 g_t(x)=(t-x)^2-\min(t,\max(0,t-x))^2 .
$$
This function is convex. Its derivative is $2(x-t)$ outside $[0,t]$
and zero inside, with an upward jump at zero. For $x=R-26$,
$t^2\mathbf1_{x\le0}\le(t-x)^2-g_t(x)$.
The correction removes the extra charge for samples well below the
cutoff. For instance at $t=20$, $R=16$ the square is 900 and the
correction is 500. At $R=36$ the charge is 100.

Group ordinary vertices by degree intervals $[l_i,u_i]$ of sizes $n_i$.
Write $e_{ij}$ for the number of edges between groups, counted once
also within a group. Conditional on sampling $r_i$ in each group, the
mean of $R$ is
$$
 \sum_{i\le j} e_{ij}
 \frac{r_i(r_j-\mathbf1_{i=j})}{n_i(n_j-\mathbf1_{i=j})},
$$
omitting empty pair classes. Use a tangent lower bound on $g_t$ at
any point $a$ for that sample profile. This gives a lower bound on
the mean correction linear in the $e_{ij}$ plus a constant. Weight
each profile by $\prod_i\binom{n_i}{r_i}$. At zero use slope $-2t$.

For $p_j=\binom{31}j/\binom{58}j$ and ordinary degrees $d_v$, the
first two moments of $R$ are $mp_2$ and
$$
 mp_2+m(m-1)p_4+(p_3-p_4)\left(\sum_v d_v^2-2m\right).
$$
Count ordered pairs of edges by intersection. Use
$d_v^2\le(l_i+u_i)d_v-l_i u_i$ within group $i$. This makes the whole
upper bound affine in the $e_{ij}$, say $b+\sum c_{ij}e_{ij}$.
For arbitrary numbers $z_i$ rewrite the sum as
$$
 \sum_{i\le j}(c_{ij}-z_i-z_j)e_{ij}+\sum_i z_i D_i,
$$
where $D_i$ is total degree in group $i$. Maximize separately. Fill
$m$ edges greedily at the largest coefficients, with capacities
$n_i n_j$ or $\binom{n_i}2$. Fill total degree $2m$ similarly starting
from $n_i l_i$ and capped at $n_i u_i$. Both bounds follow by moving
mass from lower to higher coefficients.

## Finite check and example

[Six.cpp](six.cpp) starts with intervals cut at 0, 6, 18, 34, 48 and
enumerates sizes. On an inconclusive profile it bisects a degree interval
and tries every distribution of its vertices between the two halves.
For the $h$ largest ordinary degrees the sum is at most $m+\binom h2$,
improved by 32 for $h\le3$ or three for $h\le6$ by the prior deletion
cases. It is also at most $h(h-1)+\sum_{v>h}\min(h,d_v)$.
The program discards impossible profiles by these bounds and total
degree. To maximize the sum of squares within the intervals, fill the
largest degrees first from their lower bounds. An exchange from a later
to an earlier interval never decreases this sum. A sum of squares at
most 3419 suffices by Cantelli using the moments above.

Floating point proposes $t$, tangent points and split order. Every
successful inequality uses integers, scaling $t$ and tangent points by
$10^5$. The main calculation uses signed 128-bit arithmetic. The
sample count is below $3\cdot10^{16}$, $t\le128$, $|a|\le256$,
$|z_i|\le2000$ in unscaled units. Even before the exact division for
a pair fraction, a weighted sum is at most
$3\cdot10^{16}\cdot10^{10}\cdot768\cdot31^2$ in magnitude.
The final scaled comparison stays below $10^{37}$. The separate
Cantelli check divides all three totals by four exactly before taking
products.

For a strict example, reverse the last six IDs and move them to the
front. Among the other 58 move IDs 32 through 35, reversed, before
0 through 31. Swap eight adjacent pairs from 36 through 51. The
ordinary count is $\binom42+4\cdot32+8=142$. Deleting three ordinary
vertices leaves at least 40 edges, and even deleting six leaves at
least six. The seventh largest population degree is 41. The [exact
block count](example.py) gives 57,501,175,946,935,587 passing samples
and risk $0.03137642$ rounded up.

Run here and compare with [seven.txt](seven.txt), [extension.txt](extension.txt),
[six.txt](six.txt) and [example.txt](example.txt). The checks are offline.
A follow-up is whether the same convex correction can combine two
ordinary sample sizes when only five vertices are universal.

```sh
python3.11 -B seven.py
python3.11 -B extension.py
tmpdir=$(mktemp -d)
clang++ -std=c++17 -O2 -Wall -Wextra -fsanitize=undefined -fno-sanitize-recover=all six.cpp -o "$tmpdir/six"
"$tmpdir/six"
python3.11 -B example.py
```
